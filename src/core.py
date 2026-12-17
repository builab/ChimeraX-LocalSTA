"""LocalSTA: light local subtomogram refinement from a STAR file and one tomogram.

Pure numpy; no ChimeraX imports, so it can be tested and run on its own.

Method (one pass per iteration):
  * Cut a cube around each particle (nearest voxel; the remainder is the starting shift).
  * The reference is the wedge-weighted average of all particles at their current
    poses, built in Fourier space on a 2x-oversampled grid. With leave_one_out each
    particle is aligned to the average of all the others.
  * Each particle is scored by a missing-wedge-constrained, band-limited
    cross-correlation over a small grid of rotations around its current pose
    (coarse, then fine), with all shifts within shift_range scored at once.
  * Poses are updated together, the average rebuilt, and the loop stops when the
    poses stop changing.
"""

import math
import os
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np

from . import geometry as geo
from .star import find_particle_block, optics_value


class Options:
    def __init__(self, **kw):
        self.box = 64                # cube edge, voxels after binning
        self.bin = 1                 # integer binning of the tomogram
        self.diameter = None         # particle diameter (A); default 70% of the box
        self.lowpass = 35.0          # alignment low-pass (A)
        self.ang_range = 5.0         # coarse search radius (deg)
        self.ang_step = 2.5          # coarse step (deg)
        self.fine_step = None        # fine step (deg); default ang_step / 2.5
        self.shift_range = 3.0       # shift search radius (voxels after binning)
        self.max_iter = 5
        self.min_tilt = -60.0
        self.max_tilt = 60.0
        self.leave_one_out = True
        self.tomo_name = None        # rlnTomoName to use if the STAR holds several
        self.coord_apix = None       # pixel size of rlnCoordinateX/Y/Z and rlnOriginX/Y/Z
        self.threads = 0             # 0: all cores
        self.converge_angle = 0.5    # deg (median change)
        self.converge_shift = 0.5    # voxels (median change)
        for k, v in kw.items():
            if not hasattr(self, k):
                raise TypeError("unknown option %r" % k)
            if v is not None:
                setattr(self, k, v)


# ----------------------------------------------------------------------------
# small helpers

def _bin(vol, b):
    if b <= 1:
        return vol
    nz, ny, nx = (s // b for s in vol.shape)
    v = vol[: nz * b, : ny * b, : nx * b]
    return v.reshape(nz, b, ny, b, nx, b).mean(axis=(1, 3, 5), dtype=np.float32)


def _soft_sphere(n, radius, edge):
    c = n // 2
    g = np.arange(n) - c
    r = np.sqrt(g[:, None, None] ** 2 + g[None, :, None] ** 2 + g[None, None, :] ** 2)
    m = np.ones_like(r, dtype=np.float32)
    ramp = (r > radius) & (r < radius + edge)
    m[ramp] = 0.5 + 0.5 * np.cos(np.pi * (r[ramp] - radius) / edge)
    m[r >= radius + edge] = 0.0
    return m


def _interp_complex(cube, coords, half):
    """Trilinear interpolation of a complex cube [z, y, x] centred on index `half`,
    at coords (..., 3) in (x, y, z) Fourier units of the cube's grid."""
    s = cube.shape[0]
    c = coords.reshape(-1, 3).astype(np.float32) + np.float32(half)
    f = np.floor(c)
    t = c - f
    fi = f.astype(np.int32)
    np.clip(fi, 0, s - 2, out=fi)
    flat = cube.ravel()
    base = (fi[:, 2] * s + fi[:, 1]) * s + fi[:, 0]
    tx, ty, tz = t[:, 0], t[:, 1], t[:, 2]
    ux, uy, uz = 1 - tx, 1 - ty, 1 - tz
    out = flat[base] * (uz * uy * ux)
    out += flat[base + 1] * (uz * uy * tx)
    out += flat[base + s] * (uz * ty * ux)
    out += flat[base + s + 1] * (uz * ty * tx)
    b2 = base + s * s
    out += flat[b2] * (tz * uy * ux)
    out += flat[b2 + 1] * (tz * uy * tx)
    out += flat[b2 + s] * (tz * ty * ux)
    out += flat[b2 + s + 1] * (tz * ty * tx)
    return out.reshape(coords.shape[:-1])


def _interp_real(vol, coords):
    """Trilinear interpolation of a real volume [z, y, x] at coords (..., 3) (x, y, z) voxels;
    zero outside."""
    nz, ny, nx = vol.shape
    c = coords.reshape(-1, 3)
    f = np.floor(c).astype(np.int64)
    t = (c - f).astype(np.float32)
    out = np.zeros(len(c), dtype=np.float32)
    for dz in (0, 1):
        wz = t[:, 2] if dz else 1 - t[:, 2]
        for dy in (0, 1):
            wy = t[:, 1] if dy else 1 - t[:, 1]
            for dx in (0, 1):
                wx = t[:, 0] if dx else 1 - t[:, 0]
                x, y, z = f[:, 0] + dx, f[:, 1] + dy, f[:, 2] + dz
                ok = (x >= 0) & (x < nx) & (y >= 0) & (y < ny) & (z >= 0) & (z < nz)
                v = np.zeros(len(c), dtype=np.float32)
                v[ok] = vol[z[ok], y[ok], x[ok]]
                out += v * (wz * wy * wx)
    return out.reshape(coords.shape[:-1])


def _half_space(k):
    """Strict half of Fourier space (one of each +k/-k pair), origin excluded."""
    kx, ky, kz = k[:, 0], k[:, 1], k[:, 2]
    return (kz > 0) | ((kz == 0) & (ky > 0)) | ((kz == 0) & (ky == 0) & (kx > 0))


def _int_ball(radius):
    r = int(math.ceil(radius))
    g = np.arange(-r, r + 1)
    kx, ky, kz = np.meshgrid(g, g, g, indexing="ij")
    k = np.stack([kx.ravel(), ky.ravel(), kz.ravel()], axis=1)
    return k[np.sum(k * k, axis=1) <= radius * radius + 1e-9]


# ----------------------------------------------------------------------------
# reading particles

class Particle:
    __slots__ = ("row", "A", "A_sub", "c_coord", "coord_apix", "centre", "s", "cube", "score")


def _particle_geometry(blocks, tomo_shape_zyx, apix, opts, log):
    """Particle positions (Angstrom from tomogram centre), orientations and rows."""
    pb = find_particle_block(blocks)
    rows = list(range(len(pb.rows)))
    if pb.has("rlnTomoName"):
        names = pb.get("rlnTomoName")
        uniq = sorted(set(names))
        if opts.tomo_name:
            rows = [i for i in rows if names[i] == opts.tomo_name]
            if not rows:
                raise ValueError("No particles with rlnTomoName %s. Names in the file: %s"
                                 % (opts.tomo_name, ", ".join(uniq[:20])))
        elif len(uniq) > 1:
            raise ValueError("The STAR file holds particles of %d tomograms; choose one with "
                             "tomoName. Names: %s" % (len(uniq), ", ".join(uniq[:20])))
    dims_xyz = np.array(tomo_shape_zyx[::-1], dtype=np.float64)

    def col(label):
        return np.array(pb.get(label, float))[rows]

    n = len(rows)
    centred = pb.has("rlnCenteredCoordinateXAngst")
    if centred:
        c = np.stack([col("rlnCenteredCoordinate%sAngst" % a) for a in "XYZ"], axis=1)
        log("Coordinates: rlnCenteredCoordinate*Angst (Angstrom from the tomogram centre).")
        coord_apix = np.full(n, apix)
    else:
        # pixel size of rlnCoordinateX/Y/Z: the option, else RELION 4's tilt-series pixel
        # size, else rlnImagePixelSize (per particle, as in simple STAR files), else the
        # tomogram's voxel size
        v = optics_value(blocks, "rlnTomoTiltSeriesPixelSize")
        if opts.coord_apix:
            coord_apix, src = np.full(n, float(opts.coord_apix)), "coordPixelSize"
        elif v is not None:
            coord_apix, src = np.full(n, float(v)), "rlnTomoTiltSeriesPixelSize"
        elif pb.has("rlnImagePixelSize"):
            coord_apix, src = col("rlnImagePixelSize"), "rlnImagePixelSize"
        elif optics_value(blocks, "rlnImagePixelSize") is not None:
            coord_apix = np.full(n, float(optics_value(blocks, "rlnImagePixelSize")))
            src = "rlnImagePixelSize (optics)"
        else:
            coord_apix, src = np.full(n, apix), "the tomogram's voxel size"
        px = np.stack([col("rlnCoordinate%s" % a) for a in "XYZ"], axis=1)
        c = px * coord_apix[:, None] - dims_xyz * apix / 2.0
        log("Coordinates: rlnCoordinateX/Y/Z in pixels of %s A (from %s); tomogram %.4g A/voxel."
            % ("/".join("%.4g" % a for a in sorted(set(coord_apix))), src, apix))
    has_origin = pb.has("rlnOriginXAngst") or pb.has("rlnOriginX")
    origin = np.zeros_like(c)
    if pb.has("rlnOriginXAngst"):
        origin = np.stack([col("rlnOrigin%sAngst" % a) for a in "XYZ"], axis=1)
    elif pb.has("rlnOriginX"):
        origin = np.stack([col("rlnOrigin%s" % a) for a in "XYZ"], axis=1) * coord_apix[:, None]

    if pb.has("rlnTomoSubtomogramRot"):
        A_sub = geo.euler_to_matrix(col("rlnTomoSubtomogramRot"), col("rlnTomoSubtomogramTilt"),
                                    col("rlnTomoSubtomogramPsi"))
    else:
        A_sub = np.tile(np.eye(3), (n, 1, 1))
    if pb.has("rlnAngleRot"):
        A_par = geo.euler_to_matrix(col("rlnAngleRot"), col("rlnAngleTilt"), col("rlnAnglePsi"))
    else:
        A_par = np.tile(np.eye(3), (n, 1, 1))
        log("Warning: no rlnAngleRot/Tilt/Psi columns; all particles start unrotated.")
    A = A_sub @ A_par
    pos_c = c - np.einsum("nij,nj->ni", A_sub, origin)
    # warn when the coordinates do not fit the tomogram: wrong pixel size or binning
    vox = pos_c / apix + dims_xyz / 2.0
    out = np.any((vox < 0) | (vox > dims_xyz), axis=1)
    if out.mean() > 0.2:
        log("Warning: %d of %d particles lie outside the tomogram (%d x %d x %d voxels at %.4g A). "
            "Check the coordinate pixel size (coordPixelSize) and that the tomogram covers the "
            "same field." % (out.sum(), n, dims_xyz[0], dims_xyz[1], dims_xyz[2], apix))
    return pb, rows, A, A_sub, c, pos_c, coord_apix, centred, has_origin


# ----------------------------------------------------------------------------
# the refinement

class LocalSTA:
    def __init__(self, tomogram, apix, star_blocks, options=None, log=print, status=None):
        self.o = options or Options()
        self.log = log
        self.status = status or (lambda msg: None)
        o = self.o
        t0 = time.time()
        self.apix_tomo = float(apix)
        self.b = int(o.bin)
        self.apix = self.apix_tomo * self.b
        self.N = int(o.box)
        if self.N % 2:
            self.N += 1
        N = self.N
        tomo = _bin(np.asarray(tomogram, dtype=np.float32), self.b)
        self.blocks = star_blocks
        (self.pb, self.rows, A, A_sub, self.c_coord, pos_c, coord_apix,
         self.centred, self.has_origin) = _particle_geometry(star_blocks, np.shape(tomogram), self.apix_tomo, o, log)
        self.dims_xyz = np.array(np.shape(tomogram)[::-1], dtype=np.float64)

        # positions in voxels of the binned tomogram
        vox = (pos_c / self.apix_tomo + self.dims_xyz / 2.0) / self.b
        nz, ny, nx = tomo.shape
        h = N // 2
        edge_w = max(2, N // 16)
        shell = np.ones((N, N, N), bool)
        shell[edge_w:-edge_w, edge_w:-edge_w, edge_w:-edge_w] = False
        self.particles = []
        skipped = 0
        for i in range(len(vox)):
            ci = np.rint(vox[i]).astype(int)
            lo = ci - h
            if np.any(lo < 0) or lo[0] + N > nx or lo[1] + N > ny or lo[2] + N > nz:
                skipped += 1
                continue
            cube = tomo[lo[2]:lo[2] + N, lo[1]:lo[1] + N, lo[0]:lo[0] + N].astype(np.float32)
            e = cube[shell]
            sd = float(e.std()) or 1.0
            cube = (cube - float(e.mean())) / sd
            p = Particle()
            p.row, p.A, p.A_sub, p.c_coord = self.rows[i], A[i].copy(), A_sub[i], self.c_coord[i]
            p.coord_apix = float(coord_apix[i])
            p.centre, p.s, p.cube, p.score = ci, vox[i] - ci, cube, 0.0
            self.particles.append(p)
        self.coord_apix_default = float(coord_apix[0]) if len(coord_apix) else self.apix_tomo
        if skipped:
            log("Skipped %d particle(s) closer to the tomogram edge than half the box." % skipped)
        if len(self.particles) < 3:
            raise ValueError("Only %d particle(s) fit in the tomogram with box %d." %
                             (len(self.particles), N))
        del tomo

        diam = o.diameter if o.diameter else 0.7 * N * self.apix
        self.mask_radius = min(diam / 2.0 / self.apix, h - 4)
        self.mask = _soft_sphere(N, self.mask_radius, 3.0)
        self.box_mask = _soft_sphere(N, h - 3, 3.0)

        # Fourier geometry
        self.kr = N * self.apix / float(o.lowpass)
        if self.kr > h - 2:
            self.kr = h - 2.0
            log("Low-pass is finer than the box allows; using %.1f A."
                % (N * self.apix / self.kr))
        kmax = self.kr + 2.0
        k = _int_ball(kmax)
        k = k[_half_space(k)]
        kn = np.linalg.norm(k, axis=1)
        k = k[kn >= 1.5]
        kn = np.linalg.norm(k, axis=1)
        bp = np.ones(len(k), np.float32)
        ramp = kn > self.kr
        bp[ramp] = 0.5 + 0.5 * np.cos(np.pi * (kn[ramp] - self.kr) / 2.0)
        self.k = k.astype(np.float64)
        self.k2f = (2.0 * k).astype(np.float32)
        self.Wk = geo.wedge_mask(k[:, 0], k[:, 1], k[:, 2], o.min_tilt, o.max_tilt)
        self.wbp2 = (self.Wk * bp * bp).astype(np.float32)

        # padded (2x) reference grid in the reference frame
        self.RQ = 2.0 * kmax + 1.0
        self.K2 = int(math.ceil(self.RQ)) + 2
        q = _int_ball(self.RQ)
        keep = _half_space(q) | np.all(q == 0, axis=1)
        self.q = q[keep].astype(np.float64)
        S = 2 * self.K2 + 1
        self.q_idx = ((self.q[:, 2] + self.K2) * S + (self.q[:, 1] + self.K2)) * S + (self.q[:, 0] + self.K2)
        self.q_idx_neg = ((-self.q[:, 2] + self.K2) * S + (-self.q[:, 1] + self.K2)) * S + (-self.q[:, 0] + self.K2)
        self.q_idx = self.q_idx.astype(np.int64)
        self.q_idx_neg = self.q_idx_neg.astype(np.int64)

        # pruned DFT matrices for the padded particle transform
        a = np.arange(-self.K2, self.K2 + 1)
        x = np.arange(N) - h
        self.E = np.exp(-2j * np.pi * np.outer(x, a) / (2.0 * N)).astype(np.complex64)
        # unpadded alignment points are the padded cube's even indices
        kk = (2 * k + self.K2).astype(np.int64)
        self.k_idx = (kk[:, 2] * S + kk[:, 1]) * S + kk[:, 0]

        # shift grids: whole voxels around the current shift (coarse stage), then
        # quarter voxels around the best one (fine stage), so that rotations are never
        # chosen to make up for a shift the grid cannot express
        T = float(o.shift_range)
        t = _int_ball(T + 1.0)
        self.shifts = t.astype(np.float64)
        self.Eshift = np.exp(2j * np.pi * (self.k @ self.shifts.T) / N).astype(np.complex64)
        self.shift_lookup = {tuple(v): j for j, v in enumerate(t)}
        g = np.arange(-2, 3)
        fx, fy, fz = np.meshgrid(g, g, g, indexing="ij")
        f = np.stack([fx.ravel(), fy.ravel(), fz.ravel()], axis=1)
        self.fine_shifts = f * 0.25
        self.Efine = np.exp(2j * np.pi * (self.k @ self.fine_shifts.T) / N).astype(np.complex64)
        self.fine_lookup = {tuple(v): j for j, v in enumerate(f)}

        fine = o.fine_step if o.fine_step else o.ang_step / 2.5
        self.rot1 = geo.local_rotation_grid(o.ang_step, max(1, round(o.ang_range / o.ang_step)))
        self.rot2 = geo.local_rotation_grid(fine, 2)
        self.threads = o.threads or os.cpu_count() or 1
        log("LocalSTA: %d particles, box %d at %.3g A/voxel (bin %d), mask diameter %.0f A, "
            "low-pass %.1f A, %d+%d rotations, %d shifts, wedge %g..%g deg, leave-one-out %s. "
            "Setup %.1f s." % (len(self.particles), N, self.apix, self.b, 2 * self.mask_radius * self.apix,
                               N * self.apix / self.kr, len(self.rot1), len(self.rot2), len(self.shifts),
                               o.min_tilt, o.max_tilt, "on" if o.leave_one_out else "off",
                               time.time() - t0))

    # --- Fourier pieces ------------------------------------------------------

    def _padded_ft(self, cube):
        """Padded (2x) Fourier transform of the masked cube, as a full cube [kz, ky, kx]."""
        p = (cube * self.mask).astype(np.float32)
        E = self.E
        t1 = np.tensordot(p, E, axes=([2], [0]))     # z, y, a
        t2 = np.tensordot(t1, E, axes=([1], [0]))    # z, a, b
        t3 = np.tensordot(t2, E, axes=([0], [0]))    # a, b, c
        return np.ascontiguousarray(t3.transpose(2, 1, 0))

    def _contribution(self, G, A, s):
        """This particle's share of the reference: values and wedge weights on the
        reference grid points self.q (reference frame, padded units)."""
        kp = self.q @ A.T                            # A @ q for every q
        w = geo.wedge_mask(kp[:, 0], kp[:, 1], kp[:, 2], self.o.min_tilt, self.o.max_tilt)
        v = _interp_complex(G, kp, self.K2)
        ph = np.exp(2j * np.pi * (kp @ s) / (2.0 * self.N)).astype(np.complex64)
        return (v * ph * w).astype(np.complex64), w

    def _reference_cube(self, num, den):
        S = 2 * self.K2 + 1
        R = np.where(den > 0.5, num / np.maximum(den, 1e-6), 0).astype(np.complex64)
        cube = np.zeros(S * S * S, np.complex64)
        cube[self.q_idx_neg] = np.conj(R)
        cube[self.q_idx] = R
        return cube.reshape(S, S, S)

    def _score(self, P, Rc, rots, E):
        """Scores (n_rot, n_shift) of rotations `rots` (n, 3, 3), full orientations,
        for the shifts whose phases are the columns of E."""
        q = np.matmul(self.k2f[None, :, :], rots.astype(np.float32))  # (2k)^T A = (2 A^T k)^T
        Rv = _interp_complex(Rc, q, self.K2)                     # (b, n)
        norm = np.sqrt(2.0 * np.sum(self.wbp2 * (Rv.real ** 2 + Rv.imag ** 2), axis=1)) + 1e-12
        Q = (P * self.wbp2)[None, :] * np.conj(Rv)
        cc = 2.0 * np.real(Q @ E)
        return cc / norm[:, None]

    def _subvoxel(self, sc_row, j):
        """Parabolic refinement of the best point of the quarter-voxel grid (voxels)."""
        idx = np.rint(self.fine_shifts[j] / 0.25).astype(int)
        t = self.fine_shifts[j].copy()
        best = sc_row[j]
        for ax in range(3):
            e = np.zeros(3, int)
            e[ax] = 1
            jm = self.fine_lookup.get(tuple(idx - e))
            jp = self.fine_lookup.get(tuple(idx + e))
            if jm is None or jp is None:
                continue
            a, c = sc_row[jm], sc_row[jp]
            d = a - 2 * best + c
            if d < 0:
                t[ax] += 0.25 * float(np.clip(0.5 * (a - c) / d, -0.5, 0.5))
        return t

    def _align_one(self, i, S_num, S_den):
        p = self.particles[i]
        G = self._padded_ft(p.cube)
        c_old, w_old = self._contribution(G, p.A, p.s)
        if self.o.leave_one_out:
            Rc = self._reference_cube(S_num - c_old, S_den - w_old)
        else:
            Rc = self._reference_cube(S_num, S_den)
        P = G.ravel()[self.k_idx] * self.Wk
        T = float(self.o.shift_range)
        # coarse: rotations around the current pose, whole-voxel shifts around the current shift
        P1 = P * np.exp(2j * np.pi * (self.k @ p.s) / self.N).astype(np.complex64)
        rots1 = self.rot1 @ p.A
        sc1 = self._score(P1, Rc, rots1, self.Eshift)
        absn = np.linalg.norm(p.s + self.shifts, axis=1)
        sc1[:, absn > T] = -np.inf
        if not np.isfinite(sc1).any():          # current shift outside the range: recentre
            sc1 = self._score(P, Rc, rots1, self.Eshift)
            sc1[:, np.linalg.norm(self.shifts, axis=1) > T] = -np.inf
            base = np.zeros(3)
        else:
            base = p.s
        b1, j1 = divmod(int(np.argmax(sc1)), sc1.shape[1])
        t1 = base + self.shifts[j1]
        # fine: rotations around the best, quarter-voxel shifts around the best
        P2 = P * np.exp(2j * np.pi * (self.k @ t1) / self.N).astype(np.complex64)
        rots2 = self.rot2 @ rots1[b1]
        sc2 = self._score(P2, Rc, rots2, self.Efine)
        b2, j = divmod(int(np.argmax(sc2)), sc2.shape[1])
        A_new = rots2[b2]
        s_new = t1 + self._subvoxel(sc2[b2], j)
        c_new, w_new = self._contribution(G, A_new, s_new)
        return i, A_new, s_new, float(sc2[b2, j]), c_new, w_new

    def _initial_sums(self):
        nq = len(self.q)
        num = np.zeros(nq, np.complex64)
        den = np.zeros(nq, np.float32)

        def one(p):
            return self._contribution(self._padded_ft(p.cube), p.A, p.s)

        with ThreadPoolExecutor(self.threads) as ex:
            for c, w in ex.map(one, self.particles):
                num += c
                den += w
        return num, den

    def run(self):
        o = self.o
        t0 = time.time()
        num, den = self._initial_sums()
        self.log("Starting average from the STAR poses: %.1f s." % (time.time() - t0))
        n = len(self.particles)
        self.history = []
        for it in range(1, int(o.max_iter) + 1):
            ti = time.time()
            new_num = np.zeros_like(num)
            new_den = np.zeros_like(den)
            results = [None] * n
            done = 0
            with ThreadPoolExecutor(self.threads) as ex:
                futs = [ex.submit(self._align_one, i, num, den) for i in range(n)]
                for f in futs:
                    i, A_new, s_new, score, c_new, w_new = f.result()
                    results[i] = (A_new, s_new, score)
                    new_num += c_new
                    new_den += w_new
                    done += 1
                    if done % 25 == 0 or done == n:
                        self.status("LocalSTA iteration %d: %d/%d particles" % (it, done, n))
            dang = np.empty(n)
            dsh = np.empty(n)
            for i, (A_new, s_new, score) in enumerate(results):
                p = self.particles[i]
                dang[i] = geo.rotation_angle_deg(p.A, A_new)
                dsh[i] = float(np.linalg.norm(s_new - p.s))
                p.A, p.s, p.score = A_new, s_new, score
            num, den = new_num, new_den
            ma, ms = float(np.median(dang)), float(np.median(dsh))
            self.history.append((it, ma, ms, float(np.mean([p.score for p in self.particles]))))
            self.log("Iteration %d: median change %.2f deg, %.2f voxel (%.1f A); mean score %.4f; %.1f s"
                     % (it, ma, ms, ms * self.apix, self.history[-1][3], time.time() - ti))
            if ma < o.converge_angle and ms < o.converge_shift:
                self.log("Converged.")
                break
        self.log("Refinement finished in %.1f s." % (time.time() - t0))
        return self

    # --- outputs ------------------------------------------------------------

    def average(self, lowpass=None):
        """Wedge-weighted average of all particles (no leave-one-out), real space [z, y, x]."""
        N, h = self.N, self.N // 2
        g = np.arange(N) - h
        Z, Y, X = np.meshgrid(g, g, g, indexing="ij")
        xr = np.stack([X.ravel(), Y.ravel(), Z.ravel()], axis=1).astype(np.float64)
        kz = np.fft.fftfreq(N) * N
        kx = np.fft.rfftfreq(N) * N
        KZ, KY, KX = np.meshgrid(kz, kz, kx, indexing="ij")
        kq = np.stack([KX.ravel(), KY.ravel(), KZ.ravel()], axis=1)
        num = np.zeros(KX.shape, np.complex128)
        den = np.zeros(KX.shape, np.float64)

        def one(p):
            xt = xr @ p.A.T + p.s + h
            v = _interp_real(p.cube * self.box_mask, xt).reshape(N, N, N)
            F = np.fft.rfftn(np.fft.ifftshift(v))
            kp = kq @ p.A.T
            w = geo.wedge_mask(kp[:, 0], kp[:, 1], kp[:, 2], self.o.min_tilt, self.o.max_tilt)
            return F, w.reshape(KX.shape)

        with ThreadPoolExecutor(self.threads) as ex:
            for F, w in ex.map(one, self.particles):
                num += F * w
                den += w
        avg = np.where(den > 0.5, num / np.maximum(den, 1e-9), 0)
        if lowpass:
            kr = N * self.apix / float(lowpass)
            kn = np.sqrt(KX ** 2 + KY ** 2 + KZ ** 2)
            f = np.clip(0.5 + 0.5 * np.cos(np.pi * (kn - kr) / 2.0), 0, 1)
            f[kn <= kr] = 1.0
            avg = avg * f
        out = np.fft.fftshift(np.fft.irfftn(avg, s=(N, N, N))).astype(np.float32)
        return out

    def update_star(self):
        """Write the refined poses into the STAR blocks.

        Angles go to rlnAngleRot/Tilt/Psi. Positions: if the file had origin columns, the
        coordinates are kept and rlnOrigin*Angst (and pixel origins, if present) updated, as
        RELION does; otherwise the coordinates themselves are moved, so simple STAR files stay
        simple."""
        pb = self.pb
        nrow = len(pb.rows)
        idx = {p.row: p for p in self.particles}
        ang = {lab: (pb.get(lab, float) if pb.has(lab) else [0.0] * nrow)
               for lab in ("rlnAngleRot", "rlnAngleTilt", "rlnAnglePsi")}
        new_ang = {k: list(v) for k, v in ang.items()}
        for r, p in idx.items():
            e = geo.matrix_to_euler(p.A_sub.T @ p.A)
            new_ang["rlnAngleRot"][r], new_ang["rlnAngleTilt"][r], new_ang["rlnAnglePsi"][r] = e
        for lab, v in new_ang.items():
            pb.set(lab, v)

        def pos_c_of(p):
            vox = (p.centre + p.s) * self.b                       # unbinned tomogram voxels
            return vox * self.apix_tomo - self.dims_xyz * self.apix_tomo / 2.0

        if self.has_origin:
            if pb.has("rlnOriginXAngst"):
                o = [pb.get("rlnOrigin%sAngst" % k, float) for k in "XYZ"]
            else:
                o = [pb.get("rlnOrigin%s" % k, float) for k in "XYZ"]
                o = [[v * self._row_apix(r) for r, v in enumerate(col)] for col in o]
            for r, p in idx.items():
                origin = p.A_sub.T @ (p.c_coord - pos_c_of(p))
                for k in range(3):
                    o[k][r] = origin[k]
            for k, a in enumerate("XYZ"):
                pb.set("rlnOrigin%sAngst" % a, o[k])
                if pb.has("rlnOrigin%s" % a):
                    pb.set("rlnOrigin%s" % a, [v / self._row_apix(r) for r, v in enumerate(o[k])])
        else:
            if self.centred:
                labs = ["rlnCenteredCoordinate%sAngst" % a for a in "XYZ"]
            else:
                labs = ["rlnCoordinate%s" % a for a in "XYZ"]
            cols = [pb.get(l, float) for l in labs]
            for r, p in idx.items():
                pc = pos_c_of(p)
                if self.centred:
                    v = pc
                else:
                    v = (pc + self.dims_xyz * self.apix_tomo / 2.0) / p.coord_apix
                for k in range(3):
                    cols[k][r] = v[k]
            for l, v in zip(labs, cols):
                pb.set(l, v)
        return self.blocks

    def _row_apix(self, r):
        if not hasattr(self, "_apix_by_row"):
            self._apix_by_row = {p.row: p.coord_apix for p in self.particles}
        return self._apix_by_row.get(r, self.coord_apix_default)
