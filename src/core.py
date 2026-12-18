"""LocalSTA engine: quick local subtomogram averaging from a STAR file and one tomogram.

Pure numpy; no ChimeraX imports, so it can be tested and run on its own.

Per iteration:
  * The reference is the given map (first iteration only) or the plain average of the
    particles at their current poses (the average of the STAR poses to start with).
  * Each particle is scored against the reference over a cubic grid of small rotations
    around its current orientation (default +-12 deg in 3 deg steps) and all shifts within
    shift_range at once, by a band-limited cross-correlation that compares only the
    frequencies the particle measured (its missing wedge).
  * The new average is the plain mean of the particles turned back by their poses
    (no missing-wedge correction), and becomes the next reference.
"""

import math
import os
import re
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np

from . import geometry as geo
from .star import find_particle_block, optics_value


class Options:
    def __init__(self, **kw):
        self.box = 48                # cube edge, voxels after binning
        self.bin = 1                 # integer binning of the tomogram
        self.diameter = None         # mask diameter (A); if None, mask_fraction of the box
        self.mask_fraction = 0.7     # mask diameter as a fraction of the box
        self.lowpass = 40.0          # alignment low-pass (A)
        self.avg_lowpass = 30.0      # low-pass of the saved averages (A); None or 0: unfiltered
        self.ang_range = 12.0        # search radius around each orientation (deg)
        self.ang_step = 4.0          # angular step (deg)
        self.shift_range = 2.0       # shift search radius (voxels after binning)
        self.iterations = 2
        self.wedge = True            # compare only measured frequencies when aligning
        self.min_tilt = -60.0
        self.max_tilt = 60.0
        self.tomo_name = None        # rlnTomoName to use if the STAR holds several
        self.coord_apix = None       # pixel size of rlnCoordinateX/Y/Z and rlnOriginX/Y/Z
        self.threads = 0             # 0: all cores
        self.symmetry = "C1"         # RELION point group: Cn, Dn, T, O, I (I1-I4)
        self.helical = False         # also impose a helix (axis Z); symmetry is then Cn about it
        self.helical_rise = None     # A
        self.helical_twist = None    # deg
        self.helical_central = 0.5   # fraction of the box along Z used for helical symmetry
        self.wedge_average = True    # missing-wedge-weighted averages for the written maps
        for k, v in kw.items():
            if not hasattr(self, k):
                raise TypeError("unknown option %r" % k)
            if v is not None:
                setattr(self, k, v)


class Cancelled(Exception):
    pass


def detect_coord_pixel(blocks, tomo_apix):
    """Pixel size of rlnCoordinateX/Y/Z and where it came from: (value, source).
    value is None for RELION 5 centred coordinates (already in Angstrom). Order: RELION 4's
    rlnTomoTiltSeriesPixelSize, rlnImagePixelSize (per particle or in the optics table),
    else the tomogram's voxel size."""
    pb = find_particle_block(blocks)
    if pb.has("rlnCenteredCoordinateXAngst"):
        return None, "coordinates in Angstrom (rlnCenteredCoordinate)"
    v = optics_value(blocks, "rlnTomoTiltSeriesPixelSize")
    if v is not None:
        return float(v), "rlnTomoTiltSeriesPixelSize"
    if pb.has("rlnImagePixelSize") and pb.rows:
        return float(pb.get("rlnImagePixelSize")[0]), "rlnImagePixelSize"
    v = optics_value(blocks, "rlnImagePixelSize")
    if v is not None:
        return float(v), "rlnImagePixelSize (optics)"
    return float(tomo_apix), "not in the STAR; tomogram voxel size assumed"


def star_voxels(blocks, tomo_shape_zyx, voxel_size, pixel_size, tomo_name=None):
    """Voxel positions of a STAR table's particles in the tomogram, and its size (x, y, z)."""
    opts = Options(coord_apix=pixel_size, tomo_name=tomo_name)
    res = _particle_geometry(blocks, tomo_shape_zyx, float(voxel_size), opts, lambda m: None)
    dims = np.array(tomo_shape_zyx[::-1], float)
    return res[5] / float(voxel_size) + dims / 2.0, dims


def placement_report(vox, dims):
    """(text, ok): how many particles fall inside the tomogram and where they sit."""
    n = len(vox)
    if not n:
        return "no particles", False
    inside = np.all((vox >= 0) & (vox <= dims - 1), axis=1)
    lo, hi = vox.min(axis=0), vox.max(axis=0)
    span = "x %.0f-%.0f, y %.0f-%.0f, z %.0f-%.0f of %d x %d x %d voxels" % (
        lo[0], hi[0], lo[1], hi[1], lo[2], hi[2], dims[0], dims[1], dims[2])
    frac = (hi - lo) / np.maximum(dims, 1)
    bunched = n >= 10 and frac[0] < 0.1 and frac[1] < 0.1
    ok = inside.mean() >= 0.9 and not bunched
    text = "%d of %d particles inside the tomogram; %s" % (inside.sum(), n, span)
    if not ok:
        text += (". They bunch into a small corner: check the pixel sizes." if bunched else
                 ". Check the pixel sizes.")
    return text, ok


def lowpass_map(vol, apix, res, edge=2.0):
    """Low-pass a cubic map to `res` Angstrom with a soft cosine edge `edge` Fourier voxels wide.
    Does nothing if res is None/0 or finer than Nyquist."""
    if not res or res <= 2.0 * apix:
        return vol
    n = vol.shape[0]
    kz = np.fft.fftfreq(n) * n
    kx = np.fft.rfftfreq(n) * n
    kn = np.sqrt(kz[:, None, None] ** 2 + kz[None, :, None] ** 2 + kx[None, None, :] ** 2)
    kr = n * apix / float(res)
    f = np.clip(0.5 + 0.5 * np.cos(np.pi * (kn - kr) / edge), 0.0, 1.0)
    f[kn <= kr] = 1.0
    f[kn >= kr + edge] = 0.0
    return np.fft.irfftn(np.fft.rfftn(vol) * f, s=vol.shape).astype(np.float32)


def next_output_number(folder, prefix):
    """1 + the highest NNN of existing <prefix>_aveNNN.mrc files in folder."""
    pat = re.compile(re.escape(prefix) + r"_ave(\d+)\.mrc$")
    nums = [int(m.group(1)) for f in os.listdir(folder or ".") for m in [pat.match(f)] if m]
    return max(nums) + 1 if nums else 1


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


try:                                    # ChimeraX ships scipy; its C interpolation is faster
    from scipy.ndimage import map_coordinates as _map_coordinates
except ImportError:                     # pragma: no cover
    _map_coordinates = None


def _interp_real(vol, coords):
    """Trilinear interpolation of a real volume [z, y, x] at coords (..., 3) (x, y, z) voxels;
    zero outside."""
    if _map_coordinates is not None and vol.dtype in (np.float32, np.float64):
        c = coords.reshape(-1, 3)
        out = _map_coordinates(vol, c[:, ::-1].T, order=1, mode="grid-constant", cval=0.0,
                               prefilter=False, output=np.float32)
        return out.reshape(coords.shape[:-1])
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
    __slots__ = ("row", "A", "A_sub", "c_coord", "coord_apix", "centre", "s", "cube", "score", "P")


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
        if opts.coord_apix:
            coord_apix, src = np.full(n, float(opts.coord_apix)), "coordPixelSize"
        else:
            v, src = detect_coord_pixel(blocks, apix)
            coord_apix = col("rlnImagePixelSize") if src == "rlnImagePixelSize" else np.full(n, v)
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


class LocalSTA:
    def __init__(self, tomogram, apix, star_blocks, options=None, reference=None,
                 log=print, progress=None):
        """tomogram: array [z, y, x]; apix: its voxel size (A).
        reference: None, or (array [z, y, x], voxel size) used as the first reference.
        progress(text, done, total) is called from worker threads."""
        self.o = o = options or Options()
        self.log = log
        self.progress = progress or (lambda text, done, total: None)
        self.cancelled = False
        t0 = time.time()
        self.apix_tomo = float(apix)
        self.b = int(o.bin)
        self.apix = self.apix_tomo * self.b
        self.N = int(o.box) + (int(o.box) % 2)
        N, h = self.N, self.N // 2
        tomo = _bin(np.asarray(tomogram, dtype=np.float32), self.b)
        self.blocks = star_blocks
        (self.pb, self.rows, A, A_sub, self.c_coord, pos_c, coord_apix,
         self.centred, self.has_origin) = _particle_geometry(star_blocks, np.shape(tomogram),
                                                             self.apix_tomo, o, log)
        self.dims_xyz = np.array(np.shape(tomogram)[::-1], dtype=np.float64)

        # cut the cubes
        vox = (pos_c / self.apix_tomo + self.dims_xyz / 2.0) / self.b
        text, ok = placement_report(vox * self.b, self.dims_xyz)
        log(("" if ok else "Warning: ") + text)
        nz, ny, nx = tomo.shape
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
            cube = (cube - float(e.mean())) / (float(e.std()) or 1.0)
            p = Particle()
            p.row, p.A, p.A_sub, p.c_coord = self.rows[i], A[i].copy(), A_sub[i], self.c_coord[i]
            p.coord_apix = float(coord_apix[i])
            p.centre, p.s, p.cube, p.score = ci, vox[i] - ci, cube, 0.0
            self.particles.append(p)
        self.coord_apix_default = float(coord_apix[0]) if len(coord_apix) else self.apix_tomo
        del tomo
        if skipped:
            log("Skipped %d particle(s) closer to the tomogram edge than half the box." % skipped)
        if len(self.particles) < 2:
            raise ValueError("Only %d particle(s) fit in the tomogram with box %d. Check the "
                             "box size and the coordinate pixel size." % (len(self.particles), N))

        diam = o.diameter if o.diameter else float(o.mask_fraction) * N * self.apix
        self.mask_radius = min(diam / 2.0 / self.apix, h - 4)
        self.mask = _soft_sphere(N, self.mask_radius, 3.0)
        self.box_mask = _soft_sphere(N, h - 3, 3.0)

        # Fourier points used for alignment (one half of Fourier space)
        self.kr = min(N * self.apix / float(o.lowpass), h - 2.0)
        kmax = self.kr + 2.0
        k = _int_ball(kmax)
        k = k[_half_space(k)]
        k = k[np.linalg.norm(k, axis=1) >= 1.5]
        kn = np.linalg.norm(k, axis=1)
        bp = np.ones(len(k), np.float32)
        ramp = kn > self.kr
        bp[ramp] = 0.5 + 0.5 * np.cos(np.pi * (kn[ramp] - self.kr) / 2.0)
        self.k = k.astype(np.float64)
        self.k2f = (2.0 * k).astype(np.float32)
        if o.wedge:
            self.Wk = geo.wedge_mask(k[:, 0], k[:, 1], k[:, 2], o.min_tilt, o.max_tilt)
        else:
            self.Wk = np.ones(len(k), np.float32)
        self.wbp2 = (self.Wk * bp * bp).astype(np.float32)
        # low-resolution subset for pre-screening the rotations
        self.lo = np.nonzero(kn <= max(self.kr / 2.0, 4.0))[0]
        km = np.mod(k, N).astype(np.int64)
        self.k_flat = (km[:, 2] * N + km[:, 1]) * N + km[:, 0]
        self.K2 = int(math.ceil(2.0 * kmax)) + 2

        # shifts: whole voxels around the current shift, limited to shift_range from the
        # cube centre; then a parabolic sub-voxel step
        T = float(o.shift_range)
        t = _int_ball(math.ceil(T) + 1.0)
        self.shifts = t.astype(np.float64)
        self.Eshift = np.exp(2j * np.pi * (self.k @ self.shifts.T) / N).astype(np.complex64)
        self.shift_lookup = {tuple(v): j for j, v in enumerate(t)}

        self.rots = geo.local_rotation_grid(o.ang_step, max(1, int(round(o.ang_range / o.ang_step))))
        self.threads = o.threads or os.cpu_count() or 1
        self.n_keep = 10

        # each particle's transform, once
        for p in self.particles:
            F = np.fft.fftn(np.fft.ifftshift(p.cube * self.mask)).ravel()
            p.P = (F[self.k_flat] * self.Wk).astype(np.complex64)

        from .symmetry import Symmetry
        self.sym = Symmetry(o.symmetry, o.helical, o.helical_rise, o.helical_twist,
                            o.helical_central)

        self.reference = None
        if reference is not None:
            self.reference = self._resample(*reference)
        log("LocalSTA: %d particles, box %d at %.4g A/voxel (bin %d), mask %.0f A, low-pass %.0f A, "
            "%d rotations (+-%g deg, %g deg steps), shifts +-%g voxel, missing wedge %s; symmetry %s; "
            "reference: %s. "
            "Setup %.1f s." % (len(self.particles), N, self.apix, self.b, 2 * self.mask_radius * self.apix,
                               N * self.apix / self.kr, len(self.rots), o.ang_range, o.ang_step, T,
                               ("%g..%g deg" % (o.min_tilt, o.max_tilt)) if o.wedge else "ignored",
                               self.sym.describe(),
                               "given map" if reference is not None else "average at the STAR poses",
                               time.time() - t0))

    def cancel(self):
        self.cancelled = True

    # --- pieces --------------------------------------------------------------

    def _resample(self, vol, apix_ref):
        """A map on this run's grid (box N, voxel self.apix), centred on the map's centre."""
        vol = np.asarray(vol, dtype=np.float32)
        N, h = self.N, self.N // 2
        g = np.arange(N) - h
        Z, Y, X = np.meshgrid(g, g, g, indexing="ij")
        c = np.array([s // 2 for s in vol.shape[::-1]], dtype=np.float64)
        xr = np.stack([X.ravel(), Y.ravel(), Z.ravel()], axis=1) * (self.apix / float(apix_ref)) + c
        return _interp_real(vol, xr).reshape(N, N, N)

    def _ref_cube(self, ref):
        """2x oversampled Fourier transform of the masked reference, as a cube centred on K2."""
        N = self.N
        pad = np.zeros((2 * N,) * 3, np.float32)
        h = N // 2
        pad[N - h:N - h + N, N - h:N - h + N, N - h:N - h + N] = ref * self.mask
        F = np.fft.fftshift(np.fft.fftn(np.fft.ifftshift(pad)))
        K2 = self.K2
        return np.ascontiguousarray(F[N - K2:N + K2 + 1, N - K2:N + K2 + 1, N - K2:N + K2 + 1]
                                    ).astype(np.complex64)

    def _score(self, P, Rc, rots, sel=None):
        """Scores (n_rot, n_shift); sel restricts the sum to a subset of Fourier points."""
        k2f, wbp2, E = self.k2f, self.wbp2, self.Eshift
        if sel is not None:
            k2f, wbp2, E, P = k2f[sel], wbp2[sel], E[sel], P[sel]
        q = np.matmul(k2f[None, :, :], rots.astype(np.float32))   # 2 A^T k
        Rv = _interp_complex(Rc, q, self.K2)
        norm = np.sqrt(2.0 * np.sum(wbp2 * (Rv.real ** 2 + Rv.imag ** 2), axis=1)) + 1e-12
        Q = (P * wbp2)[None, :] * np.conj(Rv)
        return 2.0 * np.real(Q @ E) / norm[:, None]

    def _align_one(self, p, Rc):
        if self.cancelled:
            return None
        T = float(self.o.shift_range)
        P1 = p.P * np.exp(2j * np.pi * (self.k @ p.s) / self.N).astype(np.complex64)
        bad = np.linalg.norm(p.s + self.shifts, axis=1) > T
        rots = self.rots @ p.A
        if len(rots) > 2 * self.n_keep:
            # pre-screen every rotation at half resolution, then score the best at full
            sc0 = self._score(P1, Rc, rots, self.lo)
            sc0[:, bad] = -np.inf
            keep = np.argsort(sc0.max(axis=1))[-self.n_keep:]
            rots = rots[keep]
        sc = self._score(P1, Rc, rots)
        if bad.all():                                   # drifted out: recentre
            p.s = np.zeros(3)
            return self._align_one(p, Rc)
        sc[:, bad] = -np.inf
        b, j = divmod(int(np.argmax(sc)), sc.shape[1])
        t = self.shifts[j].copy()
        row = sc[b]
        for ax in range(3):                             # parabolic sub-voxel step
            e = np.zeros(3, int)
            e[ax] = 1
            jm = self.shift_lookup.get(tuple((self.shifts[j] - e).astype(int)))
            jp = self.shift_lookup.get(tuple((self.shifts[j] + e).astype(int)))
            if jm is None or jp is None or not (np.isfinite(row[jm]) and np.isfinite(row[jp])):
                continue
            d = row[jm] - 2 * row[j] + row[jp]
            if d < 0:
                t[ax] += float(np.clip(0.5 * (row[jm] - row[jp]) / d, -0.5, 0.5))
        return rots[b], p.s + t, float(sc[b, j])

    # Fourier components measured by fewer than this fraction of the particles are divided by
    # that fraction rather than their own count, so that a few noisy measurements are not
    # blown up to full strength.
    WEDGE_FLOOR = 0.3

    def average(self):
        """Plain average of all particles turned back by their poses (no wedge correction),
        with the symmetry imposed."""
        N, h = self.N, self.N // 2
        g = np.arange(N) - h
        Z, Y, X = np.meshgrid(g, g, g, indexing="ij")
        xr = np.stack([X.ravel(), Y.ravel(), Z.ravel()], axis=1).astype(np.float64)
        total = np.zeros(N * N * N, np.float64)
        n = len(self.particles)

        def one(p):
            if self.cancelled:
                return None
            return _interp_real(p.cube * self.box_mask, xr @ p.A.T + p.s + h)

        done = 0
        with ThreadPoolExecutor(self.threads) as ex:
            for v in ex.map(one, self.particles):
                if v is None:
                    raise Cancelled()
                total += v
                done += 1
                if done % 20 == 0 or done == n:
                    self.progress("Averaging", done, n)
        avg = (total / n).reshape(N, N, N).astype(np.float32)
        return self.sym.apply(avg, self.apix)

    def weighted_average(self, floor=None):
        """Missing-wedge-weighted average: each Fourier component is divided by the number of
        particles that measured it. Point-group symmetry is applied by symmetry expansion
        (each particle counted once per symmetry copy, so the copies fill each other's
        wedges); helical symmetry is imposed on the result."""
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
        ops = self.sym.ops
        o = self.o
        n = len(self.particles)

        def one(p):
            if self.cancelled:
                return None
            nm = np.zeros(KX.shape, np.complex128)
            dn = np.zeros(KX.shape, np.float64)
            cube = p.cube * self.box_mask
            for R in ops:
                A = p.A @ R.T
                v = _interp_real(cube, xr @ A.T + p.s + h).reshape(N, N, N)
                F = np.fft.rfftn(np.fft.ifftshift(v))
                kp = kq @ A.T
                w = geo.wedge_mask(kp[:, 0], kp[:, 1], kp[:, 2], o.min_tilt, o.max_tilt).reshape(KX.shape)
                nm += F * w
                dn += w
            return nm, dn

        done = 0
        with ThreadPoolExecutor(self.threads) as ex:
            for r in ex.map(one, self.particles):
                if r is None:
                    raise Cancelled()
                num += r[0]
                den += r[1]
                done += 1
                if done % 10 == 0 or done == n:
                    self.progress("Missing-wedge-weighted average", done, n)
        if floor is None:
            floor = self.WEDGE_FLOOR
        avg = num / np.maximum(den, max(1.0, floor * n * len(ops)))
        out = np.fft.fftshift(np.fft.irfftn(avg, s=(N, N, N))).astype(np.float32)
        if self.sym.helical:
            from .symmetry import helical_symmetrize
            out = helical_symmetrize(out, self.apix, self.sym.rise, self.sym.twist, self.sym.central)
        return out

    # --- the loop -------------------------------------------------------------

    def run(self, on_average=None):
        """Iterate. on_average(iteration, map) is called with the starting average (iteration 0,
        only when no reference was given) and after every iteration."""
        o = self.o
        t0 = time.time()
        n = len(self.particles)
        if self.reference is None:
            ref = self.average()
            if on_average:
                on_average(0, ref)
        else:
            ref = self.sym.apply(self.reference, self.apix)
        for it in range(1, int(o.iterations) + 1):
            ti = time.time()
            Rc = self._ref_cube(ref)
            results = []
            with ThreadPoolExecutor(self.threads) as ex:
                for k, r in enumerate(ex.map(lambda p: self._align_one(p, Rc), self.particles), 1):
                    if r is None:
                        raise Cancelled()
                    results.append(r)
                    if k % 10 == 0 or k == n:
                        self.progress("Iteration %d of %d: aligning" % (it, o.iterations), k, n)
            dang = np.empty(n)
            dsh = np.empty(n)
            for i, (A_new, s_new, score) in enumerate(results):
                p = self.particles[i]
                dang[i] = geo.rotation_angle_deg(p.A, A_new)
                dsh[i] = float(np.linalg.norm(s_new - p.s))
                p.A, p.s, p.score = A_new, s_new, score
            ref = self.average()
            self.log("Iteration %d: median change %.2f deg, %.2f voxel (%.1f A); %.1f s"
                     % (it, float(np.median(dang)), float(np.median(dsh)),
                        float(np.median(dsh)) * self.apix, time.time() - ti))
            if on_average:
                on_average(it, ref)
        self.log("LocalSTA finished in %.1f s." % (time.time() - t0))
        return ref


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
