"""Synthetic test: a tomogram with ~300 copies of a known object at known poses,
a missing wedge and noise; a STAR file with perturbed poses. Checks that LocalSTA
recovers the poses and improves the average, and times it.

usage: python synthetic.py [outdir] [--noise X] [--box N] [--pure-noise]
"""

import argparse
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "_pkg"))
from localsta import core, geometry as geo, mrcio, star   # noqa: E402


def make_reference(n, apix, rng):
    """Asymmetric object about 300 A across: Gaussian blobs plus a rod."""
    h = n // 2
    g = np.arange(n) - h
    Z, Y, X = np.meshgrid(g, g, g, indexing="ij")
    ref = np.zeros((n, n, n), np.float32)
    blobs = [((-6, 3, 2), 3.5, 1.0), ((5, -4, 1), 3.0, 0.9), ((1, 7, -5), 2.5, 0.8),
             ((-2, -8, 4), 2.2, 0.7), ((8, 6, 6), 2.0, 0.6), ((0, 0, -9), 2.8, 0.8),
             ((-9, -3, -6), 2.0, 0.5), ((3, 2, 8), 1.8, 0.6)]
    for (cx, cy, cz), sg, a in blobs:
        ref += a * np.exp(-((X - cx) ** 2 + (Y - cy) ** 2 + (Z - cz) ** 2) / (2 * sg * sg))
    # a rod along a tilted axis
    d = np.array([0.6, 0.3, 0.74]); d /= np.linalg.norm(d)
    P = np.stack([X, Y, Z], -1).astype(np.float64)
    t = P @ d
    perp = np.linalg.norm(P - t[..., None] * d, axis=-1)
    ref += 0.6 * np.exp(-perp ** 2 / (2 * 1.5 ** 2)) * (np.abs(t) < 11)
    return ref


def random_rotations(n, rng):
    q = rng.normal(size=(n, 4))
    q /= np.linalg.norm(q, axis=1, keepdims=True)
    w, x, y, z = q.T
    R = np.empty((n, 3, 3))
    R[:, 0, 0] = 1 - 2 * (y * y + z * z); R[:, 0, 1] = 2 * (x * y - z * w); R[:, 0, 2] = 2 * (x * z + y * w)
    R[:, 1, 0] = 2 * (x * y + z * w); R[:, 1, 1] = 1 - 2 * (x * x + z * z); R[:, 1, 2] = 2 * (y * z - x * w)
    R[:, 2, 0] = 2 * (x * z - y * w); R[:, 2, 1] = 2 * (y * z + x * w); R[:, 2, 2] = 1 - 2 * (x * x + y * y)
    return R


def lp_cc(a, b, apix, res, mask):
    n = a.shape[0]
    k = np.fft.fftfreq(n) * n
    kn = np.sqrt(k[:, None, None] ** 2 + k[None, :, None] ** 2 + k[None, None, :] ** 2)
    f = (kn <= n * apix / res).astype(float)
    fa = np.real(np.fft.ifftn(np.fft.fftn(a) * f)) * mask
    fb = np.real(np.fft.ifftn(np.fft.fftn(b) * f)) * mask
    fa -= fa[mask > 0.5].mean(); fb -= fb[mask > 0.5].mean()
    return float(np.sum(fa * fb) / np.sqrt(np.sum(fa * fa) * np.sum(fb * fb)))


def band_cc(x, y, apix, lo, hi, mask):
    n = x.shape[0]
    k = np.fft.fftfreq(n) * n
    kn = np.sqrt(k[:, None, None] ** 2 + k[None, :, None] ** 2 + k[None, None, :] ** 2)
    fx, fy = np.fft.fftn(x * mask), np.fft.fftn(y * mask)
    sel = (kn >= n * apix / hi) & (kn <= n * apix / lo)
    return float(np.real(np.sum(fx[sel] * np.conj(fy[sel]))) /
                 np.sqrt(np.sum(abs(fx[sel]) ** 2) * np.sum(abs(fy[sel]) ** 2)))


def lp_rms(x, apix, res, mask):
    n = x.shape[0]
    k = np.fft.fftfreq(n) * n
    kn = np.sqrt(k[:, None, None] ** 2 + k[None, :, None] ** 2 + k[None, None, :] ** 2)
    y = np.real(np.fft.ifftn(np.fft.fftn(x) * (kn <= n * apix / res))) * mask
    return float(np.sqrt(np.mean(y[mask > 0.5] ** 2)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("outdir", nargs="?", default="/tmp/localsta_synth")
    ap.add_argument("--noise", type=float, default=3.0, help="noise std relative to signal std in particles")
    ap.add_argument("--box", type=int, default=48)
    ap.add_argument("--pose-error", type=float, default=3.0, help="deg, std of STAR angle error")
    ap.add_argument("--pure-noise", action="store_true", help="no particles at all (bias test)")
    ap.add_argument("--threads", type=int, default=0)
    ap.add_argument("--lowpass", type=float, default=40.0)
    ap.add_argument("--iterations", type=int, default=3)
    ap.add_argument("--ang-range", type=float, default=12.0)
    ap.add_argument("--ang-step", type=float, default=3.0)
    ap.add_argument("--shift-range", type=float, default=2.0)
    ap.add_argument("--npart", type=int, default=0, help="use only this many particles in the STAR")
    ap.add_argument("--reference", choices=["none", "truth"], default="none",
                    help="truth: the true map, low-passed to 40 A, as the first reference")
    ap.add_argument("--symmetry", default="C1", help="make the object symmetric and impose it (Cn, Dn, T, O, I)")
    ap.add_argument("--wedge-average", action="store_true",
                    help="also compare the missing-wedge-weighted average with the plain one")
    ap.add_argument("--orient", choices=["random", "filament"], default="random",
                    help="filament: particles lie in the tomogram plane with similar psi (like "
                         "doublets), so their missing wedges overlap in the reference frame")
    ap.add_argument("--format", choices=["relion5", "relion4", "simple"], default="relion5",
                    help="STAR layout to write and read back")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    rng = np.random.default_rng(1)
    apix = 10.0
    nref = 48
    ref = make_reference(nref, apix, rng)
    if args.symmetry.upper() != "C1":
        from localsta.symmetry import parse, point_symmetrize
        ref = point_symmetrize(ref, parse(args.symmetry)[1])

    nx, ny, nz = 600, 600, 80
    xs = 26 + 32 * np.arange(18)
    ys = 26 + 32 * np.arange(17)
    pos = np.array([(x, y, 40) for y in ys for x in xs], dtype=np.float64)
    pos += rng.uniform(-0.5, 0.5, pos.shape)
    pos[:, 2] += rng.uniform(-4, 4, len(pos))
    npart = len(pos)
    A_true = random_rotations(npart, rng)
    if args.orient == "filament":
        A_true = np.array([geo.euler_to_matrix(r, t, p) for r, t, p in zip(
            rng.uniform(-180, 180, npart), rng.normal(90, 8, npart), rng.normal(0, 15, npart))])

    t0 = time.time()
    tomo = np.zeros((nz, ny, nx), np.float32)
    h = nref // 2
    g = np.arange(nref) - h
    Z, Y, X = np.meshgrid(g, g, g, indexing="ij")
    loc = np.stack([X.ravel(), Y.ravel(), Z.ravel()], 1).astype(np.float64)
    if not args.pure_noise:
        for i in range(npart):
            ci = np.rint(pos[i]).astype(int)
            xt = loc + ci                       # tomogram voxel coords
            xr = (xt - pos[i]) @ A_true[i] + h  # A^T (x - pos) + centre
            v = core._interp_real(ref, xr).reshape(nref, nref, nref)
            tomo[ci[2] - h:ci[2] + h, ci[1] - h:ci[1] + h, ci[0] - h:ci[0] + h] += v
    sig_sd = float(ref[ref > 0.05 * ref.max()].std()) if not args.pure_noise else 1.0
    tomo += rng.normal(0, args.noise * sig_sd, tomo.shape).astype(np.float32)
    F = np.fft.rfftn(tomo)
    kz = np.fft.fftfreq(nz); ky = np.fft.fftfreq(ny); kx = np.fft.rfftfreq(nx)
    W = geo.wedge_mask(kx[None, None, :] * np.ones((nz, ny, 1)), 0, kz[:, None, None] * np.ones((1, ny, len(kx))),
                       -60, 60)
    tomo = np.fft.irfftn(F * W, s=tomo.shape).astype(np.float32)
    del F, W
    print("tomogram built in %.1f s, %d particles" % (time.time() - t0, npart))

    # STAR with perturbed poses (RELION 5 style)
    ang = np.abs(rng.normal(0, args.pose_error, npart))
    axis = rng.normal(size=(npart, 3)); axis /= np.linalg.norm(axis, axis=1, keepdims=True)
    dR = geo.axis_angle_matrices(axis * ang[:, None])
    A_star = dR @ A_true
    pos_star = pos + rng.normal(0, 0.7, pos.shape)
    if args.npart:
        sel = rng.choice(npart, args.npart, replace=False)
        A_true, A_star, pos, pos_star = A_true[sel], A_star[sel], pos[sel], pos_star[sel]
        npart = len(sel)
    dims = np.array([nx, ny, nz], float)
    cen = pos_star * apix - dims * apix / 2
    eul = [geo.matrix_to_euler(A_star[i]) for i in range(npart)]
    if args.format == "relion5":
        ob = star.StarBlock("optics"); ob.is_loop = True
        ob.labels = ["rlnOpticsGroup", "rlnTomoTiltSeriesPixelSize"]; ob.rows = [["1", "10.0"]]
        pb = star.StarBlock("particles"); pb.is_loop = True
        pb.labels = ["rlnTomoName", "rlnCenteredCoordinateXAngst", "rlnCenteredCoordinateYAngst",
                     "rlnCenteredCoordinateZAngst", "rlnAngleRot", "rlnAngleTilt", "rlnAnglePsi",
                     "rlnOriginXAngst", "rlnOriginYAngst", "rlnOriginZAngst", "rlnOpticsGroup"]
        for i in range(npart):
            pb.rows.append(["TS_01"] + ["%.3f" % v for v in cen[i]] + ["%.4f" % v for v in eul[i]] +
                           ["0", "0", "0", "1"])
        blocks_out = [ob, pb]
    elif args.format == "relion4":
        # coordinates in unbinned tilt-series pixels (2.5 A), the tomogram binned 4x (10 A)
        ob = star.StarBlock("optics"); ob.is_loop = True
        ob.labels = ["rlnOpticsGroup", "rlnTomoTiltSeriesPixelSize", "rlnImagePixelSize"]
        ob.rows = [["1", "2.5", "10.0"]]
        pb = star.StarBlock("particles"); pb.is_loop = True
        pb.labels = ["rlnTomoName", "rlnCoordinateX", "rlnCoordinateY", "rlnCoordinateZ",
                     "rlnAngleRot", "rlnAngleTilt", "rlnAnglePsi",
                     "rlnOriginXAngst", "rlnOriginYAngst", "rlnOriginZAngst", "rlnOpticsGroup"]
        for i in range(npart):
            pb.rows.append(["TS_01"] + ["%.3f" % v for v in pos_star[i] * 4] +
                           ["%.4f" % v for v in eul[i]] + ["0", "0", "0", "1"])
        blocks_out = [ob, pb]
    else:
        # simple: one unnamed block, coordinates in tomogram pixels, rlnImagePixelSize per row
        pb = star.StarBlock(""); pb.is_loop = True
        pb.labels = ["rlnCoordinateX", "rlnCoordinateY", "rlnCoordinateZ", "rlnAngleRot",
                     "rlnAngleTilt", "rlnAnglePsi", "rlnHelicalTubeID", "rlnTomoName", "rlnImagePixelSize"]
        for i in range(npart):
            pb.rows.append(["%.6f" % v for v in pos_star[i]] + ["%.6f" % v for v in eul[i]] +
                           ["1", "TS_01", "10.000000"])
        blocks_out = [pb]
    star_path = os.path.join(args.outdir, "particles.star")
    star.write_star(star_path, blocks_out)
    tomo_path = os.path.join(args.outdir, "tomogram.mrc")
    mrcio.write_mrc(tomo_path, tomo, apix)
    mrcio.write_mrc(os.path.join(args.outdir, "truth.mrc"), ref, apix)

    # run LocalSTA from the files, as a user would
    vol, a = mrcio.read_mrc(tomo_path)
    blocks = star.read_star(star_path)
    opts = core.Options(box=args.box, lowpass=args.lowpass, iterations=args.iterations,
                        ang_range=args.ang_range, ang_step=args.ang_step,
                        shift_range=args.shift_range, threads=args.threads, symmetry=args.symmetry)
    refarg = None
    if args.reference == "truth":
        refarg = (np.fft.irfftn(np.fft.rfftn(ref) * (np.sqrt(
            np.fft.fftfreq(nref)[:, None, None] ** 2 + np.fft.fftfreq(nref)[None, :, None] ** 2 +
            np.fft.rfftfreq(nref)[None, None, :] ** 2) <= apix / 40.0), s=ref.shape).astype(np.float32), apix)
    t0 = time.time()
    sta = core.LocalSTA(vol, a, blocks, opts, reference=refarg)
    avg0 = sta.average()
    avg1 = sta.run()
    t_total = time.time() - t0
    mrcio.write_mrc(os.path.join(args.outdir, "average_start.mrc"), avg0, sta.apix)
    mrcio.write_mrc(os.path.join(args.outdir, "average.mrc"), avg1, sta.apix)
    star.write_star(os.path.join(args.outdir, "particles_localsta.star"), sta.update_star())

    # pose errors against the truth
    rows = [p.row for p in sta.particles]
    A_fin = np.array([p.A for p in sta.particles])
    s_fin = np.array([p.centre + p.s for p in sta.particles])
    e0 = geo.rotation_angle_deg(A_true[rows], A_star[rows])
    e1 = geo.rotation_angle_deg(A_true[rows], A_fin)
    d0 = np.linalg.norm(pos_star[rows] - pos[rows], axis=1)
    d1 = np.linalg.norm(s_fin - pos[rows], axis=1)
    # check the written STAR reproduces the refined poses
    b2 = star.read_star(os.path.join(args.outdir, "particles_localsta.star"))
    sta2 = core.LocalSTA(vol, a, b2, core.Options(box=args.box), log=lambda m: None)
    rt = {p.row: p for p in sta2.particles}
    common = [k for k, r in enumerate(rows) if r in rt]
    A_rt = np.array([rt[rows[k]].A for k in common])
    s_rt = np.array([rt[rows[k]].centre + rt[rows[k]].s for k in common])
    print("STAR round trip (%d particles): max angle %.4f deg, max shift %.4f voxel"
          % (len(common), geo.rotation_angle_deg(A_fin[common], A_rt).max(),
             np.abs(s_rt - s_fin[common]).max()))

    n = args.box
    pad = (n - nref) // 2
    truth = np.pad(ref, pad) if pad > 0 else ref
    mask = core._soft_sphere(n, 17, 3)
    print("angle error  (deg): STAR median %.2f  90%% %.2f  ->  refined median %.2f  90%% %.2f"
          % (np.median(e0), np.percentile(e0, 90), np.median(e1), np.percentile(e1, 90)))
    # a refinement can only fix poses up to one rotation of the whole average; remove it
    Gs = np.swapaxes(A_true[rows], -1, -2) @ A_fin
    U, _, Vt = np.linalg.svd(Gs.sum(axis=0))
    Gm = U @ Vt
    e1c = geo.rotation_angle_deg(A_true[rows] @ Gm, A_fin)
    print("global rotation of the refined average vs truth: %.2f deg; refined error after "
          "removing it: median %.2f  90%% %.2f" % (geo.rotation_angle_deg(np.eye(3), Gm),
                                                   np.median(e1c), np.percentile(e1c, 90)))
    print("shift error (voxel): STAR median %.2f -> refined median %.2f" % (np.median(d0), np.median(d1)))
    if args.pure_noise:
        print("pure-noise bias test: RMS of the 35 A average inside the mask, refined / start = %.2f"
              " (1.0 = no structure grown from noise)" % (lp_rms(avg1, sta.apix, 35, mask) /
                                                         lp_rms(avg0, sta.apix, 35, mask)))
    else:
        for p in sta2.particles:            # average at the true poses: the best possible
            p.A, p.s = A_true[p.row], pos[p.row] - p.centre
        avgT = sta2.average()
        mrcio.write_mrc(os.path.join(args.outdir, "average_true_poses.mrc"), avgT, sta.apix)
        for lo, hi in ((60, 200), (35, 60), (25, 35)):
            print("average vs truth, CC %d-%d A: STAR poses %.3f -> refined %.3f   (true poses %.3f)"
                  % (lo, hi, band_cc(avg0, truth, sta.apix, lo, hi, mask),
                     band_cc(avg1, truth, sta.apix, lo, hi, mask), band_cc(avgT, truth, sta.apix, lo, hi, mask)))
    if args.wedge_average and not args.pure_noise:
        t1 = time.time()
        avgW = sta.weighted_average()
        tw = time.time() - t1
        for lo, hi in ((60, 200), (35, 60), (25, 35)):
            print("refined average vs truth, CC %d-%d A: plain %.3f   missing-wedge weighted %.3f"
                  % (lo, hi, band_cc(avg1, truth, sta.apix, lo, hi, mask),
                     band_cc(avgW, truth, sta.apix, lo, hi, mask)))
        print("weighted average took %.1f s" % tw)
    print("TOTAL time (setup + start average + refinement + final average): %.1f s on %d threads"
          % (t_total, sta.threads))


if __name__ == "__main__":
    main()
