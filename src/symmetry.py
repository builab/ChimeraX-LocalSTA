"""Point-group and helical symmetry, in RELION's conventions.

Point groups are built from RELION's generators (symmetries.cpp): Cn about Z; Dn adds a
2-fold about X; T, O and I (= I2) and I1..I4 use RELION's axes. Helical symmetry: the
helix axis is Z, and a subunit at y is repeated at Rz(k * twist) y + k * rise * z
(positive twist with positive rise = right-handed), as in RELION."""

import re

import numpy as np

_GEN = {
    "T": [(3, (0, 0, 1)), (2, (0, 0.816496, 0.577350))],
    "O": [(3, (0.5773502, 0.5773502, 0.5773502)), (4, (0, 0, 1))],
    "I2": [(2, (0, 0, 1)), (5, (0.525731114, 0, 0.850650807)), (3, (0, 0.356822076, 0.934172364))],
    "I1": [(2, (1, 0, 0)), (5, (0.85065080702670, 0, -0.5257311142635)),
           (3, (0.9341723640, 0.3568220765, 0))],
    "I3": [(2, (-0.5257311143, 0, 0.8506508070)), (5, (0, 0, 1)),
           (3, (-0.4911234778630044, 0.3568220764705179, 0.7946544753759428))],
    "I4": [(2, (0.5257311143, 0, 0.8506508070)), (5, (0.8944271932547096, 0, 0.4472135909903704)),
           (3, (0.4911234778630044, 0.3568220764705179, 0.7946544753759428))],
}
_GEN["I"] = _GEN["I2"]


def axis_rotation(axis, deg):
    a = np.asarray(axis, float)
    a = a / np.linalg.norm(a)
    t = np.radians(deg)
    K = np.array([[0, -a[2], a[1]], [a[2], 0, -a[0]], [-a[1], a[0], 0]])
    return np.eye(3) + np.sin(t) * K + (1 - np.cos(t)) * (K @ K)


def _close(generators):
    """All products of the generators (the group they generate)."""
    ops = [np.eye(3)]
    keys = {tuple(np.round(np.eye(3), 4).ravel())}
    frontier = [np.eye(3)]
    while frontier:
        new = []
        for m in frontier:
            for g in generators:
                p = g @ m
                k = tuple(np.round(p, 4).ravel())
                if k not in keys:
                    keys.add(k)
                    ops.append(p)
                    new.append(p)
        frontier = new
        if len(ops) > 200:
            raise ValueError("symmetry group did not close")
    return np.array(ops)


def parse(text):
    """'C9', 'D2', 'T', 'O', 'I', 'I1'..'I4' -> (canonical name, rotations (n, 3, 3))."""
    t = (text or "C1").strip().upper()
    m = re.fullmatch(r"([CD])(\d+)", t)
    if m:
        n = int(m.group(2))
        if n < 1:
            raise ValueError("Symmetry order must be at least 1: %s" % text)
        gens = [axis_rotation((0, 0, 1), 360.0 / n)]
        if m.group(1) == "D":
            gens.append(axis_rotation((1, 0, 0), 180.0))
        return t, _close(gens)
    if t in _GEN:
        return t, _close([axis_rotation(ax, 360.0 / order) for order, ax in _GEN[t]])
    if re.fullmatch(r"(C[IS]|C\d+[VH]|S\d+|D\d+[VH]|T[HD]|OH|IH|I\d?[HN])", t):
        raise ValueError("Symmetry %s includes mirrors or inversion, which a protein cannot "
                         "have: use Cn, Dn, T, O or I." % text.strip())
    raise ValueError("Unknown symmetry %r: use Cn, Dn, T, O or I (I1-I4), as in RELION." % text)


def _sample(vol, coords):
    """Trilinear sampling of vol [z, y, x] at coords (..., 3) (x, y, z) in voxels; zero outside."""
    from .core import _interp_real
    return _interp_real(vol, coords)


def _grid(n):
    h = n // 2
    g = np.arange(n) - h
    Z, Y, X = np.meshgrid(g, g, g, indexing="ij")
    return np.stack([X.ravel(), Y.ravel(), Z.ravel()], axis=1).astype(np.float64), h


def point_symmetrize(vol, ops):
    """Average of the map over the group's rotations (about the box centre)."""
    if ops is None or len(ops) <= 1:
        return vol
    n = vol.shape[0]
    x, h = _grid(n)
    acc = np.zeros(len(x), np.float64)
    for R in ops:
        acc += _sample(vol, x @ R.T + h)
    return (acc / len(ops)).reshape(vol.shape).astype(np.float32)


def helical_symmetrize(vol, apix, rise, twist, central=0.5):
    """Impose helical symmetry about Z using only the central `central` fraction of the box
    along Z: each voxel is the average of the symmetry copies whose source lies in that
    central part."""
    n = vol.shape[0]
    rv = float(rise) / float(apix)
    if rv < 0.5:
        raise ValueError("The helical rise (%.3g A) must be at least half a voxel (%.3g A)."
                         % (rise, apix / 2.0))
    zc = max(float(central), 0.05) * n / 2.0
    x, h = _grid(n)
    acc = np.zeros(len(x), np.float64)
    cnt = np.zeros(len(x), np.float64)
    kmax = int(np.ceil(n / rv)) + 1
    for k in range(-kmax, kmax + 1):
        R = axis_rotation((0, 0, 1), -k * float(twist))
        y = (x - np.array([0.0, 0.0, k * rv])) @ R.T
        ok = np.abs(y[:, 2]) <= zc
        if not ok.any():
            continue
        v = _sample(vol, y[ok] + h)
        acc[ok] += v
        cnt[ok] += 1
    out = vol.ravel().astype(np.float64).copy()
    has = cnt > 0
    out[has] = acc[has] / cnt[has]
    return out.reshape(vol.shape).astype(np.float32)


class Symmetry:
    """What to impose on averages: point-group rotations, and optionally a helix."""

    def __init__(self, point="C1", helical=False, rise=None, twist=None, central=0.5):
        """point: RELION point group (C1, C4, D2, T, O, I, I1-I4...). helical: also impose a
        helix (axis Z); the point group is then the symmetry around the helix axis (Cn), as in
        RELION's helical refinement."""
        self.helical = bool(helical)
        self.point_name, self.ops = parse(point or "C1")
        if self.helical:
            if rise is None or twist is None:
                raise ValueError("Helical symmetry needs a rise and a twist.")
            self.rise, self.twist, self.central = float(rise), float(twist), float(central)
            if not re.fullmatch(r"C\d+", self.point_name):
                raise ValueError("With helical symmetry only Cn is allowed around the helix axis.")
        self.is_identity = not self.helical and len(self.ops) == 1

    @property
    def label(self):
        """Short text for names and the run record ('' for C1)."""
        if self.helical:
            s = "helical"
            if self.point_name != "C1":
                s += "_" + self.point_name
            return s
        return "" if self.is_identity else self.point_name

    def describe(self):
        if self.helical:
            return ("helical, rise %g A, twist %g deg, central Z %g%%%s"
                    % (self.rise, self.twist, 100 * self.central,
                       "" if self.point_name == "C1" else ", " + self.point_name))
        return self.point_name

    def apply(self, vol, apix):
        out = point_symmetrize(vol, self.ops)
        if self.helical:
            out = helical_symmetrize(out, apix, self.rise, self.twist, self.central)
        return out
