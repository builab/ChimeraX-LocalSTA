"""Particles from ArtiaX particle lists already open in ChimeraX.

ArtiaX keeps each particle's position in pixels (pos_x/y/z), a shift after rotation
(shift_x/y/z) and a rotation, plus the list's pixel sizes for positions and shifts. ArtiaX
defaults those pixel sizes to 1 unless they are set when the list is opened, so LocalSTA
lets the user give the particle pixel size; the tomogram's voxel size can be overridden too.

Position in the list's frame (Angstrom) = pos * P + shift * P_shift, where P is the
particle pixel size and P_shift = P if ArtiaX's shift pixel size equals its position pixel
size (shifts in pixels), else ArtiaX's shift pixel size (e.g. shifts already in Angstrom).
This is carried into the tomogram's frame through the models' scene positions and turned
into voxel indices with the tomogram's grid origin and voxel size V. For RELION lists,
ArtiaX's rotation is the same matrix LocalSTA uses."""

import numpy as np

from . import geometry as geo
from .star import StarBlock


def is_particle_list(m):
    d = getattr(m, "data", None)
    return (hasattr(d, "get_all_transforms") and hasattr(m, "particle_ids")
            and hasattr(m, "displayed_particles") and not getattr(m, "deleted", False))


def particle_lists(session):
    return [m for m in session.models.list() if is_particle_list(m)]


def list_size(pl):
    try:
        return int(pl.size)
    except Exception:
        return 0


# Pixel size used when a size is unset: ArtiaX lists default to 1 Å, and so do maps whose
# header has no voxel size.
DEFAULT_PIXEL = 14.0


def is_unset(size):
    return size is None or abs(float(size) - 1.0) < 1e-9


def list_pixel_size(pl):
    """ArtiaX's position pixel size for this list (Angstrom), or None."""
    for attr in ("origin_pixelsize",):
        try:
            return float(getattr(pl, attr))
        except Exception:
            pass
    return None


def _mask(pl, selected_only):
    """Boolean mask of the particles to use, or None for all."""
    if not selected_only:
        return None
    m = pl.selected_particles
    if m is None:
        return np.zeros(list_size(pl), bool)
    return np.asarray(m, bool)


def particle_poses(pl, tomogram, pixel_size=None, voxel_size=None, selected_only=False):
    """Voxel positions (n, 3) in `tomogram` and rotations (n, 3, 3) of the list's particles."""
    po = list_pixel_size(pl) or 1.0
    try:
        pt = float(pl.translation_pixelsize)
    except Exception:
        pt = po
    P = float(pixel_size) if pixel_size else (DEFAULT_PIXEL if is_unset(list_pixel_size(pl)) else po)
    Pt = P if abs(pt - po) < 1e-6 * max(po, 1.0) else pt
    first = next(iter(pl.data), None)
    try:
        if first is not None and "rlnOriginXAngst" in first[1].attributes():
            Pt = 1.0                          # ArtiaX keeps RELION's Angstrom shifts as is
    except Exception:
        pass
    V = float(voxel_size) if voxel_size else float(tomogram.data.step[0])
    to_tomo = np.asarray((tomogram.scene_position.inverse() * pl.scene_position).matrix, float)
    origin = np.asarray(getattr(tomogram.data, "origin", (0.0, 0.0, 0.0)), float)
    mask = _mask(pl, selected_only)
    ijk, rots = [], []
    for k, (pid, part) in enumerate(pl.data):
        if mask is not None and k < len(mask) and not mask[k]:
            continue
        pos = np.array([part["pos_x"], part["pos_y"], part["pos_z"]], float)
        sh = np.array([part["shift_x"], part["shift_y"], part["shift_z"]], float)
        x = pos * P + sh * Pt
        R = np.asarray(part.rotation.matrix, float)[:, :3]
        xyz = to_tomo[:, :3] @ x + to_tomo[:, 3]
        ijk.append((xyz - origin) / V)
        rots.append(to_tomo[:, :3] @ R)
    return np.array(ijk).reshape(-1, 3), np.array(rots).reshape(-1, 3, 3)


def blocks_from_particle_list(pl, tomogram, tomo_name, selected_only=False, pixel_size=None,
                              voxel_size=None):
    """A one-block STAR table (rlnCoordinateX/Y/Z in tomogram voxels, rlnAngleRot/Tilt/Psi,
    rlnTomoName, rlnImagePixelSize = voxel size) for the particles of ArtiaX list `pl`."""
    ijk, rots = particle_poses(pl, tomogram, pixel_size, voxel_size, selected_only)
    if not len(ijk):
        raise ValueError("No particles %sin the ArtiaX list %s."
                         % ("selected " if selected_only else "", pl.name))
    V = float(voxel_size) if voxel_size else float(tomogram.data.step[0])
    b = StarBlock("")
    b.is_loop = True
    b.labels = ["rlnCoordinateX", "rlnCoordinateY", "rlnCoordinateZ", "rlnAngleRot", "rlnAngleTilt",
                "rlnAnglePsi", "rlnTomoName", "rlnImagePixelSize"]
    for p, R in zip(ijk, rots):
        b.rows.append(["%.6f" % v for v in p] + ["%.6f" % v for v in geo.matrix_to_euler(R)] +
                      [tomo_name, "%.6f" % V])
    return [b]


def chosen_count(pl, selected_only):
    m = _mask(pl, selected_only)
    return list_size(pl) if m is None else int(m.sum())


def tube_ids(pl, selected_only):
    """rlnHelicalTubeID of the chosen particles, or None if the list has no such column."""
    m = _mask(pl, selected_only)
    ids = []
    for k, (pid, part) in enumerate(pl.data):
        if m is not None and (k >= len(m) or not m[k]):
            continue
        try:
            ids.append(int(round(float(part["rlnHelicalTubeID"]))))
        except Exception:
            return None
    return ids
