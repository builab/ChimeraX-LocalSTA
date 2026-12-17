"""Particles from ArtiaX particle lists already open in ChimeraX.

ArtiaX stores each particle's pose as a transform (origin * translation * rotation) that
maps the reference, centred at 0, into the particle list's coordinates (Angstrom); that is
how it places the particle display. Combined with the models' scene positions and the
tomogram's grid, this gives each particle's position in tomogram voxels and its rotation
in exactly the convention LocalSTA uses (for RELION lists the rotation is the same matrix
as RELION's). The poses are turned into a one-block STAR table, so the rest of LocalSTA
works unchanged and the refined poses are written as a STAR file."""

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


def blocks_from_particle_list(pl, tomogram, tomo_name, displayed_only=True):
    """A one-block STAR table (rlnCoordinateX/Y/Z in tomogram voxels, rlnAngleRot/Tilt/Psi,
    rlnTomoName, rlnImagePixelSize) for the particles of ArtiaX list `pl` in `tomogram`."""
    step = tuple(float(s) for s in tomogram.data.step)
    to_tomo = tomogram.scene_position.inverse() * pl.scene_position
    mask = pl.displayed_particles if displayed_only else None
    b = StarBlock("")
    b.is_loop = True
    b.labels = ["rlnCoordinateX", "rlnCoordinateY", "rlnCoordinateZ", "rlnAngleRot", "rlnAngleTilt",
                "rlnAnglePsi", "rlnTomoName", "rlnImagePixelSize"]
    for k, (pid, part) in enumerate(pl.data):
        if mask is not None and k < len(mask) and not mask[k]:
            continue
        T = to_tomo * part.full_transform()
        m = np.asarray(T.matrix, dtype=np.float64)
        ijk = tomogram.data.xyz_to_ijk(m[:, 3])
        rot, tilt, psi = geo.matrix_to_euler(m[:, :3])
        b.rows.append(["%.6f" % v for v in ijk] + ["%.6f" % v for v in (rot, tilt, psi)] +
                      [tomo_name, "%.6f" % step[0]])
    if not b.rows:
        raise ValueError("The particle list %s has no %sparticles."
                         % (pl.name, "displayed " if displayed_only else ""))
    return [b]
