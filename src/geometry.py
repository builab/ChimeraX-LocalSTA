"""Rotations, RELION Euler angles and the missing wedge.

Conventions (taken from RELION's tomography code, particle_set.cpp):
  * Euler angles (rot, tilt, psi) in degrees, ZYZ, RELION's Euler_angles2matrix.
  * A particle's full orientation is A = A_subtomogram @ A_particle.
  * A maps reference coordinates to tomogram coordinates:
        x_tomogram = position + A @ (x_reference - box_centre)
    so the particle seen in the tomogram is  p(x) = r(A.T @ (x - position)).
Vectors are (x, y, z); volumes are numpy arrays indexed [z, y, x].
"""

import numpy as np


def euler_to_matrix(rot, tilt, psi):
    """RELION Euler angles (degrees) -> 3x3 rotation matrix (arrays allowed)."""
    a, b, g = (np.radians(np.asarray(v, dtype=np.float64)) for v in (rot, tilt, psi))
    ca, sa, cb, sb, cg, sg = np.cos(a), np.sin(a), np.cos(b), np.sin(b), np.cos(g), np.sin(g)
    cc, cs, sc, ss = cb * ca, cb * sa, sb * ca, sb * sa
    m = np.empty(np.shape(a) + (3, 3))
    m[..., 0, 0] = cg * cc - sg * sa
    m[..., 0, 1] = cg * cs + sg * ca
    m[..., 0, 2] = -cg * sb
    m[..., 1, 0] = -sg * cc - cg * sa
    m[..., 1, 1] = -sg * cs + cg * ca
    m[..., 1, 2] = sg * sb
    m[..., 2, 0] = sc
    m[..., 2, 1] = ss
    m[..., 2, 2] = cb
    return m


def matrix_to_euler(m):
    """3x3 rotation matrix -> RELION Euler angles (rot, tilt, psi) in degrees."""
    m = np.asarray(m, dtype=np.float64)
    eps = 1e-12
    abs_sb = np.sqrt(m[0, 2] ** 2 + m[1, 2] ** 2)
    if abs_sb > 16 * eps:
        gamma = np.arctan2(m[1, 2], -m[0, 2])
        alpha = np.arctan2(m[2, 1], m[2, 0])
        if abs(np.sin(gamma)) < eps:
            sign_sb = np.sign(-m[0, 2] / np.cos(gamma))
        else:
            sign_sb = np.sign(m[1, 2]) if np.sin(gamma) > 0 else -np.sign(m[1, 2])
        beta = np.arctan2(sign_sb * abs_sb, m[2, 2])
    else:
        if m[2, 2] > 0:
            alpha, beta, gamma = 0.0, 0.0, np.arctan2(-m[1, 0], m[0, 0])
        else:
            alpha, beta, gamma = 0.0, np.pi, np.arctan2(m[1, 0], -m[0, 0])
    return np.degrees(alpha), np.degrees(beta), np.degrees(gamma)


def axis_angle_matrices(rotvecs_deg):
    """Rotation vectors (n, 3), length = angle in degrees -> (n, 3, 3) matrices."""
    v = np.radians(np.asarray(rotvecs_deg, dtype=np.float64)).reshape(-1, 3)
    theta = np.linalg.norm(v, axis=1)
    out = np.tile(np.eye(3), (len(v), 1, 1))
    nz = theta > 1e-15
    k = np.zeros_like(v)
    k[nz] = v[nz] / theta[nz, None]
    kx, ky, kz = k[:, 0], k[:, 1], k[:, 2]
    K = np.zeros((len(v), 3, 3))
    K[:, 0, 1], K[:, 0, 2] = -kz, ky
    K[:, 1, 0], K[:, 1, 2] = kz, -kx
    K[:, 2, 0], K[:, 2, 1] = -ky, kx
    s, c = np.sin(theta)[:, None, None], np.cos(theta)[:, None, None]
    out = out + s * K + (1 - c) * (K @ K)
    return out


def local_rotation_grid(step_deg, radius_steps):
    """Small rotations on a cubic grid of rotation vectors within a sphere.

    radius_steps = 2 gives 33 rotations, the identity included."""
    r = int(radius_steps)
    g = np.arange(-r, r + 1)
    vx, vy, vz = np.meshgrid(g, g, g, indexing="ij")
    v = np.stack([vx.ravel(), vy.ravel(), vz.ravel()], axis=1)
    v = v[np.sum(v * v, axis=1) <= r * r + 1e-9]
    return axis_angle_matrices(v * float(step_deg))


def rotation_angle_deg(a, b):
    """Angle (degrees) of the rotation taking matrix a to matrix b."""
    r = np.asarray(b) @ np.swapaxes(np.asarray(a), -1, -2)
    c = (np.trace(r, axis1=-2, axis2=-1) - 1.0) / 2.0
    return np.degrees(np.arccos(np.clip(c, -1.0, 1.0)))


def wedge_mask(kx, ky, kz, min_tilt, max_tilt):
    """Missing-wedge indicator (1 = measured) for a single tilt axis along y.

    The tomogram's beam is along z. A frequency is measured when the direction of
    its (kx, kz) part lies within the tilt range. Frequencies on the ky axis and
    the origin are always measured."""
    kx = np.asarray(kx, dtype=np.float64)
    kz = np.asarray(kz, dtype=np.float64)
    phi = np.degrees(np.arctan2(kz, kx))           # (-180, 180]
    phi = np.where(phi > 90.0, phi - 180.0, phi)   # fold k and -k together
    phi = np.where(phi <= -90.0, phi + 180.0, phi)
    # the measured plane at tilt alpha holds directions at -alpha in (kx, kz)
    meas = (-phi >= min_tilt - 1e-9) & (-phi <= max_tilt + 1e-9)
    on_axis = (np.abs(kx) < 1e-9) & (np.abs(kz) < 1e-9)
    return (meas | on_axis).astype(np.float32)
