"""Small MRC reader/writer (modes 0, 1, 2, 6 and 12). Arrays are [z, y, x]."""

import numpy as np

_MODES = {0: np.int8, 1: np.int16, 2: np.float32, 6: np.uint16, 12: np.float16}


def read_mrc(path):
    """Return (array float32 [z, y, x], voxel size in Angstrom along x)."""
    with open(path, "rb") as f:
        hdr = f.read(1024)
        ints = np.frombuffer(hdr[:40], dtype="<i4")
        if not (0 < ints[0] < 1e6):          # big-endian file
            ints = np.frombuffer(hdr[:40], dtype=">i4")
            endian = ">"
        else:
            endian = "<"
        nx, ny, nz, mode = (int(v) for v in ints[:4])
        mx = int(np.frombuffer(hdr[28:32], dtype=endian + "i4")[0])
        xlen = float(np.frombuffer(hdr[40:44], dtype=endian + "f4")[0])
        next_ = int(np.frombuffer(hdr[92:96], dtype=endian + "i4")[0])
        if mode not in _MODES:
            raise ValueError("MRC mode %d is not supported" % mode)
        f.seek(1024 + next_)
        dt = np.dtype(_MODES[mode]).newbyteorder(endian)
        data = np.fromfile(f, dtype=dt, count=nx * ny * nz)
    apix = xlen / mx if mx > 0 and xlen > 0 else 1.0
    return data.reshape(nz, ny, nx).astype(np.float32), apix


def write_mrc(path, data, apix):
    data = np.ascontiguousarray(data, dtype=np.float32)
    nz, ny, nx = data.shape
    hdr = np.zeros(256, dtype="<i4")
    hdr[0:3] = (nx, ny, nz)
    hdr[3] = 2
    hdr[7:10] = (nx, ny, nz)
    f = hdr.view("<f4")
    f[10:13] = (nx * apix, ny * apix, nz * apix)
    f[13:16] = 90.0
    hdr[16:19] = (1, 2, 3)
    f[19], f[20], f[21] = float(data.min()), float(data.max()), float(data.mean())
    hdr[52] = int.from_bytes(b"MAP ", "little")
    hdr[53] = 0x00004444
    f[54] = float(data.std())
    with open(path, "wb") as fh:
        fh.write(hdr.tobytes())
        fh.write(data.tobytes())
