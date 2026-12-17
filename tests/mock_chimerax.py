"""Exercise the LocalSTA panel and command outside ChimeraX: real Qt (offscreen) and
small stand-ins for the ChimeraX objects they use. Checks the panel builds, runs in the
background, writes numbered averages, opens them, stops on request, and that the command
works.

usage: python mock_chimerax.py <dir from synthetic.py with tomogram.mrc, particles.star, truth.mrc>
"""

import os
import queue
import shutil
import sys
import tempfile
import threading
import time
import types

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "_pkg"))

import PyQt6                                    # noqa: E402
import PyQt6.QtWidgets                          # noqa: E402
from PyQt6.QtWidgets import QApplication, QWidget  # noqa: E402

sys.modules["Qt"] = PyQt6
sys.modules["Qt.QtWidgets"] = PyQt6.QtWidgets

# --- stand-ins for ChimeraX -----------------------------------------------------
mods = {n: types.ModuleType(n) for n in (
    "chimerax", "chimerax.core", "chimerax.core.commands", "chimerax.core.errors",
    "chimerax.core.tools", "chimerax.core.models", "chimerax.ui", "chimerax.map")}
sys.modules.update(mods)
mods["chimerax.core"].models = mods["chimerax.core.models"]
for n in ("ADD_MODELS", "REMOVE_MODELS", "MODEL_NAME_CHANGED"):
    setattr(mods["chimerax.core.models"], n, n)


class CmdDesc:
    def __init__(self, required=(), keyword=(), required_arguments=(), synopsis=None):
        self.required, self.keyword, self.synopsis = required, keyword, synopsis


c = mods["chimerax.core.commands"]
c.CmdDesc = CmdDesc
for n in ("OpenFileNameArg", "StringArg", "IntArg", "FloatArg", "BoolArg", "ModelArg"):
    setattr(c, n, object())
mods["chimerax.core.errors"].UserError = type("UserError", (Exception,), {})
mods["chimerax.map"].MapArg = object()


class ToolInstance:
    def __init__(self, session, tool_name):
        self.session, self.tool_name = session, tool_name

    def delete(self):
        pass


class MainToolWindow:
    def __init__(self, tool):
        self.ui_area = QWidget()

    def manage(self, placement=None):
        self.ui_area.show()


mods["chimerax.core.tools"].ToolInstance = ToolInstance
mods["chimerax.ui"].MainToolWindow = MainToolWindow


class Volume:
    pass


mods["chimerax.map"].Volume = Volume

from localsta import mrcio  # noqa: E402
import numpy as np  # noqa: E402


class Place:
    """Just enough of chimerax.geometry.Place."""

    def __init__(self, matrix=None):
        self.matrix = np.array(matrix if matrix is not None else np.eye(3, 4), dtype=float)

    def __mul__(self, o):
        m = np.eye(4)
        m[:3] = self.matrix
        n = np.eye(4)
        n[:3] = o.matrix
        return Place((m @ n)[:3])

    def inverse(self):
        m = np.eye(4)
        m[:3] = self.matrix
        return Place(np.linalg.inv(m)[:3])

    def origin(self):
        return self.matrix[:, 3].copy()


class FakeVolume(Volume):
    def __init__(self, path, mid):
        self._m, a = mrcio.read_mrc(path)
        self.name = os.path.basename(path)
        self.id_string = str(mid)
        self.display = True
        self.data = types.SimpleNamespace(step=(a, a, a), path=path, origin=(0.0, 0.0, 0.0),
                                          size=self._m.shape[::-1],
                                          xyz_to_ijk=lambda xyz, a=a: np.asarray(xyz) / a)
        self.scene_position = Place()

    def full_matrix(self):
        return self._m


class FakeParticle:
    """Stand-in for an ArtiaX Particle: raw pixel positions and shifts, and a rotation."""

    def __init__(self, pos_px, rot):
        self.v = {"pos_x": pos_px[0], "pos_y": pos_px[1], "pos_z": pos_px[2],
                  "shift_x": 0.0, "shift_y": 0.0, "shift_z": 0.0}
        self.rotation = Place(np.hstack([rot, np.zeros((3, 1))]))

    def __getitem__(self, k):
        return self.v[k]

    def attributes(self):
        return list(self.v)


class FakeParticleList:
    """Stand-in for an ArtiaX ParticleList (pixel size left at ArtiaX's default of 1)."""

    def __init__(self, pos_px, rots, mid, displayed=None, pixelsize=1.0):
        self.name, self.id_string, self.deleted = "particles.star", str(mid), False
        parts = [("id%d" % i, FakeParticle(p, r)) for i, (p, r) in enumerate(zip(pos_px, rots))]
        self.data = FakeData(parts)
        self.particle_ids = [p[0] for p in parts]
        self.size = len(parts)
        self.displayed_particles = displayed
        self.origin_pixelsize = self.translation_pixelsize = pixelsize
        self.scene_position = Place()


class FakeData:
    def __init__(self, parts):
        self.parts = parts

    def __iter__(self):
        return iter(self.parts)

    def get_all_transforms(self):
        return None


class Triggers:
    def __init__(self):
        self.h = {}

    def add_handler(self, name, cb):
        self.h.setdefault(name, []).append(cb)
        return (name, cb)

    def remove_handler(self, hd):
        self.h[hd[0]].remove(hd[1])

    def fire(self, name):
        for cb in list(self.h.get(name, [])):
            cb(name, None)


calls = queue.Queue()


class Session:
    def __init__(self):
        self.triggers = Triggers()
        self._models = []
        self.models = types.SimpleNamespace(
            list=lambda type=None: [m for m in self._models if type is None or isinstance(m, type)])
        self.ui = types.SimpleNamespace(is_gui=True, thread_safe=lambda f, *a: calls.put((f, a)))
        self.log = []
        self.logger = types.SimpleNamespace(
            info=lambda m: self.log.append(m), warning=lambda m: self.log.append("WARN " + m),
            error=lambda m: self.log.append("ERROR " + m), status=lambda m: None)

    def add(self, path):
        assert threading.current_thread() is threading.main_thread(), "model opened off the main thread"
        m = FakeVolume(path, len(self._models) + 1)
        self._models.append(m)
        self.triggers.fire("ADD_MODELS")
        return m


session = Session()
c.run = lambda s, text, log=True: [session.add(text.split('"')[1])]
c.register = lambda *a: None


gaps = []


def pump(job, app, timeout=600):
    t0 = time.time()
    last = time.time()
    while (job.thread and job.thread.is_alive()) or not calls.empty():
        try:
            f, a = calls.get(timeout=0.05)
            f(*a)
        except queue.Empty:
            pass
        app.processEvents()
        now = time.time()
        gaps.append(now - last)
        last = now
        assert time.time() - t0 < timeout


def main():
    src = sys.argv[1] if len(sys.argv) > 1 else "/tmp/q1"
    app = QApplication.instance() or QApplication([])
    d = tempfile.mkdtemp(prefix="localsta_mock_")
    shutil.copy(os.path.join(src, "tomogram.mrc"), os.path.join(d, "tomo1.mrc"))
    shutil.copy(os.path.join(src, "particles.star"), os.path.join(d, "particles.star"))
    tomo = session.add(os.path.join(d, "tomo1.mrc"))
    ref = session.add(os.path.join(src, "truth.mrc"))

    from localsta import tool, cmd
    t = tool.LocalSTATool(session, "LocalSTA")
    print("tomogram menu:", [t.tomo_menu.itemText(i) for i in range(t.tomo_menu.count())])
    print("reference menu:", [t.ref_menu.itemText(i) for i in range(t.ref_menu.count())])
    t.star_edit.setText(os.path.join(d, "particles.star"))
    t.tomo_menu.setCurrentIndex(t.tomo_menu.findData(tomo))
    print(t.out_label.text())
    t.particles_menu.setCurrentIndex(t.particles_menu.findData(t._STAR))
    t._detect_sizes()
    print("STAR detection: voxel %.4g A, pixel field enabled %s (%s); %s"
          % (t.voxel_spin.value(), t.pixel_spin.isEnabled(), t.pixel_src.text(), t.check_label.text()))

    # 1. no reference, 2 iterations
    t.iterations.setValue(2)
    t._run()
    t0 = time.time()
    pump(t.job, app)
    print("run 1: %s (%.1f s)" % (t.status.text(), time.time() - t0))
    v = mrcio.read_mrc(t.job.written[-2])[0]          # last average of run 1
    n, ap = v.shape[0], mrcio.read_mrc(t.job.written[-2])[1]
    k = np.fft.fftfreq(n) * n
    kn = np.sqrt(k[:, None, None] ** 2 + k[None, :, None] ** 2 + k[None, None, :] ** 2)
    P = np.abs(np.fft.fftn(v)) ** 2
    print("average filter %s A: power beyond %.0f A = %.1e of total"
          % (t.avg_filter.currentText(), n * ap / (n * ap / 30 + 2), P[kn > n * ap / 30 + 2].sum() / P.sum()))
    # 2. with a reference, 2 iterations
    t.ref_menu.setCurrentIndex(t.ref_menu.findData(ref))
    t._run()
    pump(t.job, app)
    print("run 2: %s" % t.status.text())
    # 3. stop right away
    t._run()
    t._stop()
    pump(t.job, app)
    print("run 3 (stopped): %s" % t.status.text())
    # 4. the command
    job = cmd.localsta(session, tomo, star=os.path.join(d, "particles.star"), iterations=1)
    pump(job, app)
    print("command run: wrote", [os.path.basename(p) for p in job.written])

    # 5. particles from an ArtiaX list, with the list and tomogram moved together in the scene
    #    and 10 particles hidden; compare with the same particles from a STAR file
    from localsta import core, star as starmod, geometry as geo
    blocks = starmod.read_star(os.path.join(d, "particles.star"))
    pb, rows, A, A_sub, c, pos_c, *_ = core._particle_geometry(
        blocks, tomo.full_matrix().shape, tomo.data.step[0], core.Options(), lambda m: None)
    a = tomo.data.step[0]
    dims = np.array(tomo.full_matrix().shape[::-1], float)
    vox = pos_c / a + dims / 2.0
    shown = np.ones(len(vox), bool)
    shown[:10] = False
    pl = FakeParticleList(vox, A, len(session._models) + 1, displayed=shown)
    move = Place(np.hstack([geo.axis_angle_matrices([[10, -20, 30]])[0], [[50.0], [-30.0], [12.0]]]))
    pl.scene_position = move
    tomo.scene_position = move
    session._models.append(pl)
    session.triggers.fire("ADD_MODELS")
    print("particles menu:", [t.particles_menu.itemText(i) for i in range(t.particles_menu.count())])
    t.particles_menu.setCurrentIndex(t.particles_menu.findData(pl))
    t.ref_menu.setCurrentIndex(0)
    t.iterations.setValue(2)
    print("STAR row visible:", t.star_row.isVisibleTo(t.tool_window.ui_area),
          "| displayed-only visible:", t.displayed_only.isVisibleTo(t.tool_window.ui_area))
    print("detected: voxel %.4g A (%s), particle pixel %.4g A (%s)"
          % (t.voxel_spin.value(), t.voxel_src.text(), t.pixel_spin.value(), t.pixel_src.text()))
    print("check before fix:", t.check_label.text())
    t.use_voxel.click()
    print("check after '= voxel size':", t.check_label.text(), "| pixel %.4g A" % t.pixel_spin.value())
    session.add(os.path.join(src, "truth.mrc"))        # a new model must not reset the edit
    print("pixel size after another model opened: %.4g A" % t.pixel_spin.value())
    t._run()
    pump(t.job, app)
    print("run 5 (ArtiaX list): %s" % t.status.text())
    art_avg = mrcio.read_mrc(t.job.written[-2] if t.job.written[-1].endswith(".star")
                             else t.job.written[-1])[0]
    # the same 90 particles from the STAR file
    pb.rows = [r for k, r in enumerate(pb.rows) if shown[k]]
    sub = os.path.join(d, "sub.star")
    starmod.write_star(sub, blocks)
    eng = core.LocalSTA(tomo.full_matrix(), a, starmod.read_star(sub),
                        core.Options(iterations=2), log=lambda m: None)
    star_avg = core.lowpass_map(eng.run(), a, t._avg_filter_value())   # same filter as the panel
    print("ArtiaX list vs STAR file, final averages: max |difference| = %.2e (map RMS %.2e)"
          % (np.abs(art_avg - star_avg).max(), star_avg.std()))

    files = sorted(f for f in os.listdir(d) if "_ave" in f)
    print("files:", files)
    print("open models:", [(m.id_string, m.name, getattr(m, "display", None)) for m in session._models])
    errs = [l for l in session.log if l.startswith("ERROR")]
    print("errors in log:", errs or "none")
    for l in session.log:
        if l.startswith("Iteration") or l.startswith("LocalSTA:"):
            print("  log:", l[:150])
    print("main thread responsiveness: longest gap between event-loop passes %.2f s, "
          "95th percentile %.3f s" % (max(gaps), sorted(gaps)[int(0.95 * len(gaps))]))
    t.delete()


if __name__ == "__main__":
    main()
