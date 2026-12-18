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
import PyQt6.QtCore  # noqa: E402
import PyQt6.QtGui  # noqa: E402
sys.modules["Qt.QtCore"] = PyQt6.QtCore
sys.modules["Qt.QtGui"] = PyQt6.QtGui

# --- stand-ins for ChimeraX -----------------------------------------------------
mods = {n: types.ModuleType(n) for n in (
    "chimerax", "chimerax.core", "chimerax.core.commands", "chimerax.core.errors",
    "chimerax.core.tools", "chimerax.core.models", "chimerax.core.selection", "chimerax.ui",
    "chimerax.map")}
mods["chimerax.core.selection"].SELECTION_CHANGED = "selection changed"
sys.modules.update(mods)
mods["chimerax.core"].models = mods["chimerax.core.models"]
for n in ("ADD_MODELS", "REMOVE_MODELS", "MODEL_NAME_CHANGED"):
    setattr(mods["chimerax.core.models"], n, n)


class CmdDesc:
    def __init__(self, required=(), keyword=(), required_arguments=(), synopsis=None, url=None):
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

    def __init__(self, pos_px, rot, tube):
        self.v = {"pos_x": pos_px[0], "pos_y": pos_px[1], "pos_z": pos_px[2],
                  "shift_x": 0.0, "shift_y": 0.0, "shift_z": 0.0, "rlnHelicalTubeID": tube}
        self.rotation = Place(np.hstack([rot, np.zeros((3, 1))]))

    def __getitem__(self, k):
        return self.v[k]

    def attributes(self):
        return list(self.v)


class FakeParticleList:
    """Stand-in for an ArtiaX ParticleList (pixel size left at ArtiaX's default of 1)."""

    def __init__(self, pos_px, rots, mid, tubes, pixelsize=1.0):
        self.name, self.id_string, self.deleted = "particles.star", str(mid), False
        parts = [("id%d" % i, FakeParticle(p, r, t))
                 for i, (p, r, t) in enumerate(zip(pos_px, rots, tubes))]
        self.data = FakeData(parts)
        self.particle_ids = [p[0] for p in parts]
        self.size = len(parts)
        self.displayed_particles = None
        self.selected_particles = None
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
opened = []
c.run = lambda s, text, log=True: opened.append(text)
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
    work = os.path.join(d, "work")                 # ChimeraX's current directory
    os.makedirs(work)
    os.chdir(work)
    tomo = session.add(os.path.join(d, "tomo1.mrc"))
    ref = session.add(os.path.join(src, "truth.mrc"))

    # an ArtiaX list holding the STAR particles, 10 per tube, pixel size left at 1 A
    from localsta import core, star as starmod
    blocks = starmod.read_star(os.path.join(d, "particles.star"))
    pb, rows, A, A_sub, cc, pos_c, *_ = core._particle_geometry(
        blocks, tomo.full_matrix().shape, tomo.data.step[0], core.Options(), lambda m: None)
    a = tomo.data.step[0]
    dims = np.array(tomo.full_matrix().shape[::-1], float)
    vox = pos_c / a + dims / 2.0
    tubes = [i // 10 + 1 for i in range(len(vox))]
    pl = FakeParticleList(vox, A, 3, tubes)
    session._models.append(pl)
    session.triggers.fire("ADD_MODELS")

    from localsta import tool, cmd
    t = tool.LocalSTATool(session, "LocalSTA")
    t.tool_window.ui_area.resize(t.tool_window.ui_area.sizeHint())
    app.processEvents()
    print("particles menu:", [t.particles_menu.itemText(i) for i in range(t.particles_menu.count())])
    print("tomogram menu:", [t.tomo_menu.itemText(i) for i in range(t.tomo_menu.count())])
    print("detected: voxel %.4g A; particle pixel %.4g A (%s)" % (
        t.voxel_spin.value(), t.pixel_spin.value(), t.pixel_spin.toolTip()))
    print("status hint:", t.status.text())
    t.pixel_spin.setValue(t.voxel_spin.value())
    print("name (all):", t.name_edit.text())

    def select(mask):
        pl.selected_particles = np.array(mask)
        session.triggers.fire("selection changed")
        t0 = time.time()
        while time.time() - t0 < 0.3:
            app.processEvents()
            time.sleep(0.02)

    def run():
        t._run()
        pump(t.job, app)
        return t.status.text()

    t.selected_only.setChecked(True)
    t.iterations.setValue(2)
    select([tb in (1, 2, 3) for tb in tubes])
    print("name after selecting tubes 1-3:", t.name_edit.text(), "->", run())
    select([tb in (4, 5, 6) for tb in tubes])
    print("name after selecting tubes 4-6:", t.name_edit.text(), "->", run())
    print("same selection again ->", run())
    t.keep_iterations.setChecked(True)
    select([tb in (2, 7) for tb in tubes])
    print("tubes 2 and 7, keeping iterations:", t.name_edit.text(), "->", run())
    t.keep_iterations.setChecked(False)
    t.name_edit.setText("my_outer_A")
    select([tb in (8,) for tb in tubes])
    print("typed name kept after a new selection:", t.name_edit.text(), "->", run())
    t.name_edit.setText("")
    t.selected_only.setChecked(False)
    print("all particles:", t.name_edit.text(), "->", run())
    t.ref_menu.setCurrentIndex(t.ref_menu.findData(ref))
    print("with a reference ->", run())
    t.ref_menu.setCurrentIndex(0)
    t._run()
    t._stop()
    pump(t.job, app)
    print("stopped ->", t.status.text())

    # average only: no alignment, adds _noalign
    t._run(average_only=True)
    pump(t.job, app)
    print("average only ->", t.status.text(), "| buttons enabled again:",
          t.run_button.isEnabled() and t.avg_button.isEnabled())

    # symmetry: typed as in RELION, plus a Helical checkbox
    t.sym.setText("c5")
    t._check_symmetry()
    print("typed c5: box %s; name %s; helical fields shown %s" % (
        t.sym.text(), t.name_edit.text(), t.rise.isVisible()))
    t.sym.setText("C3")
    t._check_symmetry()
    t.wedge_average.setChecked(True)
    print("C3 + missing wedge compensation: name %s ->" % t.name_edit.text(), run())
    t.wedge_average.setChecked(False)
    t.sym.setText("C2")
    t._check_symmetry()
    t.helical.setChecked(True)
    t.rise.setValue(40.0)
    t.twist.setValue(-22.5)
    print("helical: name %s; helical fields shown %s; central Z %g%%" % (
        t.name_edit.text(), t.rise.isVisible(), t.central.value()))
    print("helical ->", run())
    w = t.tool_window.ui_area
    w.resize(w.sizeHint())
    app.processEvents()
    w.grab().save(os.path.join(os.path.dirname(os.path.abspath(__file__)), "panel_helical.png"))
    print("helical panel %d x %d px" % (w.width(), w.height()))
    t.sym.setText("D2")
    t._run()
    print("helical with D2 ->", t.status.text())
    t.helical.setChecked(False)
    t.sym.setText("D2h")
    t._check_symmetry()
    print("typed D2h ->", t.status.text())
    t.sym.setText("C1")
    t._check_symmetry()
    print("back to C1: name", t.name_edit.text())

    # STAR file input
    t.particles_menu.setCurrentIndex(t.particles_menu.findData(t._STAR))
    t.star_edit.setText(os.path.join(d, "particles.star"))
    t._inputs_changed()
    print("STAR: selected-only enabled %s; pixel field enabled %s (%s); name %s -> %s" % (
        t.selected_only.isEnabled(), t.pixel_spin.isEnabled(), t.pixel_spin.toolTip(),
        t.name_edit.text(), run()))

    # the command
    job = cmd.localsta(session, tomo, particles=pl, selected_only=True, iterations=1,
                       coord_pixel_size=a)
    pump(job, app)
    print("command ->", os.path.basename(job.output))

    # same particles from ArtiaX (selection) and from a STAR subset give the same average
    from localsta import mrcio
    sel = np.array([tb in (1, 2, 3) for tb in tubes])
    pb.rows = [r for k, r in enumerate(pb.rows) if sel[k]]
    sub = os.path.join(d, "sub.star")
    starmod.write_star(sub, blocks)
    eng = core.LocalSTA(tomo.full_matrix(), a, starmod.read_star(sub), core.Options(iterations=2),
                        log=lambda m: None)
    eng.run()
    star_avg = core.lowpass_map(eng.weighted_average(), a, 30.0)    # compensation is the default
    art_avg = mrcio.read_mrc(os.path.join(work, "tomo1_tubes1-3_n30_mw.mrc"))[0]
    print("ArtiaX selection vs STAR subset: max |difference| = %.2e (map RMS %.2e)"
          % (np.abs(art_avg - star_avg).max(), star_avg.std()))

    print("files in the current directory:", sorted(os.listdir(work)))
    with open(os.path.join(work, "tomo1_localsta_runs.tsv")) as f:
        lines = f.read().splitlines()
    print("run record: %d runs; columns: %s" % (len(lines) - 1, lines[0].replace("\t", ", ")))
    print("  first run:", lines[1].replace("\t", " | "))
    print("loaded into ChimeraX:", opened or "nothing")
    for l in session.log:
        if "inside the tomogram" in l:
            print("log placement line:", l)
            break
    errs = [l for l in session.log if l.startswith("ERROR")]
    print("errors in log:", errs or "none")
    print("main thread: longest gap between event-loop passes %.2f s" % max(gaps))
    t.particles_menu.setCurrentIndex(t.particles_menu.findData(pl))
    t.selected_only.setChecked(True)
    w = t.tool_window.ui_area
    w.resize(w.sizeHint())
    app.processEvents()
    w.grab().save(os.path.join(os.path.dirname(os.path.abspath(__file__)), "panel.png"))
    print("panel size %d x %d px, saved panel.png; minimum %d x %d" % (
        w.width(), w.height(), w.minimumSizeHint().width(), w.minimumSizeHint().height()))
    t.delete()


if __name__ == "__main__":
    main()
