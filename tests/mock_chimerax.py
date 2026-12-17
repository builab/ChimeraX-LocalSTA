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
for n in ("OpenFileNameArg", "StringArg", "IntArg", "FloatArg", "BoolArg"):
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


class FakeVolume(Volume):
    def __init__(self, path, mid):
        self._m, a = mrcio.read_mrc(path)
        self.name = os.path.basename(path)
        self.id_string = str(mid)
        self.display = True
        self.data = types.SimpleNamespace(step=(a, a, a), path=path)

    def full_matrix(self):
        return self._m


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

    # 1. no reference, 2 iterations
    t.iterations.setValue(2)
    t._run()
    t0 = time.time()
    pump(t.job, app)
    print("run 1: %s (%.1f s)" % (t.status.text(), time.time() - t0))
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

    files = sorted(f for f in os.listdir(d) if "_ave" in f)
    print("files:", files)
    print("open models:", [(m.id_string, m.name, m.display) for m in session._models])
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
