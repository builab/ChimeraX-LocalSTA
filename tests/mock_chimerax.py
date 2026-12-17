"""Run the `localsta` command function outside ChimeraX, with stand-ins for the few
ChimeraX objects it uses. Checks the command's own code path end to end.

usage: python mock_chimerax.py <dir with tomogram.mrc and particles.star from synthetic.py>
"""

import os
import sys
import types

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "_pkg"))

# --- stand-ins for the ChimeraX modules cmd.py imports ----------------------
cx = types.ModuleType("chimerax")
core_m = types.ModuleType("chimerax.core")
cmds = types.ModuleType("chimerax.core.commands")
errs = types.ModuleType("chimerax.core.errors")
mapm = types.ModuleType("chimerax.map")


class CmdDesc:
    def __init__(self, required=(), keyword=(), required_arguments=(), synopsis=None):
        self.required, self.keyword, self.synopsis = required, keyword, synopsis


ran = []
for name in ("OpenFileNameArg", "SaveFileNameArg", "StringArg", "IntArg", "FloatArg", "BoolArg"):
    setattr(cmds, name, object())
cmds.CmdDesc = CmdDesc
cmds.run = lambda session, text, log=True: ran.append(text)
errs.UserError = type("UserError", (Exception,), {})
mapm.MapArg = object()
sys.modules.update({"chimerax": cx, "chimerax.core": core_m, "chimerax.core.commands": cmds,
                    "chimerax.core.errors": errs, "chimerax.map": mapm})

from localsta import cmd, mrcio  # noqa: E402


class Logger:
    def info(self, m): print("[log]", m)
    def status(self, m): pass


class Volume:
    def __init__(self, path):
        self._m, a = mrcio.read_mrc(path)
        self.data = types.SimpleNamespace(step=(a, a, a))
    def full_matrix(self):
        return self._m


d = sys.argv[1] if len(sys.argv) > 1 else "/tmp/ls6"
session = types.SimpleNamespace(logger=Logger())
vol = Volume(os.path.join(d, "tomogram.mrc"))
sta = cmd.localsta(session, vol, star=os.path.join(d, "particles.star"), box=48, max_iter=2,
                   output=os.path.join(d, "mockrun"))
print("ChimeraX would run:", ran)
for f in ("mockrun_average.mrc", "mockrun.star"):
    p = os.path.join(d, f)
    print(f, "exists" if os.path.exists(p) else "MISSING", os.path.getsize(p) if os.path.exists(p) else "")
print("keywords as users type them:", " ".join(
    k[0].split("_")[0] + "".join(w.title() for w in k[0].split("_")[1:]) for k in cmd.localsta_desc.keyword))
