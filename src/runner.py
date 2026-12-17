"""Runs LocalSTA in a background thread inside ChimeraX, saves numbered averages
(<tomogram>_ave001.mrc, _ave002.mrc, ...) and opens each one as it is written."""

import os
import threading
import traceback

_MAP_EXT = (".mrc", ".map", ".rec", ".ccp4", ".mrcs", ".st", ".ali")


def output_prefix(volume):
    name = os.path.basename(getattr(getattr(volume, "data", None), "path", "") or volume.name)
    stem, ext = os.path.splitext(name)
    stem = stem if ext.lower() in _MAP_EXT else name
    return "".join(c if (c.isalnum() or c in "._-") else "_" for c in stem) or "tomo"


def output_folder(volume, star_path=None):
    path = getattr(getattr(volume, "data", None), "path", None)
    cands = [os.path.dirname(os.path.abspath(path))] if isinstance(path, str) and path else []
    if star_path:
        cands.append(os.path.dirname(os.path.abspath(star_path)))
    cands.append(os.getcwd())
    for d in cands:
        if os.path.isdir(d) and os.access(d, os.W_OK):
            return d
    return os.path.expanduser("~")


class Job:
    """One LocalSTA run. Call start(); progress, log lines and results come back on the
    main thread through session.ui.thread_safe."""

    def __init__(self, session, volume, star_path, options, reference=None, folder=None,
                 on_progress=None, on_finish=None, particle_list=None, displayed_only=True,
                 voxel_size=None, pixel_size=None):
        """Particles come from star_path, or, if particle_list is given, from that ArtiaX
        particle list (star_path may then be None)."""
        self.session = session
        self.volume = volume
        self.star_path = star_path
        self.particle_list = particle_list
        self.displayed_only = displayed_only
        self.voxel_size = voxel_size          # override of the tomogram's voxel size (A)
        self.pixel_size = pixel_size          # pixel size of the particle coordinates (A)
        self.options = options
        self.reference = reference
        self.folder = folder or output_folder(volume, star_path)
        self.prefix = output_prefix(volume)
        self.on_progress = on_progress
        self.on_finish = on_finish
        self.engine = None
        self.thread = None
        self.written = []
        self._opened = []
        self._cancel = False

    # main thread ------------------------------------------------------------

    def start(self):
        from . import star as starmod
        v = self.volume
        import copy
        step = tuple(float(s) for s in v.data.step)
        if self.voxel_size:
            self._apix = float(self.voxel_size)
        else:
            if max(step) - min(step) > 1e-3 * max(step):
                raise ValueError("The tomogram's voxels are not cubic (%g, %g, %g)." % step)
            self._apix = step[0]
        self.options = copy.copy(self.options)
        self._data = v.full_matrix()
        self._ref = None
        if self.reference is not None:
            rs = self.reference.data.step
            self._ref = (self.reference.full_matrix().copy(), float(rs[0]))
        if self.particle_list is not None:
            from . import artiax_source
            self._blocks = artiax_source.blocks_from_particle_list(
                self.particle_list, v, self.prefix, self.displayed_only,
                pixel_size=self.pixel_size, voxel_size=self._apix)
            self.options.coord_apix = self._apix        # the table is in tomogram voxels
            self._log("LocalSTA: %d particles from ArtiaX list #%s %s"
                      % (len(self._blocks[0].rows), self.particle_list.id_string, self.particle_list.name))
        else:
            self._blocks = starmod.read_star(self.star_path)
            if self.pixel_size:
                self.options.coord_apix = float(self.pixel_size)
        if getattr(self.session.ui, "is_gui", False):
            self.thread = threading.Thread(target=self._work, daemon=True)
            self.thread.start()
        else:
            self._work()
        return self

    def cancel(self):
        self._cancel = True
        if self.engine is not None:
            self.engine.cancel()

    def _main(self, func, *args):
        ui = self.session.ui
        if getattr(ui, "is_gui", False) and threading.current_thread() is not threading.main_thread():
            ui.thread_safe(func, *args)
        else:
            func(*args)

    def _log(self, msg):
        self._main(self.session.logger.info, msg)

    def _open(self, path, label):
        from chimerax.core.commands import run
        for m in self._opened:                      # keep earlier averages, hidden
            try:
                m.display = False
            except Exception:
                pass
        try:
            models = run(self.session, 'open "%s"' % path, log=False)
        except Exception as e:
            self.session.logger.warning("LocalSTA could not open %s: %s" % (path, e))
            return
        if isinstance(models, (list, tuple)):
            self._opened.extend(models)
        self.session.logger.info("LocalSTA %s: %s" % (label, path))

    # worker thread ------------------------------------------------------------

    def _progress(self, text, done, total):
        if self.on_progress:
            self._main(self.on_progress, text, done, total)

    def _save(self, iteration, avg):
        from . import core, mrcio, star as starmod
        n = core.next_output_number(self.folder, self.prefix)
        stem = os.path.join(self.folder, "%s_ave%03d" % (self.prefix, n))
        lp = self.options.avg_lowpass
        mrcio.write_mrc(stem + ".mrc", core.lowpass_map(avg, self.engine.apix, lp), self.engine.apix)
        files = [stem + ".mrc"]
        if iteration > 0:
            starmod.write_star(stem + ".star", self.engine.update_star())
            files.append(stem + ".star")
        self.written.extend(files)
        label = "starting average (STAR poses)" if iteration == 0 else "iteration %d" % iteration
        if lp and lp > 2.0 * self.engine.apix:
            label += ", low-pass %g A" % lp
        self._main(self._open, stem + ".mrc", label)

    def _work(self):
        from . import core
        ok, msg = False, ""
        try:
            self._progress("Cutting particles", 0, 1)
            self.engine = core.LocalSTA(self._data, self._apix, self._blocks, self.options,
                                        reference=self._ref, log=self._log, progress=self._progress)
            del self._data
            if self._cancel:
                raise core.Cancelled()
            self.engine.run(on_average=self._save)
            ok, msg = True, "Done"
        except core.Cancelled:
            msg = "Stopped"
            self._log("LocalSTA stopped.")
        except Exception as e:
            msg = "Error: %s" % e
            tb = traceback.format_exc()
            self._main(self.session.logger.error, "LocalSTA failed: %s\n%s" % (e, tb))
        if self.on_finish:
            self._main(self.on_finish, ok, msg)
