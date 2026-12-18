"""Runs LocalSTA in a background thread inside ChimeraX.

Writes <name>.mrc (the final average, low-passed by the average filter) to the current
directory, plus <name>_it0.mrc, _it1.mrc, ... if keep_iterations, and appends one line per
run to <tomogram>_localsta_runs.tsv there. Nothing is opened in ChimeraX."""

import copy
import os
import threading
import time
import traceback

_MAP_EXT = (".mrc", ".map", ".rec", ".ccp4", ".mrcs", ".st", ".ali")


def output_prefix(volume):
    name = os.path.basename(getattr(getattr(volume, "data", None), "path", "") or volume.name)
    stem, ext = os.path.splitext(name)
    stem = stem if ext.lower() in _MAP_EXT else name
    return "".join(c if (c.isalnum() or c in "._-") else "_" for c in stem) or "tomo"


class Job:
    """One LocalSTA run. Call start(); progress, log lines and the end of the run come back
    on the main thread through session.ui.thread_safe."""

    def __init__(self, session, volume, star_path, options, reference=None, name=None,
                 keep_iterations=False, folder=None, on_progress=None, on_finish=None,
                 particle_list=None, selected_only=False, voxel_size=None, pixel_size=None):
        """Particles come from star_path, or from the ArtiaX particle_list (then star_path
        may be None); with selected_only, only the particles selected in ArtiaX."""
        self.session = session
        self.volume = volume
        self.star_path = star_path
        self.options = copy.copy(options)
        self.reference = reference
        self.prefix = output_prefix(volume)
        self.name = name
        # iterations 0: average only, at the current poses (no alignment, no reference)
        self.average_only = int(options.iterations) == 0
        if self.average_only:
            self.reference = None
            keep_iterations = False
        self.keep_iterations = keep_iterations
        self.folder = folder or os.getcwd()
        self.on_progress = on_progress
        self.on_finish = on_finish
        self.particle_list = particle_list
        self.selected_only = selected_only
        self.voxel_size = voxel_size          # override of the tomogram's voxel size (A)
        self.pixel_size = pixel_size          # pixel size of the particle coordinates (A)
        self.engine = None
        self.thread = None
        self.written = []
        self.output = None
        self._cancel = False

    # main thread ------------------------------------------------------------

    def start(self):
        from . import star as starmod, naming
        v = self.volume
        step = tuple(float(s) for s in v.data.step)
        if self.voxel_size:
            self._apix = float(self.voxel_size)
        else:
            if max(step) - min(step) > 1e-3 * max(step):
                raise ValueError("The tomogram's voxels are not cubic (%g, %g, %g)." % step)
            self._apix = step[0]
            from .artiax_source import is_unset, DEFAULT_PIXEL
            if is_unset(self._apix):
                self._apix = DEFAULT_PIXEL
                self._log("LocalSTA: the tomogram's voxel size is 1 Å (not set in the header); "
                          "using %g Å." % DEFAULT_PIXEL)
        if not os.access(self.folder, os.W_OK):
            raise ValueError("Cannot write to the current directory %s; change it with the "
                             "'cd' command." % self.folder)
        tubes = None
        if self.particle_list is not None:
            from . import artiax_source
            self._blocks = artiax_source.blocks_from_particle_list(
                self.particle_list, v, self.prefix, self.selected_only,
                pixel_size=self.pixel_size, voxel_size=self._apix)
            self.options.coord_apix = self._apix        # the table is in tomogram voxels
            tubes = artiax_source.tube_ids(self.particle_list, self.selected_only)
            self._source = "ArtiaX #%s %s" % (self.particle_list.id_string, self.particle_list.name)
        else:
            self._blocks = starmod.read_star(self.star_path)
            if self.pixel_size:
                self.options.coord_apix = float(self.pixel_size)
            self._source = self.star_path
        self._data = v.full_matrix()
        self._ref = None
        if self.reference is not None:
            rs = self.reference.data.step
            self._ref = (self.reference.full_matrix().copy(), float(rs[0]))
        from .star import find_particle_block
        n = len(find_particle_block(self._blocks).rows)
        from .symmetry import Symmetry
        o = self.options
        self._sym = Symmetry(o.symmetry, o.helical, o.helical_rise, o.helical_twist,
                             o.helical_central)                   # checks the input early
        if not self.name:
            self.name = naming.default_name(self.prefix, n, self.selected_only, tubes,
                                            suffix="_".join(
                                                p for p in (self._sym.label,
                                                            "mw" if o.wedge_average else "",
                                                            "noalign" if self.average_only else "")
                                                if p))
        self.stem = naming.unique_stem(self.folder, naming.clean(self.name))
        self._tubes = naming.tube_label(tubes) if tubes else ""
        self._t0 = time.time()
        self._log("LocalSTA %s: %d particles from %s%s" % (
            self.stem, n, self._source, " (selected)" if self.selected_only else ""))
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

    # worker thread ------------------------------------------------------------

    def _progress(self, text, done, total):
        if self.on_progress:
            self._main(self.on_progress, text, done, total)

    def _save(self, iteration, avg):
        from . import core, mrcio
        final = iteration == int(self.options.iterations)
        if not (final or self.keep_iterations):
            return
        if self.options.wedge_average:
            avg = self.engine.weighted_average()
        mapped = core.lowpass_map(avg, self.engine.apix, self.options.avg_lowpass)
        if self.keep_iterations:
            path = os.path.join(self.folder, "%s_it%d.mrc" % (self.stem, iteration))
            mrcio.write_mrc(path, mapped, self.engine.apix)
            self.written.append(path)
        if final:
            path = os.path.join(self.folder, self.stem + ".mrc")
            mrcio.write_mrc(path, mapped, self.engine.apix)
            self.written.append(path)
            self.output = path

    def _record(self):
        from . import naming
        o, e = self.options, self.engine
        ref = "none (STAR-pose average)" if self.reference is None else \
            "#%s %s" % (self.reference.id_string, self.reference.name)
        naming.append_run(os.path.join(self.folder, "%s_localsta_runs.tsv" % self.prefix), {
            "name": self.stem, "file": os.path.basename(self.output),
            "particles": len(e.particles), "source": self._source,
            "selection": "selected" if self.selected_only else "all", "tubes": self._tubes,
            "reference": ref, "voxel_A": "%.4g" % self._apix,
            "particle_pixel_A": ("%.4g" % o.coord_apix) if o.coord_apix else "",
            "box": e.N, "bin": o.bin, "mask_fraction": "%.2f" % o.mask_fraction,
            "align_lowpass_A": o.lowpass, "average_filter_A": o.avg_lowpass or "none",
            "search_deg": o.ang_range, "step_deg": o.ang_step, "shift_voxels": o.shift_range,
            "iterations": o.iterations,
            "missing_wedge": ("%g..%g" % (o.min_tilt, o.max_tilt)) if o.wedge else "off",
            "symmetry": self._sym.describe(),
            "wedge_compensation": "yes" if o.wedge_average else "no",
            "seconds": "%.0f" % (time.time() - self._t0)})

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
            self._record()
            ok, msg = True, "Wrote %s" % os.path.basename(self.output)
            self._log("LocalSTA wrote %s (%d particles); run recorded in %s_localsta_runs.tsv"
                      % (self.output, len(self.engine.particles), self.prefix))
        except core.Cancelled:
            msg = "Stopped"
            self._log("LocalSTA stopped.")
        except Exception as e:
            msg = "Error: %s" % e
            self._main(self.session.logger.error,
                       "LocalSTA failed: %s\n%s" % (e, traceback.format_exc()))
        if self.on_finish:
            self._main(self.on_finish, ok, msg)
