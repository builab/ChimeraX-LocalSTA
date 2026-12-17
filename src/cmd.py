"""The ChimeraX command:
    localsta <tomogram> star <file> [reference <map>] [options]
    localsta <tomogram> particles <ArtiaX list> [displayedOnly true] [reference <map>] [options]

Same as the Tools > Volume Data > LocalSTA panel. In the GUI it runs in the background;
progress and results appear in the Log."""

from chimerax.core.commands import (CmdDesc, OpenFileNameArg, StringArg, IntArg, FloatArg,
                                    BoolArg, ModelArg)
from chimerax.core.errors import UserError
from chimerax.map import MapArg


def localsta(session, volume, star=None, particles=None, displayed_only=True, reference=None,
             tomo_name=None, box=48, bin=1,
             diameter=None, lowpass=40.0, avg_lowpass=30.0, ang_range=12.0, ang_step=3.0,
             shift_range=2.0,
             iterations=3, wedge=True, min_tilt=-60.0, max_tilt=60.0, coord_pixel_size=None,
             threads=0):
    """Quick local subtomogram averaging; writes <tomogram>_aveNNN.mrc (+ .star)."""
    from . import core, runner
    from . import artiax_source
    if particles is not None and not artiax_source.is_particle_list(particles):
        raise UserError("#%s is not an ArtiaX particle list." % particles.id_string)
    if star is None and particles is None:
        lists = artiax_source.particle_lists(session)
        raise UserError("Give a STAR file (star particles.star) or an ArtiaX particle list "
                        "(particles #N)." + (" Open lists: %s" % ", ".join(
                            "#%s %s" % (p.id_string, p.name) for p in lists) if lists else ""))
    if reference is volume:
        raise UserError("The reference cannot be the tomogram itself.")
    opts = core.Options(box=box, bin=bin, diameter=diameter, lowpass=lowpass,
                        avg_lowpass=avg_lowpass, ang_range=ang_range,
                        ang_step=ang_step, shift_range=shift_range, iterations=iterations,
                        wedge=wedge, min_tilt=min_tilt, max_tilt=max_tilt, tomo_name=tomo_name,
                        coord_apix=coord_pixel_size, threads=threads)

    def done(ok, msg):
        session.logger.status("LocalSTA: %s" % msg)

    def progress(text, n, total):
        session.logger.status("LocalSTA: %s %d/%d" % (text, n, total))

    try:
        job = runner.Job(session, volume, star if particles is None else None, opts,
                         reference=reference, on_progress=progress, on_finish=done,
                         particle_list=particles, displayed_only=displayed_only).start()
    except (ValueError, OSError) as e:
        raise UserError(str(e))
    session.logger.info("LocalSTA started; averages will be written to %s as %s_aveNNN.mrc"
                        % (job.folder, job.prefix))
    return job


localsta_desc = CmdDesc(
    required=[("volume", MapArg)],
    keyword=[("star", OpenFileNameArg),
             ("particles", ModelArg),
             ("displayed_only", BoolArg),
             ("reference", MapArg),
             ("tomo_name", StringArg),
             ("box", IntArg),
             ("bin", IntArg),
             ("diameter", FloatArg),
             ("lowpass", FloatArg),
             ("avg_lowpass", FloatArg),
             ("ang_range", FloatArg),
             ("ang_step", FloatArg),
             ("shift_range", FloatArg),
             ("iterations", IntArg),
             ("wedge", BoolArg),
             ("min_tilt", FloatArg),
             ("max_tilt", FloatArg),
             ("coord_pixel_size", FloatArg),
             ("threads", IntArg)],
    synopsis="Quick local subtomogram averaging from a STAR file and one tomogram")
