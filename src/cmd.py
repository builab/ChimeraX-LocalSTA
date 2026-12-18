"""The ChimeraX command:
    localsta <tomogram> particles <ArtiaX list> [selectedOnly true] [options]
    localsta <tomogram> star <file> [options]

Same as Tools > General > LocalSTA. Writes <name>.mrc to the current directory (and
<name>_itN.mrc with keepIterations true) and records the run in
<tomogram>_localsta_runs.tsv. In the GUI it runs in the background; see the Log."""

from chimerax.core.commands import (CmdDesc, OpenFileNameArg, StringArg, IntArg, FloatArg,
                                    BoolArg, ModelArg)
from chimerax.core.errors import UserError
from chimerax.map import MapArg


def localsta(session, volume, star=None, particles=None, selected_only=False, reference=None,
             name=None, keep_iterations=False, tomo_name=None, box=48, bin=1, mask=0.7,
             lowpass=40.0, avg_lowpass=30.0, ang_range=12.0, ang_step=4.0, shift_range=2.0,
             iterations=2, wedge=True, min_tilt=-60.0, max_tilt=60.0, coord_pixel_size=None,
             voxel_size=None, threads=0, symmetry="C1", rise=None, twist=None, central_z=50.0,
             helical=False, wedge_compensation=False):
    """Quick local subtomogram averaging."""
    from . import artiax_source, core, runner
    if particles is not None and not artiax_source.is_particle_list(particles):
        raise UserError("#%s is not an ArtiaX particle list." % particles.id_string)
    if star is None and particles is None:
        lists = artiax_source.particle_lists(session)
        raise UserError("Give an ArtiaX particle list (particles #N) or a STAR file "
                        "(star particles.star)." + (" Open lists: %s" % ", ".join(
                            "#%s %s" % (p.id_string, p.name) for p in lists) if lists else ""))
    if reference is volume:
        raise UserError("The reference cannot be the tomogram itself.")
    opts = core.Options(box=box, bin=bin, mask_fraction=mask, lowpass=lowpass,
                        avg_lowpass=avg_lowpass, ang_range=ang_range, ang_step=ang_step,
                        shift_range=shift_range, iterations=iterations, wedge=wedge,
                        min_tilt=min_tilt, max_tilt=max_tilt, tomo_name=tomo_name,
                        threads=threads, symmetry=symmetry, helical_rise=rise,
                        helical_twist=twist, helical_central=central_z / 100.0,
                        helical=helical, wedge_average=wedge_compensation)

    def done(ok, msg):
        session.logger.status("LocalSTA: %s" % msg)

    def progress(text, n, total):
        session.logger.status("LocalSTA: %s %d/%d" % (text, n, total))

    try:
        job = runner.Job(session, volume, star if particles is None else None, opts,
                         reference=reference, name=name, keep_iterations=keep_iterations,
                         on_progress=progress, on_finish=done, particle_list=particles,
                         selected_only=selected_only and particles is not None,
                         voxel_size=voxel_size, pixel_size=coord_pixel_size).start()
    except (ValueError, OSError) as e:
        raise UserError(str(e))
    return job


localsta_desc = CmdDesc(
    required=[("volume", MapArg)],
    keyword=[("star", OpenFileNameArg),
             ("particles", ModelArg),
             ("selected_only", BoolArg),
             ("reference", MapArg),
             ("name", StringArg),
             ("keep_iterations", BoolArg),
             ("tomo_name", StringArg),
             ("box", IntArg),
             ("bin", IntArg),
             ("mask", FloatArg),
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
             ("voxel_size", FloatArg),
             ("threads", IntArg),
             ("symmetry", StringArg),
             ("rise", FloatArg),
             ("twist", FloatArg),
             ("central_z", FloatArg),
             ("helical", BoolArg),
             ("wedge_compensation", BoolArg)],
    synopsis="Quick local subtomogram averaging from ArtiaX particles or a STAR file",
    url="help:user/commands/localsta.html")
