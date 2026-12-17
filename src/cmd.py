"""The ChimeraX command:  localsta <tomogram> star <file> [options]"""

import os

from chimerax.core.commands import (CmdDesc, OpenFileNameArg, SaveFileNameArg, StringArg,
                                    IntArg, FloatArg, BoolArg, run)
from chimerax.core.errors import UserError
from chimerax.map import MapArg


def localsta(session, volume, star=None, tomo_name=None, box=64, bin=1, diameter=None,
             lowpass=35.0, ang_range=5.0, ang_step=2.5, fine_step=None, shift_range=3.0,
             max_iter=5, min_tilt=-60.0, max_tilt=60.0, leave_one_out=True,
             coord_pixel_size=None, threads=0, output=None, open_result=True):
    """Refine particle poses locally against their own average and open the average."""
    from . import core, star as starmod, mrcio

    if star is None:
        raise UserError("Give the particle STAR file: localsta #1 star particles.star")
    step = tuple(float(s) for s in volume.data.step)
    if max(step) - min(step) > 1e-3 * max(step):
        raise UserError("The tomogram's voxels are not cubic (%g, %g, %g)." % step)
    log = session.logger
    log.status("LocalSTA: reading the tomogram")
    data = volume.full_matrix()
    try:
        blocks = starmod.read_star(star)
    except Exception as e:
        raise UserError("Could not read %s: %s" % (star, e))
    opts = core.Options(box=box, bin=bin, diameter=diameter, lowpass=lowpass, ang_range=ang_range,
                        ang_step=ang_step, fine_step=fine_step, shift_range=shift_range,
                        max_iter=max_iter, min_tilt=min_tilt, max_tilt=max_tilt,
                        leave_one_out=leave_one_out, tomo_name=tomo_name,
                        coord_apix=coord_pixel_size, threads=threads)
    try:
        sta = core.LocalSTA(data, step[0], blocks, opts, log=log.info, status=log.status)
    except ValueError as e:
        raise UserError(str(e))
    sta.run()
    log.status("LocalSTA: computing the final average")
    avg = sta.average()

    if output is None:
        base = star[:-5] if star.lower().endswith(".star") else star
        output = base + "_localsta"
    elif output.lower().endswith(".mrc"):
        output = output[:-4]
    mrc_path, star_path = output + "_average.mrc", output + ".star"
    mrcio.write_mrc(mrc_path, avg, sta.apix)
    starmod.write_star(star_path, sta.update_star())
    log.info("LocalSTA wrote %s and %s" % (mrc_path, star_path))
    log.status("")
    if open_result:
        run(session, 'open "%s"' % mrc_path, log=False)
    return sta


localsta_desc = CmdDesc(
    required=[("volume", MapArg)],
    keyword=[("star", OpenFileNameArg),
             ("tomo_name", StringArg),
             ("box", IntArg),
             ("bin", IntArg),
             ("diameter", FloatArg),
             ("lowpass", FloatArg),
             ("ang_range", FloatArg),
             ("ang_step", FloatArg),
             ("fine_step", FloatArg),
             ("shift_range", FloatArg),
             ("max_iter", IntArg),
             ("min_tilt", FloatArg),
             ("max_tilt", FloatArg),
             ("leave_one_out", BoolArg),
             ("coord_pixel_size", FloatArg),
             ("threads", IntArg),
             ("output", SaveFileNameArg),
             ("open_result", BoolArg)],
    required_arguments=["star"],
    synopsis="Local subtomogram refinement from a STAR file and one tomogram")
