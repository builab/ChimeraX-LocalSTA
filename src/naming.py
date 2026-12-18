"""Names for averages and the run record.

<tomogram>_all1184               all particles
<tomogram>_sel412                a selection
<tomogram>_tubes1-3_n412         a selection, when particles carry rlnHelicalTubeID
Existing files are never overwritten: _2, _3, ... are added."""

import csv
import os
import re
import time


def clean(text):
    t = re.sub(r"[^A-Za-z0-9._+-]+", "_", text.strip()).strip("_")
    return t or "localsta"


def tube_label(ids):
    """[1, 2, 3, 7] -> 'tubes1-3+7'; [2] -> 'tube2'."""
    u = sorted(set(ids))
    if not u:
        return ""
    runs, start, prev = [], u[0], u[0]
    for v in u[1:] + [None]:
        if v is not None and v == prev + 1:
            prev = v
            continue
        runs.append("%d" % start if start == prev else "%d-%d" % (start, prev))
        if v is not None:
            start = prev = v
    return ("tube" if len(u) == 1 else "tubes") + "+".join(runs)


def default_name(prefix, n, selected, tubes=None, all_tubes=None):
    """prefix: tomogram name; n: particle count; tubes: tube IDs of the chosen particles;
    all_tubes: tube IDs of all particles (to tell a full selection from a partial one)."""
    if not selected:
        return clean("%s_all%d" % (prefix, n))
    if tubes:
        if all_tubes is not None and set(tubes) == set(all_tubes) and len(tubes) == len(all_tubes):
            return clean("%s_all%d" % (prefix, n))
        return clean("%s_%s_n%d" % (prefix, tube_label(tubes), n))
    return clean("%s_sel%d" % (prefix, n))


def unique_stem(folder, name):
    """name, or name_2, name_3, ... so that neither <stem>.mrc nor <stem>_it*.mrc exist."""
    def taken(stem):
        if os.path.exists(os.path.join(folder, stem + ".mrc")):
            return True
        pat = re.compile(re.escape(stem) + r"_it\d+\.mrc$")
        return any(pat.match(f) for f in os.listdir(folder))
    stem, k = name, 1
    while taken(stem):
        k += 1
        stem = "%s_%d" % (name, k)
    return stem


RUN_FIELDS = ["date", "name", "file", "particles", "source", "selection", "tubes", "reference",
              "voxel_A", "particle_pixel_A", "box", "bin", "mask_fraction", "align_lowpass_A",
              "average_filter_A", "search_deg", "step_deg", "shift_voxels", "iterations",
              "missing_wedge", "seconds"]


def append_run(path, record):
    """Append one run to a tab-separated record, writing the header for a new file."""
    new = not os.path.exists(path)
    with open(path, "a", newline="") as f:
        w = csv.DictWriter(f, fieldnames=RUN_FIELDS, delimiter="\t", extrasaction="ignore")
        if new:
            w.writeheader()
        rec = dict(record)
        rec.setdefault("date", time.strftime("%Y-%m-%d %H:%M:%S"))
        w.writerow(rec)
