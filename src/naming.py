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


def default_name(prefix, n, selected, tubes=None, all_tubes=None, suffix=""):
    """prefix: tomogram name; n: particle count; tubes: tube IDs of the chosen particles;
    all_tubes: tube IDs of all particles (to tell a full selection from a partial one);
    suffix: e.g. the symmetry ('C9', 'helical'), added at the end."""
    if not selected or (tubes and all_tubes is not None and set(tubes) == set(all_tubes)
                        and len(tubes) == len(all_tubes)):
        name = "%s_all%d" % (prefix, n)
    elif tubes:
        name = "%s_%s_n%d" % (prefix, tube_label(tubes), n)
    else:
        name = "%s_sel%d" % (prefix, n)
    if suffix:
        name += "_" + suffix
    return clean(name)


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
              "missing_wedge", "symmetry", "wedge_compensation", "seconds"]


def append_run(path, record):
    """Append one run to a tab-separated record, writing the header for a new file."""
    new = not os.path.exists(path)
    if not new:
        # a record from an older version may have fewer columns: rewrite it with the
        # current header, keeping its rows (missing fields left empty)
        with open(path, newline="") as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
            f.seek(0)
            header = f.readline().rstrip("\r\n").split("\t")
        if header != RUN_FIELDS:
            with open(path, "w", newline="") as f:
                w = csv.DictWriter(f, fieldnames=RUN_FIELDS, delimiter="\t", extrasaction="ignore")
                w.writeheader()
                for r in rows:
                    w.writerow({k: (v if v is not None else "") for k, v in r.items() if k})
    with open(path, "a", newline="") as f:
        w = csv.DictWriter(f, fieldnames=RUN_FIELDS, delimiter="\t", extrasaction="ignore")
        if new:
            w.writeheader()
        rec = dict(record)
        rec.setdefault("date", time.strftime("%Y-%m-%d %H:%M:%S"))
        w.writerow(rec)
