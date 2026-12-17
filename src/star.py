"""Minimal STAR reader/writer that keeps every block and column it does not touch."""

import shlex


class StarBlock:
    def __init__(self, name):
        self.name = name          # without the "data_" prefix
        self.is_loop = False
        self.labels = []          # loop column names, without "_"
        self.rows = []            # list of lists of strings
        self.pairs = []           # (label, value) for non-loop blocks

    def column(self, label):
        return self.labels.index(label)

    def has(self, label):
        return label in self.labels

    def get(self, label, cast=str):
        i = self.column(label)
        return [cast(r[i]) for r in self.rows]

    def set(self, label, values, fmt="{:.6f}"):
        if label not in self.labels:
            self.labels.append(label)
            for r in self.rows:
                r.append("0")
        i = self.column(label)
        for r, v in zip(self.rows, values):
            r[i] = fmt.format(v) if not isinstance(v, str) else v


def _tokens(line):
    try:
        return shlex.split(line, posix=True)
    except ValueError:
        return line.split()


def read_star(path):
    blocks = []
    cur = None
    in_loop_header = False
    with open(path, "r") as f:
        for raw in f:
            line = raw.strip()
            if not line or line.startswith("#"):
                if cur is not None and cur.is_loop and cur.rows:
                    in_loop_header = False
                continue
            if line.startswith("data_"):
                cur = StarBlock(line[5:])
                blocks.append(cur)
                in_loop_header = False
                continue
            if cur is None:
                continue
            if line.startswith("loop_"):
                cur.is_loop = True
                in_loop_header = True
                continue
            if line.startswith("_"):
                tok = _tokens(line)
                label = tok[0][1:]
                if cur.is_loop and in_loop_header:
                    cur.labels.append(label)
                else:
                    cur.pairs.append((label, tok[1] if len(tok) > 1 else ""))
                continue
            if cur.is_loop:
                in_loop_header = False
                tok = _tokens(line)
                if len(tok) == len(cur.labels):
                    cur.rows.append(tok)
                elif tok:
                    raise ValueError("STAR block data_%s: row with %d values for %d columns: %s"
                                     % (cur.name, len(tok), len(cur.labels), line[:80]))
    return blocks


def _fmt(v):
    if v == "" or any(c.isspace() for c in v):
        return '"%s"' % v
    return v


def write_star(path, blocks):
    with open(path, "w") as f:
        f.write("\n# version 50001 (written by ChimeraX LocalSTA)\n\n")
        for b in blocks:
            f.write("data_%s\n\n" % b.name)
            if b.is_loop:
                f.write("loop_\n")
                for i, lab in enumerate(b.labels, 1):
                    f.write("_%s #%d\n" % (lab, i))
                for r in b.rows:
                    f.write(" ".join(_fmt(v) for v in r) + "\n")
            else:
                for lab, v in b.pairs:
                    f.write("_%s %s\n" % (lab, _fmt(v)))
            f.write("\n\n")


def find_particle_block(blocks):
    """The loop block holding particles: 'particles' if present, else the loop with
    coordinates (RELION 3-style files have a single unnamed data_ block)."""
    for b in blocks:
        if b.is_loop and b.name == "particles":
            return b
    for b in blocks:
        if b.is_loop and (b.has("rlnCenteredCoordinateXAngst") or b.has("rlnCoordinateX")):
            return b
    raise ValueError("No particle table with coordinates found in the STAR file.")


def optics_value(blocks, label):
    """First value of an optics-table column, or None."""
    for b in blocks:
        if b.is_loop and b.name == "optics" and b.has(label) and b.rows:
            return b.get(label)[0]
    return None
