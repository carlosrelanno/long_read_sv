#!/usr/bin/env python3
"""Write the runs of N (assembly gaps) of a FASTA as BED. Usage: make_gaps.py ref.fa out.bed [min_len]"""
import gzip
import re
import sys

ref, out = sys.argv[1], sys.argv[2]
min_len = int(sys.argv[3]) if len(sys.argv) > 3 else 100
opener = gzip.open if ref.endswith(".gz") else open


def flush(name, seq, o):
    if name is None:
        return
    s = "".join(seq).upper()
    for m in re.finditer(r"N{%d,}" % min_len, s):
        o.write(f"{name}\t{m.start()}\t{m.end()}\n")


with opener(ref, "rt") as fh, open(out, "w") as o:
    name, seq = None, []
    for line in fh:
        if line.startswith(">"):
            flush(name, seq, o)
            name, seq = line[1:].split()[0], []
        else:
            seq.append(line.rstrip())
    flush(name, seq, o)
