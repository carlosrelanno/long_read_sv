#!/usr/bin/env python3
"""
Regions of the target assembly of a UCSC chain file that are not covered by any aligned block,
written as BED (e.g. hg38 regions without a 1:1 alignment to T2T-CHM13 from grch38-chm13v2.chain).

Usage: chain_uncovered.py file.chain[.gz] out.bed [min_len] [label] [chrom_sizes]
  min_len      shortest uncovered segment to report (default 1000; smaller ones are indels)
  chrom_sizes  optional 2-column file (e.g. a .fai) to also report chromosomes absent from the chain
"""
import gzip
import sys
from collections import defaultdict

chain, out = sys.argv[1], sys.argv[2]
min_len = int(sys.argv[3]) if len(sys.argv) > 3 else 1000
label = sys.argv[4] if len(sys.argv) > 4 else "no_1to1_alignment"
sizes_file = sys.argv[5] if len(sys.argv) > 5 else None

opener = gzip.open if chain.endswith(".gz") else open
blocks, size = defaultdict(list), {}
with opener(chain, "rt") as fh:
    t = None
    for line in fh:
        f = line.split()
        if not f:
            continue
        if f[0] == "chain":
            # chain score tName tSize tStrand tStart tEnd qName qSize qStrand qStart qEnd id
            t, size[f[2]], pos = f[2], int(f[3]), int(f[5])
            if f[4] != "+":
                raise SystemExit("target strand '-' not supported")
            continue
        b = int(f[0])
        blocks[t].append((pos, pos + b))
        pos += b + (int(f[1]) if len(f) > 1 else 0)

if sizes_file:
    for line in open(sizes_file):
        c, l = line.split("\t")[:2]
        size.setdefault(c, int(l))

with open(out, "w") as o:
    for c in sorted(size):
        prev = 0
        for s, e in sorted(blocks.get(c, [])):
            if s - prev >= min_len:
                o.write(f"{c}\t{prev}\t{s}\t{label}\n")
            prev = max(prev, e)
        if size[c] - prev >= min_len:
            o.write(f"{c}\t{prev}\t{size[c]}\t{label}\n")
