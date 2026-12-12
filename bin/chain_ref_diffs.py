#!/usr/bin/env python3
"""
Insertions and deletions between two assemblies from a UCSC chain file, written as an SV table in
target (e.g. hg38) coordinates. Used to flag SVs whose alternative allele is the reference allele of
the other assembly (grch38-chm13v2.chain: SVs called on hg38 where the sample looks like T2T-CHM13).

Two sources:
  - gaps inside a chain (lines 'size dt dq'): dt > 0, dq = 0 -> sequence only in the target;
    dq > 0, dt = 0 -> sequence only in the query
  - gaps between consecutive chains of the same target and query chromosome and strand (the T2T
    v1_nflo chains are split where > 1 kb is unaligned): target gap and query gap; one-sided when
    the other side is <= --max-other bp or <= --max-other-frac of it
Output (TSV, gzip), as from svfreq_from_vcf.py without frequencies:
  chrom, start (0-based), end, svtype, svlen, id, source
  svtype DEL = sequence only in the target (an SV sample carrying it as a DEL matches the query)
  svtype INS = sequence only in the query (start = end = insertion point in the target)
Usage: chain_ref_diffs.py file.chain[.gz] out.tsv.gz [--min-size 50] [--max-other 10] [--max-other-frac 0.1]
Standard library only.
"""
import argparse
import gzip
from collections import defaultdict

ap = argparse.ArgumentParser()
ap.add_argument("chain")
ap.add_argument("out")
ap.add_argument("--min-size", type=int, default=50)
ap.add_argument("--max-other", type=int, default=10, help="between chains: largest gap on the other side (bp)")
ap.add_argument("--max-other-frac", type=float, default=0.1, help="... or this fraction of the gap")
a = ap.parse_args()

rows = []
chains = defaultdict(list)          # target chrom -> (tStart, tEnd, qName, qStrand, qStart, qEnd)
n_chain = 0
op = gzip.open if a.chain.endswith(".gz") else open
with op(a.chain, "rt") as fh:
    for line in fh:
        f = line.split()
        if not f:
            continue
        if f[0] == "chain":
            # chain score tName tSize tStrand tStart tEnd qName qSize qStrand qStart qEnd id
            n_chain += 1
            tn, tp, qn, qs, qp = f[2], int(f[5]), f[7], f[9], int(f[10])
            if f[4] != "+":
                raise SystemExit("target strand '-' not supported")
            chains[tn].append((int(f[5]), int(f[6]), qn, qs, int(f[10]), int(f[11])))
            continue
        b = int(f[0])
        tp += b
        qp += b
        if len(f) < 3:
            continue
        dt, dq = int(f[1]), int(f[2])
        if dt >= a.min_size and dq == 0:
            rows.append((tn, tp, tp + dt, "DEL", dt, f"{tn}:{tp}-{tp + dt}>{qn}:{qp}", "within_chain"))
        elif dq >= a.min_size and dt == 0:
            rows.append((tn, tp, tp, "INS", dq, f"{tn}:{tp}>{qn}:{qp}-{qp + dq}{'(-)' if qs == '-' else ''}", "within_chain"))
        tp += dt
        qp += dq

n_within = len(rows)
for tn, cs in chains.items():
    cs.sort()
    for p, n in zip(cs, cs[1:]):
        if p[2] != n[2] or p[3] != n[3]:
            continue
        gt, gq = n[0] - p[1], n[4] - p[5]
        if gt < 0 or gq < 0:
            continue
        if gt >= a.min_size and gq <= max(a.max_other, a.max_other_frac * gt):
            rows.append((tn, p[1], n[0], "DEL", gt, f"{tn}:{p[1]}-{n[0]}>{p[2]}:{p[5]}", "between_chains"))
        elif gq >= a.min_size and gt <= max(a.max_other, a.max_other_frac * gq):
            rows.append((tn, p[1], p[1], "INS", gq, f"{tn}:{p[1]}>{p[2]}:{p[5]}-{n[4]}{'(-)' if p[3] == '-' else ''}", "between_chains"))

rows.sort(key=lambda r: (r[0], r[1]))
with gzip.open(a.out, "wt") as o:
    o.write("chrom\tstart\tend\tsvtype\tsvlen\tid\tsource\n")
    for r in rows:
        o.write("\t".join(map(str, r)) + "\n")
nd = sum(r[3] == "DEL" for r in rows)
print(f"{n_chain:,} chains; {len(rows):,} differences >= {a.min_size} bp ({n_within:,} within chains, "
      f"{len(rows) - n_within:,} between chains): {nd:,} only in the target (DEL), {len(rows) - nd:,} only in the query (INS)")
