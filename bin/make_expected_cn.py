#!/usr/bin/env python3
"""
sawfish expected copy-number BED files (XX and XY) for any reference, from its .fai and a BED of the
pseudoautosomal regions (e.g. chm13v2.0_PAR.bed). Same layout as sawfish's expected_cn.hg38.*.bed:
chrom, start, end, label, copy number; regions not listed default to 2.
  XX: chrY 0 copies (X is diploid, the default).
  XY: chrX PARs 2, rest of chrX 1; chrY PARs 0 (counted on chrX), rest of chrY 1.

Usage: make_expected_cn.py ref.fa.fai PAR.bed out_prefix   ->  out_prefix.XX.bed, out_prefix.XY.bed
"""
import sys
from collections import defaultdict

fai, par_bed, prefix = sys.argv[1:4]
size = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(fai) if l.strip()}
if "chrX" not in size or "chrY" not in size:
    sys.exit("chrX and chrY must be in the .fai")
par = defaultdict(list)
for l in open(par_bed):
    f = l.split()
    if len(f) >= 3 and f[1].isdigit() and f[0] in ("chrX", "chrY"):
        par[f[0]].append((int(f[1]), int(f[2])))
if not par["chrX"]:
    sys.exit(f"no chrX PAR in {par_bed}")


def segments(chrom, par_cn, uniq_cn):
    out, pos, k = [], 0, 0
    for s, e in sorted(par[chrom]):
        if s > pos:
            out.append((chrom, pos, s, f"uniq_{len([o for o in out if o[3].startswith('uniq')]) + 1}", uniq_cn))
        k += 1
        out.append((chrom, s, e, f"PAR_{k}", par_cn))
        pos = e
    if pos < size[chrom]:
        out.append((chrom, pos, size[chrom], f"uniq_{len([o for o in out if o[3].startswith('uniq')]) + 1}", uniq_cn))
    return out


with open(f"{prefix}.XX.bed", "w") as o:
    o.write(f"chrY\t0\t{size['chrY']}\tchrY\t0\n")
with open(f"{prefix}.XY.bed", "w") as o:
    for r in segments("chrX", 2, 1) + segments("chrY", 0, 1):
        o.write("\t".join(map(str, r)) + "\n")
print(f"{prefix}.XX.bed, {prefix}.XY.bed (chrX PARs: {sorted(par['chrX'])}; chrY PARs: {sorted(par['chrY'])})")
