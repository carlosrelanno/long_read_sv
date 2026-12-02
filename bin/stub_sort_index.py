#!/usr/bin/env python3
"""Only for 'nextflow run -stub': sort, bgzip and index a VCF with pysam (instead of bcftools)."""
import sys, gzip, pysam
src, dst = sys.argv[1], sys.argv[2]
with open(src, "rb") as fh:
    gz = fh.read(2) == b"\x1f\x8b"
lines = (gzip.open if gz else open)(src, "rt").read().splitlines(True)
hdr = [l for l in lines if l.startswith("#")]
order = {}
for l in hdr:
    if l.startswith("##contig=<ID="):
        order[l.split("ID=")[1].split(",")[0].split(">")[0]] = len(order)
body = sorted((l for l in lines if not l.startswith("#")), key=lambda l: (order.get(l.split("\t")[0], 1e9), int(l.split("\t")[1])))
plain = dst[:-3] if dst.endswith(".gz") else dst
open(plain, "w").writelines(hdr + body)
pysam.tabix_index(plain, preset="vcf", force=True)
