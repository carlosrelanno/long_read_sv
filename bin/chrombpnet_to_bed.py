#!/usr/bin/env python3
"""
ChromBPNet-prioritized variants -> BED files for the SV annotation (resource kind 'score').

Input: the all_sets table (one row per variant; for each model set <set>: <set>_prioritized and
<set>_most_active_logfc). For each set it writes <prefix>.<set>.bed.gz with the variants
prioritized in that set, and <prefix>.any.bed.gz with the variants prioritized in any set
(logFC = the prioritized set value of largest absolute value).

BED: chrom, start (0-based), end (start + ref length), logFC, variant_id
Usage: chrombpnet_to_bed.py all_sets.tsv.gz out_prefix [set1,set2,...]
"""
import csv
import gzip
import sys

src, prefix = sys.argv[1], sys.argv[2]
csv.field_size_limit(sys.maxsize)
opener = gzip.open if src.endswith(".gz") else open
with opener(src, "rt", newline="") as fh:
    rd = csv.reader(fh, delimiter="\t")
    header = next(rd)
    col = {h: i for i, h in enumerate(header)}
    sets = sys.argv[3].split(",") if len(sys.argv) > 3 else \
        [h[:-len("_prioritized")] for h in header if h.endswith("_prioritized") and f"{h[:-len('_prioritized')]}_most_active_logfc" in col]
    if not sets:
        raise SystemExit("no <set>_prioritized / <set>_most_active_logfc column pairs found")
    outs = {s: gzip.open(f"{prefix}.{s}.bed.gz", "wt") for s in sets}
    outs["any"] = gzip.open(f"{prefix}.any.bed.gz", "wt")
    n = {k: 0 for k in outs}
    bad = 0
    for row in rd:
        vid = row[col["variant_id"]]
        try:
            chrom, pos, ref, alt = vid.split(":")
            start = int(pos) - 1
        except ValueError:
            bad += 1
            continue
        end = start + max(1, len(ref))
        best = None
        for s in sets:
            if row[col[f"{s}_prioritized"]].strip().lower() not in ("true", "1"):
                continue
            try:
                v = float(row[col[f"{s}_most_active_logfc"]])
            except ValueError:
                continue
            outs[s].write(f"{chrom}\t{start}\t{end}\t{v:.4f}\t{vid}\n")
            n[s] += 1
            if best is None or abs(v) > abs(best):
                best = v
        if best is not None:
            outs["any"].write(f"{chrom}\t{start}\t{end}\t{best:.4f}\t{vid}\n")
            n["any"] += 1
    for o in outs.values():
        o.close()
print("prioritized variants written:", ", ".join(f"{k} {v:,}" for k, v in n.items()))
if bad:
    print(f"WARNING: {bad} rows with an unparseable variant_id", file=sys.stderr)
