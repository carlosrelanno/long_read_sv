#!/usr/bin/env python3
"""
Per sample: how many of its consensus SVs are called by 1, 2, 3 callers in that sample
(FORMAT/CS of <cohort>.consensus_joint_sv.vcf.gz). Writes a table and a stacked bar plot.

Usage: callers_per_sample.py consensus_joint_sv.vcf.gz out_prefix [--store-dir per_sample] [--hc-only]
  --store-dir  pipeline per-sample store: adds mean depth (mosdepth) under each sample name
  --hc-only    only SVs with SUPP >= 2 (the hc_consensus set)
"""
import argparse
import gzip
import re
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("vcf")
ap.add_argument("out_prefix")
ap.add_argument("--store-dir", default="")
ap.add_argument("--hc-only", action="store_true")
a = ap.parse_args()

counts, samples, n_callers = Counter(), [], 3
with gzip.open(a.vcf, "rt") as fh:
    for line in fh:
        if line.startswith("##consensus_callers="):
            n_callers = len(line.strip().split("=", 1)[1].split(","))
        if line.startswith("#CHROM"):
            samples = line.rstrip("\n").split("\t")[9:]
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if a.hc_only:
            m = re.search(r"(?:^|;)SUPP=(\d+)", f[7])
            if not m or int(m.group(1)) < 2:
                continue
        fmt = f[8].split(":")
        ci = fmt.index("CS")
        t = re.search(r"SVTYPE=([^;]+)", f[7]).group(1)
        for s, v in zip(samples, f[9:]):
            vals = v.split(":")
            cs = int(vals[ci]) if ci < len(vals) and vals[ci] not in (".", "") else 0
            if cs:
                counts[(s, cs, t)] += 1

df = pd.DataFrame([{"sample": s, "n_callers": k, "svtype": t, "n": n} for (s, k, t), n in counts.items()])
tab = df.groupby(["sample", "n_callers"])["n"].sum().unstack(fill_value=0) \
    .reindex(index=samples, columns=range(1, n_callers + 1), fill_value=0)
pct = 100 * tab.div(tab.sum(axis=1), axis=0)

depth = {}
if a.store_dir:
    for s in samples:
        f = Path(a.store_dir) / s / "qc" / f"{s}.mosdepth.summary.txt"
        if f.exists():
            m = pd.read_csv(f, sep="\t").set_index("chrom")
            if "total" in m.index:
                depth[s] = m.loc["total", "mean"]

out = tab.add_prefix("n_").join(pct.round(1).add_prefix("pct_"))
out.columns = [f"{c.split('_')[0]}_{c.split('_')[1]}_caller{'s' if c.split('_')[1] != '1' else ''}" for c in out.columns]
if depth:
    out.insert(0, "mean_depth", pd.Series(depth).round(1))
out.index.name = "sample"
out.to_csv(f"{a.out_prefix}.tsv", sep="\t")

colors = {1: "#c6dbef", 2: "#4f8fc8", 3: "#08306b"}
labels = [f"{s} ({depth[s]:.0f}x)" if s in depth else s for s in samples]
fig, ax = plt.subplots(figsize=(max(7, 0.55 * len(samples) + 2.5), 4.2))
bottom = [0.0] * len(samples)
for k in range(1, n_callers + 1):
    v = pct[k].fillna(0).tolist()
    ax.bar(range(len(samples)), v, bottom=bottom, width=0.75, color=colors.get(k, "#999"),
           label=f"{k} caller{'s' if k > 1 else ''}")
    for i, (b, x) in enumerate(zip(bottom, v)):
        if x >= 8:
            ax.text(i, b + x / 2, f"{x:.0f}", ha="center", va="center", fontsize=7, color="white" if k > 1 else "#333")
    bottom = [b + x for b, x in zip(bottom, v)]
ax.set_xticks(range(len(samples)), labels, rotation=45, ha="right", fontsize=8)
ax.set_ylim(0, 100)
ax.set_ylabel("% of the sample's SVs")
ax.set_title("Number of callers supporting each SV in the sample" + (" (HC consensus)" if a.hc_only else " (consensus)"))
ax.legend(frameon=False, fontsize=8, loc="upper left", bbox_to_anchor=(1.01, 1))
for sp in ("top", "right"):
    ax.spines[sp].set_visible(False)
fig.tight_layout()
fig.savefig(f"{a.out_prefix}.png", dpi=200)
fig.savefig(f"{a.out_prefix}.pdf")
print(out.to_string())
