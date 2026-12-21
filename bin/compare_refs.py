#!/usr/bin/env python3
"""
Compare the SV calls of the same cohort on two references (e.g. GRCh38 vs T2T-CHM13).

Inputs are the consensus VCFs of each run (usually the HC ones). SVs are counted per reference:
  - sites by type and size
  - non-reference genotypes per sample (het / hom-alt), i.e. SVs per genome
  - number of carriers per site (17 carriers = every sample, usually a reference allele)
  - sites per chromosome
Optionally, --annot gives the annotation table of the first reference with the CHM13_ref column
(SVs whose ALT matches a GRCh38-vs-CHM13 difference in the chain). Its counts are then split into
CHM13_ref / other, and "first - CHM13_ref" is shown as the count expected on the second reference
if only those SVs disappeared.

Counts are restricted to chr1-22 and chrX by default (chrY and chrM differ between the assemblies).

Usage:
  compare_refs.py --a GRCh38=results/consensus/HLHS.hc_consensus_joint_sv.vcf.gz \\
                  --b CHM13=runs_chm13/results_chm13/consensus/HLHS_chm13.hc_consensus_joint_sv.vcf.gz \\
                  --annot results/annotation/HLHS.hc_consensus_joint_sv.sv_annotation.tsv.gz \\
                  --outdir ref_comparison
Writes <outdir>/ref_comparison.tsv (all counts, long format) and ref_comparison.{pdf,png}.
"""
import argparse
import gzip
import os
import re
from collections import Counter

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

TYPES = ["DEL", "INS", "DUP", "INV", "BND"]
SIZE_BINS = [50, 100, 300, 500, 1000, 5000, 10000, 100000, np.inf]
SIZE_LABELS = ["50-100", "100-300", "300-500", "500-1k", "1-5k", "5-10k", "10-100k", ">100k"]
COLORS = {"a": "#4393c3", "b": "#d6604d", "ref": "#b2abd2", "exp": "#878787"}


def read_vcf(path, chroms):
    opener = gzip.open if path.endswith(".gz") else open
    rows, gts, samples = [], [], None
    with opener(path, "rt") as f:
        for line in f:
            if line.startswith("##"):
                continue
            if line.startswith("#"):
                samples = line.rstrip("\n").split("\t")[9:]
                continue
            x = line.rstrip("\n").split("\t")
            c = x[0]
            if c not in chroms:
                continue
            info = dict(kv.split("=", 1) if "=" in kv else (kv, "") for kv in x[7].split(";"))
            t = info.get("SVTYPE", "NA")
            t = "DUP" if t.startswith("DUP") else t
            ln = info.get("SVLEN", "")
            ln = abs(float(ln.split(",")[0])) if ln not in ("", ".") else np.nan
            if np.isnan(ln) and "END" in info and t != "INS":
                ln = abs(int(info["END"]) - int(x[1]))
            rows.append((c, int(x[1]), x[2], t, ln))
            fmt = x[8].split(":")
            gi = fmt.index("GT") if "GT" in fmt else 0
            s = x[9:]
            g = []
            for v in s:
                gt = v.split(":")[gi].replace("|", "/")
                a = [z for z in gt.split("/") if z not in (".", "")]
                n = sum(z != "0" for z in a)
                g.append(0 if n == 0 else (2 if n == len(a) and len(a) > 1 else 1))
            gts.append(g)
    df = pd.DataFrame(rows, columns=["chrom", "pos", "id", "svtype", "svlen"])
    G = pd.DataFrame(gts, columns=samples, index=df.index).astype(np.int8)
    return df, G


def summarise(name, df, G):
    out = []
    add = lambda metric, key, val, sample="all": out.append((name, metric, sample, key, int(val)))
    add("sites", "total", len(df))
    for t, n in df["svtype"].value_counts().items():
        add("sites_by_type", t, n)
    sz = pd.cut(df["svlen"], SIZE_BINS, labels=SIZE_LABELS, right=False)
    for (t, b), n in df.assign(sz=sz).groupby(["svtype", "sz"], observed=True).size().items():
        add("sites_by_type_size", f"{t}|{b}", n)
    for c, n in df["chrom"].value_counts().items():
        add("sites_by_chrom", c, n)
    carriers = (G > 0).sum(axis=1)
    for k, n in carriers.value_counts().items():
        add("sites_by_carriers", str(k), n)
    for s in G.columns:
        for t in df["svtype"].unique():
            m = (df["svtype"] == t).to_numpy()
            add("het_per_sample", t, (G.loc[m, s] == 1).sum(), s)
            add("homalt_per_sample", t, (G.loc[m, s] == 2).sum(), s)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--a", required=True, help="name=consensus VCF of the first reference (e.g. GRCh38=...)")
    ap.add_argument("--b", required=True, help="name=consensus VCF of the second reference (e.g. CHM13=...)")
    ap.add_argument("--annot", help="annotation TSV of the first reference with the CHM13_ref column")
    ap.add_argument("--ref-col", default="CHM13_ref", help="column of --annot that flags reference-allele SVs")
    ap.add_argument("--chroms", default=",".join([f"chr{i}" for i in range(1, 23)] + ["chrX"]))
    ap.add_argument("--outdir", default="ref_comparison")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    chroms = set(a.chroms.split(","))
    (na, pa), (nb, pb) = a.a.split("=", 1), a.b.split("=", 1)

    A, GA = read_vcf(pa, chroms)
    B, GB = read_vcf(pb, chroms)
    common = [s for s in GA.columns if s in set(GB.columns)]
    if set(GA.columns) != set(GB.columns):
        print(f"WARNING: samples differ; using the {len(common)} in both "
              f"(only {na}: {sorted(set(GA.columns) - set(GB.columns))}, only {nb}: {sorted(set(GB.columns) - set(GA.columns))})")
    GA, GB = GA[common], GB[common]
    keepA, keepB = (GA > 0).any(axis=1).to_numpy(), (GB > 0).any(axis=1).to_numpy()
    A, GA = A[keepA].reset_index(drop=True), GA[keepA].reset_index(drop=True)
    B, GB = B[keepB].reset_index(drop=True), GB[keepB].reset_index(drop=True)

    rows = summarise(na, A, GA) + summarise(nb, B, GB)
    flag = None
    if a.annot:
        ann = pd.read_csv(a.annot, sep="\t", usecols=["id", a.ref_col], dtype={"id": str})
        v = ann.set_index("id")[a.ref_col]
        flag = A["id"].map(v).fillna(0)
        flag = flag.astype(str).str.lower().isin(["1", "true", "yes", "1.0"]).to_numpy()
        print(f"{na}: {flag.sum():,} of {len(A):,} SVs carry {a.ref_col} ({100 * flag.mean():.1f}%)")
        rows += summarise(f"{na} without {a.ref_col}", A[~flag].reset_index(drop=True), GA[~flag].reset_index(drop=True))
    tab = pd.DataFrame(rows, columns=["reference", "metric", "sample", "key", "n"])
    tab.to_csv(os.path.join(a.outdir, "ref_comparison.tsv"), sep="\t", index=False)

    # ---- printed summary ----
    def per_genome(G, df, m=None):
        G = G if m is None else G[m]
        return (G > 0).sum(axis=0)
    print(f"\n{'':28s}{na:>12s}{nb:>12s}" + (f"{na + ' - ref':>16s}" if flag is not None else ""))
    print(f"{'sites':28s}{len(A):12,d}{len(B):12,d}" + (f"{(~flag).sum():16,d}" if flag is not None else ""))
    for t in TYPES:
        ea = (A['svtype'] == t).sum(); eb = (B['svtype'] == t).sum()
        if ea + eb == 0:
            continue
        ex = f"{((A['svtype'] == t).to_numpy() & ~flag).sum():16,d}" if flag is not None else ""
        print(f"{'  ' + t:28s}{ea:12,d}{eb:12,d}{ex}")
    pa_, pb_ = per_genome(GA, A), per_genome(GB, B)
    ex = f"{per_genome(GA, A, ~flag).median():16,.0f}" if flag is not None else ""
    print(f"{'SVs per genome (median)':28s}{pa_.median():12,.0f}{pb_.median():12,.0f}{ex}")
    ha, hb = (GA == 2).sum(axis=0), (GB == 2).sum(axis=0)
    ex = f"{(GA[~flag] == 2).sum(axis=0).median():16,.0f}" if flag is not None else ""
    print(f"{'hom-alt per genome (median)':28s}{ha.median():12,.0f}{hb.median():12,.0f}{ex}")
    n = len(common)
    ca, cb = (GA > 0).sum(axis=1), (GB > 0).sum(axis=1)
    ex = f"{(ca[~flag] == n).sum():16,d}" if flag is not None else ""
    print(f"{'sites in all ' + str(n) + ' samples':28s}{(ca == n).sum():12,d}{(cb == n).sum():12,d}{ex}")

    # ---- figure ----
    fig, ax = plt.subplots(2, 3, figsize=(18, 10))
    # (a) sites by type
    ts = [t for t in TYPES if ((A.svtype == t).sum() + (B.svtype == t).sum()) > 0]
    x = np.arange(len(ts)); w = 0.38
    va = [(A.svtype == t).sum() for t in ts]; vb = [(B.svtype == t).sum() for t in ts]
    if flag is not None:
        vr = [((A.svtype == t).to_numpy() & flag).sum() for t in ts]
        ax[0, 0].bar(x - w / 2, np.array(va) - vr, w, color=COLORS["a"], label=f"{na}")
        ax[0, 0].bar(x - w / 2, vr, w, bottom=np.array(va) - vr, color=COLORS["ref"], label=f"{na}, {a.ref_col}")
    else:
        ax[0, 0].bar(x - w / 2, va, w, color=COLORS["a"], label=na)
    ax[0, 0].bar(x + w / 2, vb, w, color=COLORS["b"], label=nb)
    for i in range(len(ts)):
        ax[0, 0].text(x[i] - w / 2, va[i], f"{va[i]:,}", ha="center", va="bottom", fontsize=8)
        ax[0, 0].text(x[i] + w / 2, vb[i], f"{vb[i]:,}", ha="center", va="bottom", fontsize=8)
    ax[0, 0].set_xticks(x, ts); ax[0, 0].set_ylabel("SV sites"); ax[0, 0].set_title("Sites by type"); ax[0, 0].legend(frameon=False)

    # (b) SVs per genome, paired by sample
    ax_ = ax[0, 1]
    order = pa_.sort_values().index
    yy = np.arange(len(order))
    for i, s in enumerate(order):
        ax_.plot([pa_[s], pb_[s]], [i, i], color="#bbbbbb", lw=1, zorder=1)
    ax_.scatter(pa_[order], yy, color=COLORS["a"], label=na, zorder=2)
    ax_.scatter(pb_[order], yy, color=COLORS["b"], label=nb, zorder=2)
    if flag is not None:
        pe = per_genome(GA, A, ~flag)
        ax_.scatter(pe[order], yy, color=COLORS["exp"], marker="|", s=120, label=f"{na} without {a.ref_col}", zorder=2)
    ax_.set_yticks(yy, order, fontsize=8); ax_.set_xlabel("SVs per genome (non-ref genotypes)")
    ax_.set_title("SVs per genome"); ax_.legend(frameon=True, fontsize=8, loc="center")

    # (c) hom-alt vs het per genome
    ax_ = ax[0, 2]
    hetA, hetB = (GA == 1).sum(axis=0), (GB == 1).sum(axis=0)
    ax_.scatter(hetA, ha, color=COLORS["a"], label=na)
    ax_.scatter(hetB, hb, color=COLORS["b"], label=nb)
    for s in common:
        ax_.plot([hetA[s], hetB[s]], [ha[s], hb[s]], color="#dddddd", lw=0.8, zorder=0)
    ax_.set_xlabel("het SVs per genome"); ax_.set_ylabel("hom-alt SVs per genome")
    ax_.set_title("Genotypes per genome"); ax_.legend(frameon=False)

    # (d) carriers per site
    ax_ = ax[1, 0]
    k = np.arange(1, n + 1)
    ca_c = ca.value_counts().reindex(k, fill_value=0); cb_c = cb.value_counts().reindex(k, fill_value=0)
    ax_.bar(k - 0.2, ca_c, 0.4, color=COLORS["a"], label=na)
    ax_.bar(k + 0.2, cb_c, 0.4, color=COLORS["b"], label=nb)
    if flag is not None:
        ax_.step(k, ca[~flag].value_counts().reindex(k, fill_value=0), where="mid", color=COLORS["exp"], label=f"{na} without {a.ref_col}")
    ax_.set_xticks(k); ax_.set_xlabel("carriers in the cohort"); ax_.set_ylabel("SV sites")
    ax_.set_title("Sites by number of carriers"); ax_.legend(frameon=False)

    # (e) size distribution, DEL and INS
    ax_ = ax[1, 1]
    bins = np.logspace(np.log10(50), 6, 80)
    for t, ls in (("DEL", "-"), ("INS", "--")):
        for df, nm, col in ((A, na, COLORS["a"]), (B, nb, COLORS["b"])):
            v = df.loc[df.svtype == t, "svlen"].dropna()
            ax_.hist(v, bins=bins, histtype="step", color=col, ls=ls, lw=1.3, label=f"{nm} {t}")
    for xv, lab in ((300, "Alu"), (6000, "L1")):
        ax_.axvline(xv, color="#999999", lw=0.8, ls=":"); ax_.text(xv, ax_.get_ylim()[1] * 0.95, lab, fontsize=8, ha="center")
    ax_.set_xscale("log"); ax_.set_xlabel("SV length (bp)"); ax_.set_ylabel("SV sites")
    ax_.set_title("Size distribution"); ax_.legend(frameon=False, fontsize=8)

    # (f) sites per chromosome
    ax_ = ax[1, 2]
    chs = sorted(chroms, key=lambda c: (0, int(c[3:])) if c[3:].isdigit() else (1, c))
    xa = A.chrom.value_counts().reindex(chs, fill_value=0); xb = B.chrom.value_counts().reindex(chs, fill_value=0)
    xx = np.arange(len(chs))
    ax_.bar(xx - 0.2, xa, 0.4, color=COLORS["a"], label=na); ax_.bar(xx + 0.2, xb, 0.4, color=COLORS["b"], label=nb)
    ax_.set_xticks(xx, [c.replace("chr", "") for c in chs], fontsize=8)
    ax_.set_xlabel("chromosome"); ax_.set_ylabel("SV sites"); ax_.set_title("Sites per chromosome"); ax_.legend(frameon=False, loc="lower right")

    fig.suptitle(f"SV calls on {na} vs {nb} ({n} samples; {', '.join(['chr1-22', 'chrX'] if len(chroms) == 23 else sorted(chroms))})", fontsize=13)
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(a.outdir, f"ref_comparison.{ext}"), dpi=150)
    print(f"\nWrote {a.outdir}/ref_comparison.tsv, .pdf, .png")


if __name__ == "__main__":
    main()
