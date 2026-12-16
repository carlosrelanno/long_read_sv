#!/usr/bin/env python3
"""Self-contained HTML report for the SV annotation (output of annotate_svs.py)."""
import argparse
import html
import json
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from make_report import CSS, TYPE_COLORS, TYPE_ORDER, fig_to_img, fmt, style  # noqa: E402

REGION_ORDER = ["coding_exon", "utr5", "utr3", "ncRNA_exon", "promoter", "intron", "intergenic"]
REGION_LABELS = {"coding_exon": "Coding exon", "utr5": "5′ UTR", "utr3": "3′ UTR", "ncRNA_exon": "ncRNA exon",
                 "promoter": "Promoter", "intron": "Intron", "intergenic": "Intergenic"}
REGION_COLORS = {"coding_exon": "#b2182b", "utr5": "#e66101", "utr3": "#fdb863", "ncRNA_exon": "#c2a5cf",
                 "promoter": "#5e3c99", "intron": "#92c5de", "intergenic": "#d9d9d9"}
AF_BINS = [("absent", None), ("< 0.1%", 0.001), ("0.1–1%", 0.01), ("1–5%", 0.05), ("≥ 5%", 1.01)]
AF_COLORS = ["#1a6e8c", "#5aa6c2", "#a9d2e2", "#e0c58a", "#c98a2b"]
EXTRA_CSS = """
table.sortable th{cursor:pointer}table.sortable th:hover{color:var(--accent)}
td.l{text-align:left;white-space:normal;max-width:260px;overflow-wrap:anywhere;word-break:break-word}
"""
SORT_JS = """
document.querySelectorAll('table.sortable').forEach(t=>{t.querySelectorAll('th').forEach((th,i)=>{let asc=true;
th.onclick=()=>{const rows=[...t.tBodies[0].rows];const num=r=>{const v=r.cells[i].dataset.v??r.cells[i].innerText;
const n=parseFloat(v.replace(/,/g,''));return isNaN(n)?v:n};rows.sort((a,b)=>{const x=num(a),y=num(b);
return (x>y?1:x<y?-1:0)*(asc?1:-1)});asc=!asc;rows.forEach(r=>t.tBodies[0].appendChild(r));}})});
"""


def plot_regions(sv):
    fig, axes = plt.subplots(1, 2, figsize=(11, 2.9), sharey=True)
    for a, (name, d) in zip(axes, (("All consensus SVs", sv), ("HC consensus SVs", sv[sv["hc"]]))):
        types = [t for t in TYPE_ORDER if (d["svtype"] == t).any()] + ["All"]
        left = np.zeros(len(types))
        for r in REGION_ORDER:
            v = np.array([((d["svtype"] == t) if t != "All" else np.ones(len(d), bool)).__and__(d["region"] == r).sum() /
                          max(1, ((d["svtype"] == t).sum() if t != "All" else len(d))) for t in types])
            a.barh(types, v, left=left, color=REGION_COLORS[r], label=REGION_LABELS[r], height=0.65)
            left += v
        a.set_xlim(0, 1)
        a.set_xlabel("Fraction of SVs")
        a.set_title(f"{name} (n = {len(d):,})")
        a.invert_yaxis()
        style(a, "x")
    axes[1].legend(frameon=False, bbox_to_anchor=(1.01, 1), loc="upper left", fontsize=8)
    fig.tight_layout()
    return fig_to_img(fig, "Genomic region by SV type")


def plot_enrichment(enr, set_name, kind, title):
    d = enr[(enr["set"] == set_name) & (enr["kind"] == kind)].copy()
    if d.empty:
        return ""
    feats = list(dict.fromkeys(d["feature"]))
    types = [t for t in ["all types"] + TYPE_ORDER if t in set(d["svtype"])]
    fig, ax = plt.subplots(figsize=(7.5, 0.34 * len(feats) + 1.3))
    off = np.linspace(-0.3, 0.3, len(types))
    for k, t in enumerate(types):
        dt = d[d["svtype"] == t].set_index("feature").reindex(feats)
        y = np.arange(len(feats)) + off[k]
        r = np.log2(dt["observed"] / dt["expected"])
        lo = np.log2(dt["observed"] / dt["expected_hi"])
        hi = np.log2(dt["observed"] / dt["expected_lo"])
        ok = np.isfinite(r)
        ax.errorbar(r[ok], y[ok], xerr=[(r - lo)[ok].clip(lower=0), (hi - r)[ok].clip(lower=0)], fmt="o", ms=4,
                    lw=1, capsize=0, color="#333" if t == "all types" else TYPE_COLORS[t], label=t)
    ax.axvline(0, color="#999", lw=0.8)
    ax.set_yticks(range(len(feats)), [REGION_LABELS.get(f, f) for f in feats])
    ax.invert_yaxis()
    ax.set_xlabel("log2(observed / expected)   (bars: range over random placements)")
    ax.set_title(title)
    style(ax, "x")
    ax.legend(frameon=False, bbox_to_anchor=(1.01, 1), loc="upper left", fontsize=8)
    fig.tight_layout()
    return fig_to_img(fig, title)


def plot_sample_regions(sc, samples, flags):
    d = sc[sc["set"] == "hc_consensus"]
    if d.empty:
        return ""
    tab = d.pivot_table(index="sample", columns="region", values="n", aggfunc="sum", fill_value=0).reindex(samples).fillna(0)
    size = (11, max(2.6, 0.3 * len(samples) + 1.2))
    if flags:
        fig, axes = plt.subplots(1, 2, figsize=size, sharey=True, gridspec_kw={"width_ratios": [3, 1]})
    else:
        fig, ax = plt.subplots(figsize=(8.5, size[1]))
        axes = [ax]
    left = np.zeros(len(samples))
    for r in REGION_ORDER:
        if r in tab:
            axes[0].barh(samples, tab[r], left=left, color=REGION_COLORS[r], label=REGION_LABELS[r], height=0.7)
            left += tab[r].values
    axes[0].set_xlabel("HC SVs per sample")
    axes[0].set_title("HC SVs per sample by genomic region")
    axes[0].invert_yaxis()
    axes[0].legend(frameon=False, ncol=7, fontsize=7.5, loc="upper center", bbox_to_anchor=(0.5, -0.32))
    if flags:
        cand = d[d["candidate"]].groupby("sample")["n"].sum().reindex(samples).fillna(0)
        axes[1].barh(samples, cand, color="#b2182b", height=0.7)
        axes[1].set_xlabel("Candidate SVs")
        axes[1].set_title("Candidates per sample")
    for a in axes:
        style(a, "x")
    fig.tight_layout()
    return fig_to_img(fig, "HC SVs per sample by region")


def af_bars(ax, d, col, types, title):
    """Stacked fraction of SVs per type by allele-frequency bin of column col."""
    left = np.zeros(len(types))
    for (lab, hi), color in zip(AF_BINS, AF_COLORS):
        prev = [b for b in AF_BINS if b[1] is not None and b[1] < (hi or 0)]
        lo = max((b[1] for b in prev), default=0)
        v = []
        for t in types:
            x = d.loc[d["svtype"] == t, col]
            m = x.isna() if hi is None else (x >= lo) & (x < hi)
            v.append(m.mean() if len(x) else 0)
        ax.barh(types, v, left=left, color=color, label=lab, height=0.65)
        left += np.array(v)
    ax.set_xlim(0, 1)
    ax.legend(frameon=False, fontsize=7.5, ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.25))
    ax.set_title(title)
    ax.set_xlabel("Fraction of SVs")
    ax.invert_yaxis()
    style(ax, "x")


def plot_rarity(sv, freqs):
    d = sv[sv["hc"]]
    af_panels = ([("benign_sv_afmax", "Benign SV max AF (AnnotSV)")] if "benign_sv_afmax" in d else []) + \
        [(f"{n}_af", f"{n} AF") for n in freqs]
    if not af_panels and "acmg_class" not in d:
        return ""
    n = len(af_panels) + 2
    fig, axes = plt.subplots(1, n, figsize=(4 * n, 2.9))
    types = [t for t in TYPE_ORDER if (d["svtype"] == t).any()]
    for ax, (col, title) in zip(axes, af_panels):
        af_bars(ax, d, col, types, title + " (HC)")
    # cohort carriers
    a = axes[len(af_panels)]
    nc = d["n_carriers"].clip(upper=10)
    bins = np.arange(0.5, 11.5, 1)
    for t in types:
        a.hist(nc[d["svtype"] == t], bins=bins, histtype="step", lw=1.6, color=TYPE_COLORS[t], label=t)
    a.set_xticks(range(1, 11), [str(i) for i in range(1, 10)] + ["≥10"])
    a.set_xlabel("Carriers in the cohort")
    a.set_ylabel("HC SVs")
    a.set_title("Cohort frequency (HC)")
    a.legend(frameon=False, fontsize=8)
    style(a)
    # ACMG
    a = axes[-1]
    if "acmg_class" in d:
        cls = ["1", "2", "3", "4", "5"]
        bottom = np.zeros(len(cls))
        for t in types:
            v = np.array([((d["svtype"] == t) & (d["acmg_class"].astype(str) == c)).sum() for c in cls])
            a.bar(cls, v, bottom=bottom, color=TYPE_COLORS[t], label=t, width=0.65)
            bottom += v
        a.set_yscale("symlog")
        a.set_xlabel("AnnotSV ACMG class (1 benign … 5 pathogenic)")
        a.set_ylabel("HC SVs")
    a.set_title("ACMG class (HC)")
    style(a)
    fig.tight_layout()
    return fig_to_img(fig, "Rarity and ACMG class")


def plot_masks(sv, masks):
    """Per mask set: % of HC SVs overlapping and with >=50% of their length covered, by SV type."""
    d = sv[sv["hc"]]
    types = [t for t in TYPE_ORDER if (d["svtype"] == t).any()] + ["All"]
    ncol = min(4, len(masks))
    nrow = (len(masks) + ncol - 1) // ncol
    fig, axes = plt.subplots(nrow, ncol, figsize=(3.4 * ncol + 1.6, 2.9 * nrow), squeeze=False)
    for ax in axes.flat[len(masks):]:
        ax.axis("off")
    for ax, n in zip(axes.flat, masks):
        x = np.arange(len(types))
        anyv, half = [], []
        for t in types:
            m = np.ones(len(d), bool) if t == "All" else (d["svtype"] == t).values
            anyv.append(100 * (d.loc[m, f"{n}_n"] > 0).mean() if m.any() else 0)
            half.append(100 * (d.loc[m, f"{n}_frac"] >= 0.5).mean() if m.any() else 0)
        ax.bar(x - 0.19, anyv, 0.38, color="#9ecae1", label="overlap ≥1 bp")
        ax.bar(x + 0.19, half, 0.38, color="#2171b5", label="≥50% of the SV covered")
        ax.set_xticks(x, types)
        ax.set_ylim(0, 100)
        ax.set_ylabel("% of HC SVs")
        ax.set_title("hg38-problematic (any)" if n == "hg38_problem" else n)
        style(ax)
    axes[0][ncol - 1].legend(frameon=False, fontsize=8, bbox_to_anchor=(1.01, 1), loc="upper left")
    fig.tight_layout()
    return fig_to_img(fig, "Repeats and problematic regions")


def plot_labels(sv, name, col=None, what="label", xlabel="HC SVs overlapping ≥1 element"):
    col = col or f"{name}_labels"
    d = sv[sv["hc"] & (sv[col].fillna("") != "")]
    if d.empty:
        return ""
    lab = d[col].str.split(",").explode()
    lab = lab[lab != "..."]
    top = lab.value_counts().head(25)
    fig, ax = plt.subplots(figsize=(7, 0.28 * len(top) + 1.1))
    ax.barh(top.index[::-1], top.values[::-1], color="#1a6e8c", height=0.7)
    ax.set_xlabel(xlabel)
    ax.set_title(f"{name}: HC SVs per {what} (top {len(top)})")
    style(ax, "x")
    fig.tight_layout()
    return fig_to_img(fig, f"{name} labels")


def html_table(df, cols, cls="sortable"):
    out = [f'<div style="overflow-x:auto"><table class="{cls}"><thead><tr>'] + [f"<th>{html.escape(h)}</th>" for _, h, _ in cols] + ["</tr></thead><tbody>"]
    for _, r in df.iterrows():
        cells = []
        for c, _, k in cols:
            v = r.get(c, "")
            if k == "list":
                txt = html.escape(str(v).replace(",", ", ")) if isinstance(v, str) and v else "–"
                if len(txt) > 140:
                    txt = txt[:140] + "…"
                cells.append(f'<td class="l">{txt}</td>')
            else:
                txt = ("–" if pd.isna(v) else f"{v:.2g}") if k == "af" else fmt(v, k)
                cells.append(f'<td data-v="{"" if pd.isna(v) else v}">{txt}</td>')
        out.append("<tr>" + "".join(cells) + "</tr>")
    out.append("</tbody></table></div>")
    return "".join(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--annotation", required=True)
    ap.add_argument("--tables", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--max-candidates", type=int, default=500)
    ap.add_argument("--gene-list-tables", default="",
                    help="comma-separated gene lists that get an SV table (default: lists whose name starts with CHD)")
    a = ap.parse_args()

    tdir = Path(a.tables)
    summ = json.loads((tdir / "annot_summary.json").read_text())
    sv = pd.read_csv(a.annotation, sep="\t", dtype=str, keep_default_na=False)
    num = ["pos", "end", "size", "supp", "n_carriers", "n_carriers_hc", "cohort_af", "nearest_gene_dist",
           "benign_sv_afmax", "annotsv_score"] + [c for c in sv.columns if c.endswith(("_n", "_frac", "_max_logfc", "_af", "_n_match")) or "_af_" in c]
    for c in num:
        if c in sv:
            sv[c] = pd.to_numeric(sv[c], errors="coerce")
    for c in ("hc", "rare", "candidate"):
        sv[c] = sv[c] == "True" if c in sv else False
    enr = pd.read_csv(tdir / "annot_enrichment.tsv", sep="\t")
    sc = pd.read_csv(tdir / "annot_sample_counts.tsv", sep="\t")
    uf = tdir / "annot_gene_list_unmatched.tsv"
    unmatched = pd.read_csv(uf, sep="\t") if uf.exists() else pd.DataFrame(columns=["gene_list", "gene", "problem"])
    samples = summ["samples"]
    extras, links, glists = summ["extra_regions"], summ["links"], summ["gene_lists"]
    masks = summ.get("masks", [])
    table_lists = [x for x in a.gene_list_tables.split(",") if x] or \
        [x for x in summ.get("gene_lists", []) if x.upper().startswith("CHD")]
    scores = summ.get("scores", [])
    freqs = summ.get("sv_freq", [])
    p = summ["params"]
    flags = summ.get("flags", False)

    h = [f"<!doctype html><html lang='en'><head><meta charset='utf-8'><meta name='viewport' content='width=device-width,initial-scale=1'>"
         f"<title>SV annotation report</title><style>{CSS}{EXTRA_CSS}</style></head><body><main>",
         f"<h1>SV annotation report — {html.escape(summ['cohort'])}</h1>",
         f"<p class='sub'>{len(samples)} samples · generated {datetime.now():%Y-%m-%d %H:%M}</p>",
         "<nav><a href='#regions'>Genomic regions</a>" + ("<a href='#masks'>Repeats</a>" if masks else "") + "".join(f"<a href='#refdiff_{html.escape(r)}'>{html.escape(r)} allele</a>" for r in summ.get("ref_diffs", [])) + "".join(f"<a href='#pseudo_{html.escape(n)}'>Pseudo-reads</a>" for n in summ.get("pseudo", [])) + "<a href='#enrichment'>Enrichment</a><a href='#samples'>Per sample</a>"
         "<a href='#rarity'>Rarity</a><a href='#genes'>Genes</a>" + ("<a href='#genelists'>Gene lists</a>" if glists else "") + "" + ("<a href='#candidates'>Candidates</a>" if flags else "") +
         "<a href='#methods'>Methods</a></nav>"]
    cards = [("Consensus SVs", summ["n_svs"]), ("HC SVs", summ["n_hc"])]
    if "hg38_problem_n" in sv:
        cards.append(("HC SVs in hg38-problematic regions", int((sv["hc"] & (sv["hg38_problem_n"] > 0)).sum())))
    for n in summ.get("pseudo", []):
        if f"{n}_category" in sv:
            cards.append(("HC SVs with the CHM13 allele (pseudo-reads)", int((sv["hc"] & (sv[f"{n}_category"] == "chm13_has_alt")).sum())))
    for r in summ.get("ref_diffs", []):
        if f"{r}_ref" in sv:
            cards.append((f"HC SVs carrying the {r} allele", int((sv["hc"] & sv[f"{r}_ref"].astype(str).isin(["True", "true", "1"])).sum())))
    if flags:
        cards += [("Rare HC SVs", summ["n_rare_hc"]), ("Candidate SVs", summ["n_candidates"])]
    h.append("<div class='cards'>" + "".join(f"<div class='card'><div class='v'>{v:,}</div><div class='l'>{l}</div></div>" for l, v in cards) + "</div>")

    # --- regions
    h.append("<h2 id='regions'>Genomic regions</h2>")
    h.append(f"<p class='note'>Each SV gets its most severe region over GENCODE Ensembl-canonical transcripts "
             f"(coding exon &gt; 5′ UTR &gt; 3′ UTR &gt; ncRNA exon &gt; promoter &gt; intron &gt; intergenic). "
             f"Promoter = TSS −{p['promoter_up']:,} to +{p['promoter_down']:,} bp. Insertions are a point at POS; other types span POS–END.</p>")
    h.append(plot_regions(sv))
    tab = sv.groupby(["svtype", "region"]).size().unstack(fill_value=0).reindex(columns=REGION_ORDER, fill_value=0)
    tab_hc = sv[sv["hc"]].groupby(["svtype", "region"]).size().unstack(fill_value=0).reindex(columns=REGION_ORDER, fill_value=0)
    rows = []
    for name, t in (("All", tab), ("HC", tab_hc)):
        for st in [x for x in TYPE_ORDER if x in t.index]:
            rows.append({"set": name, "svtype": st, **t.loc[st].to_dict(), "total": int(t.loc[st].sum())})
    rt = pd.DataFrame(rows)
    h.append(html_table(rt, [("set", "Set", "str"), ("svtype", "Type", "str")] +
                        [(r, REGION_LABELS[r], "int") for r in REGION_ORDER] + [("total", "Total", "int")], cls=""))
    if "ccre_n" in sv:
        h.append("<h3>ENCODE cCREs</h3>")
        cc = []
        for name, d in (("All", sv), ("HC", sv[sv["hc"]])):
            row = {"set": name, "n": len(d), "any": int((d["ccre_n"] > 0).sum())}
            for cl in sorted(set(",".join(sv["ccre_classes"]).split(",")) - {""}):
                row[cl] = int(d["ccre_classes"].str.split(",").apply(lambda x: cl in x).sum())
            cc.append(row)
        cc = pd.DataFrame(cc)
        h.append(html_table(cc, [("set", "Set", "str"), ("n", "SVs", "int"), ("any", "Any cCRE", "int")] +
                            [(c, c, "int") for c in cc.columns if c not in ("set", "n", "any")], cls=""))
    for n in extras:
        h.append(f"<h3>{html.escape(n)}</h3>")
        hc = sv[sv["hc"]]
        h.append(f"<p class='note'>{int((sv[f'{n}_n'] > 0).sum()):,} SVs ({int((hc[f'{n}_n'] > 0).sum()):,} HC) overlap ≥1 element.</p>")
        h.append(plot_labels(sv, n))

    for n in links:
        hc = sv[sv["hc"]]
        h.append(f"<h3>{html.escape(n)} (element–gene links)</h3>")
        h.append(f"<p class='note'>{int((sv[f'{n}_genes'] != '').sum()):,} SVs ({int((hc[f'{n}_genes'] != '').sum()):,} HC) "
                 f"overlap ≥1 linked element. Target gene and cell type of each link are in "
                 f"<code>{html.escape(n)}_gene_celltypes</code> (gene@celltype) of the annotation table.</p>")
        if f"{n}_celltypes" in sv:
            h.append(plot_labels(sv, n, f"{n}_celltypes", "cell type", "HC SVs overlapping ≥1 linked element"))
        h.append(plot_labels(sv, n, f"{n}_genes", "target gene", "HC SVs overlapping ≥1 linked element"))

    for n in scores:
        hc = sv[sv["hc"]]
        h.append(f"<h3>{html.escape(n)} (scored variants)</h3>")
        h.append(f"<p class='note'>{int((sv[f'{n}_n'] > 0).sum()):,} SVs ({int((hc[f'{n}_n'] > 0).sum()):,} HC) contain "
                 f"≥1 variant of this set. <code>{html.escape(n)}_n</code>: distinct variants inside the SV "
                 f"(insertions: at the insertion point); <code>{html.escape(n)}_max_logfc</code>: score of largest "
                 f"absolute value, sign kept.</p>")
        d = hc[hc[f"{n}_n"] > 0].copy()
        if len(d):
            fig, axes = plt.subplots(1, 2, figsize=(11, 2.8))
            axes[0].hist(d[f"{n}_n"].clip(upper=20), bins=np.arange(0.5, 21.5, 1), color="#1a6e8c")
            axes[0].set_xticks([1, 5, 10, 15, 20], ["1", "5", "10", "15", "≥20"])
            axes[0].set_xlabel("Scored variants inside the SV")
            axes[0].set_ylabel("HC SVs")
            axes[1].hist(d[f"{n}_max_logfc"].dropna(), bins=40, color="#1a6e8c")
            axes[1].axvline(0, color="#999", lw=0.8)
            axes[1].set_xlabel("Max |logFC| variant (signed)")
            axes[1].set_ylabel("HC SVs")
            for ax in axes:
                style(ax)
            fig.suptitle(f"{n}: HC SVs with ≥1 scored variant", fontsize=10)
            fig.tight_layout()
            h.append(fig_to_img(fig, f"{n} scores"))
            d["_a"] = d[f"{n}_max_logfc"].abs()
            d = d.sort_values("_a", ascending=False).head(100)
            cols = [("id", "SV", "str"), ("chrom", "Chrom", "str"), ("pos", "Pos", "int"), ("svtype", "Type", "str"),
                    ("size", "Size", "int"), (f"{n}_n", "Variants", "int"), (f"{n}_max_logfc", "Max logFC", "f3"),
                    ("region", "Region", "str"), ("genes", "Genes", "list"), ("nearest_gene", "Nearest gene", "str")]
            cols += [(f"{x}_genes", x, "list") for x in links]
            if "hg38_problem_labels" in d:
                cols.append(("hg38_problem_labels", "hg38-problematic", "list"))
            cols += [("n_carriers", "Carriers", "int"), ("carriers", "Samples", "list")]
            h.append(f"<p class='note'>HC SVs with the largest |logFC| variant (top {len(d)}).</p>")
            h.append(html_table(d, cols))

    # --- repeats and problematic regions
    if masks:
        h.append("<h2 id='masks'>Repeats and problematic regions</h2>")
        h.append("<p class='note'>Overlap of each SV (POS–END; insertions: the insertion point) with repeat and "
                 "problematic-region annotations. ‘Covered’ is the fraction of the SV length inside these regions. "
                 "SVs in segmental duplications, satellites, low-mappability or blacklisted regions are more likely "
                 "to be artefacts or to have imprecise breakpoints and genotypes.</p>")
        if summ.get("problem_masks"):
            h.append("<p class='note'><b>hg38-problematic</b> = overlap with any of: " + ", ".join(summ["problem_masks"]) +
                     ". Blacklist: ENCODE exclusion lists (Boyle v2 + unified ENCFF356LFX). GIAB_FalseDup: GRCh38 falsely "
                     "duplicated and collapsed regions revealed by T2T-CHM13 (GIAB stratifications). hg38_unique: hg38 "
                     "sequence without a 1:1 alignment to T2T-CHM13v2.0 (≥1 kb, from the official liftover chain). "
                     "AssemblyGap: N-gaps of the reference and their flanks. Calls here are often reference artefacts; "
                     "check them against CHM13 before interpreting them.</p>")
        h.append(plot_masks(sv, masks))
        rows = []
        types = [x for x in TYPE_ORDER if (sv["svtype"] == x).any()] + ["All"]
        for n in masks:
            for name, d in (("All", sv), ("HC", sv[sv["hc"]])):
                row = {"mask": "hg38-problematic (any)" if n == "hg38_problem" else n, "set": name}
                for t in types:
                    m = np.ones(len(d), bool) if t == "All" else (d["svtype"] == t).values
                    row[t] = (f"{100 * (d.loc[m, f'{n}_n'] > 0).mean():.1f} / {100 * (d.loc[m, f'{n}_frac'] >= 0.5).mean():.1f}"
                              if m.any() else "–")
                rows.append(row)
        mt = pd.DataFrame(rows)
        h.append("<p class='note'>% of SVs overlapping ≥1 bp / % with ≥50% of their length covered.</p>")
        h.append(html_table(mt, [("mask", "Region set", "str"), ("set", "Set", "str")] + [(t, t, "str") for t in types], cls=""))
        for n in masks:
            h.append(plot_labels(sv, n))

    # --- reference differences (e.g. hg38 vs T2T-CHM13)
    for r in summ.get("ref_diffs", []):
        if f"{r}_ref" not in sv:
            continue
        sv[f"{r}_ref"] = sv[f"{r}_ref"].astype(str).isin(["True", "true", "1"])
        h.append(f"<h2 id='refdiff_{html.escape(r)}'>SVs carrying the {html.escape(r)} reference allele</h2>")
        h.append(f"<p class='note'>Insertions and deletions of ≥ 50 bp between hg38 and {html.escape(r)} were taken from the "
                 f"official T2T liftover chain (gaps inside each chain and between consecutive chains). An SV matches one when it "
                 f"has the same type (INS/DUP interchangeable; a DEL in the sample = sequence present only in hg38) and position "
                 f"and size (DEL ≥ {int(100 * p.get('freq_overlap', 0.5))} % reciprocal overlap; INS within "
                 f"{p.get('freq_refdist', 500)} bp and ≥ {int(100 * p.get('freq_pctsize', 0.5))} % size similarity). "
                 f"Such a sample carries the {html.escape(r)} allele: hg38 has the minor allele or an error there, so the call "
                 f"is rarely a candidate. Column <code>{html.escape(r)}_ref</code>, flag <code>{html.escape(r.upper())}_REF</code> in the VCFs.</p>")
        rows = []
        for t in [x for x in TYPE_ORDER if (sv["svtype"] == x).any()] + ["All"]:
            for name, d in (("All", sv), ("HC", sv[sv["hc"]])):
                d = d if t == "All" else d[d["svtype"] == t]
                m = d[f"{r}_ref"]
                rows.append({"type": t, "set": name, "n": len(d), "n_ref": int(m.sum()),
                             "pct": 100 * m.mean() if len(d) else np.nan,
                             "car_ref": d.loc[m, "n_carriers"].median() if m.any() else np.nan,
                             "car_other": d.loc[~m, "n_carriers"].median() if (~m).any() else np.nan})
        h.append(html_table(pd.DataFrame(rows), [("type", "Type", "str"), ("set", "Set", "str"), ("n", "SVs", "int"),
                                                 ("n_ref", f"Match {r} allele", "int"), ("pct", "%", "pct"),
                                                 ("car_ref", "Median carriers (match)", "f1"),
                                                 ("car_other", "Median carriers (no match)", "f1")], cls=""))

    # --- pseudo-read categories vs the other assembly (sv_pseudoreads.py)
    PCATS = [("chm13_has_alt", "CHM13 has the SV allele"), ("chm13_diff_allele", "CHM13 has a different-length allele"),
             ("both_supported", "Both alleles in CHM13"), ("novel_vs_both", "Novel vs hg38 and CHM13"),
             ("maps_elsewhere", "Maps elsewhere"), ("unresolved", "Unresolved")]
    for n in summ.get("pseudo", []):
        c = f"{n}_category"
        if c not in sv:
            continue
        cat = sv[c].fillna("").astype(str)
        ev = sv[cat != ""]
        h.append(f"<h2 id='pseudo_{html.escape(n)}'>Pseudo-read alignment to T2T-CHM13</h2>")
        h.append(f"<p class='note'>Each SV was rebuilt as pseudo-reads (10 kb of hg38 flank + the alternative allele + 10 kb of flank, "
                 f"and the same for the reference allele) and aligned to T2T-CHM13v2.0 with minimap2 "
                 f"(<code>sv_pseudoreads.py</code>, long_read_GRCh38_vs_CHM13). <b>CHM13 has the SV allele</b> means the sample carries "
                 f"the CHM13 reference allele, i.e. hg38 has the minor allele or an error at that site. "
                 f"{len(ev):,} of {len(sv):,} SVs have a category ({int(ev['hc'].sum()):,} HC); the rest were not in the VCF used "
                 f"or could not be built (&gt; 100 kb, symbolic insertions without sequence). Column <code>{html.escape(c)}</code>, "
                 f"INFO <code>{html.escape(n.upper())}</code>.</p>")
        rows = []
        for t in [x for x in TYPE_ORDER if (ev["svtype"] == x).any()] + ["All"]:
            d = ev if t == "All" else ev[ev["svtype"] == t]
            vc = d[c].value_counts(normalize=True) * 100
            rows.append({"type": t, "n": len(d), **{k: vc.get(k, 0.0) for k, _ in PCATS}})
        h.append(html_table(pd.DataFrame(rows), [("type", "Type", "str"), ("n", "SVs", "int")] +
                            [(k, lab + " (%)", "f1") for k, lab in PCATS], cls=""))
        for r in summ.get("ref_diffs", []):
            if f"{r}_ref" not in ev:
                continue
            flag = ev[f"{r}_ref"].astype(str).isin(["True", "true", "1"])
            truth = ev[c] == "chm13_has_alt"
            tp, fp, fn = int((flag & truth).sum()), int((flag & ~truth).sum()), int((~flag & truth).sum())
            ct = pd.crosstab(flag.map({True: f"{r}_ref (chain)", False: f"not {r}_ref"}), ev[c])
            ct = ct.reindex(columns=[k for k, _ in PCATS if k in ct.columns])
            ct.insert(0, "flag", ct.index)
            h.append(f"<p class='note'>Agreement with the chain-based flag <code>{html.escape(r)}_ref</code> "
                     f"(truth = CHM13 has the SV allele): precision {tp / max(tp + fp, 1):.2f}, recall {tp / max(tp + fn, 1):.2f}; "
                     f"{100 * (flag & (ev[c] == 'chm13_diff_allele')).sum() / max(fp, 1):.0f}% of the {fp:,} chain-only calls are sites "
                     f"where CHM13 carries an allele of a different length.</p>")
            h.append(html_table(ct.reset_index(drop=True), [("flag", "", "str")] + [(k, lab, "int") for k, lab in PCATS
                                                                                   if k in ct.columns], cls=""))

    # --- enrichment
    h.append("<h2 id='enrichment'>Enrichment</h2>")
    h.append(f"<p class='note'>Observed fraction of SVs overlapping each feature, relative to the same SVs placed at random "
             f"on the same chromosome with the same size ({p['n_shuffle']} placements; assembly gaps avoided). "
             f"Points: log2(observed / mean expected). Depletion in exons is expected under purifying selection; "
             f"repeats and mappability shape the background, so read ratios as descriptive.</p>")
    h.append(plot_enrichment(enr, "hc", "region", "HC SVs: most severe region"))
    h.append(plot_enrichment(enr, "hc", "overlap", "HC SVs: overlap with features"))
    h.append(plot_enrichment(enr, "all", "overlap", "All consensus SVs: overlap with features"))

    # --- per sample
    h.append("<h2 id='samples'>Per sample</h2>")
    h.append(plot_sample_regions(sc, samples, flags))
    d = sc[sc["set"] == "hc_consensus"]
    ps = d.pivot_table(index="sample", columns="region", values="n", aggfunc="sum", fill_value=0).reindex(samples).fillna(0)
    ps["total"] = ps.sum(axis=1)
    if flags:
        ps["candidates"] = d[d["candidate"]].groupby("sample")["n"].sum().reindex(samples).fillna(0)
    ps = ps.reset_index()
    h.append(html_table(ps, [("sample", "Sample", "str")] + [(r, REGION_LABELS[r], "int") for r in REGION_ORDER if r in ps] +
                        [("total", "HC SVs", "int")] + ([("candidates", "Candidates", "int")] if flags else [])))

    # --- rarity
    h.append("<h2 id='rarity'>Rarity and clinical classification</h2>")
    h.append("<p class='note'><b>Benign SV max AF</b> (AnnotSV): highest allele frequency among benign SVs of the same "
             "type that fully overlap the SV, from gnomAD-SV r4 (short reads), CMRI, PacBio-CoLoRS and HPRC (long reads), "
             "DGV, 1000 Genomes and others. These catalogues keep only common SVs (AF ≥ 1–5 %), so ‘absent’ means "
             "no common benign SV, not frequency 0."
             + ("".join(f" <b>{html.escape(n)} AF</b>: allele frequency of the matching SV in that population catalogue "
                        f"(all frequencies; DEL/DUP/INV ≥ {int(100 * p.get('freq_overlap', 0.5))} % reciprocal overlap, "
                        f"INS within {p.get('freq_refdist', 500)} bp and ≥ {int(100 * p.get('freq_pctsize', 0.5))} % size "
                        f"similarity); ‘absent’ = not seen there." for n in freqs))
             + "</p>")
    if flags:
        h.append(f"<p class='note'>Rare: ≤ {p['max_carriers']} carriers in the cohort, and benign-SV AF and population AF "
                 f"&lt; {p['rare_af']} (or absent).</p>")
    h.append(plot_rarity(sv, freqs) or "<p class='note'>AnnotSV was not run: no allele frequency or ACMG annotation.</p>")
    for n, pops in summ.get("sv_freq_pops", {}).items():
        pcs = [f"{n}_af_{x}" for x in pops if f"{n}_af_{x}" in sv]
        if not pcs:
            continue
        hc = sv[sv["hc"] & sv[f"{n}_af"].notna()]
        thr = p["rare_af"]
        pmax = hc[pcs].max(axis=1)
        rows = [{"pop": x, "n": int((hc[c] >= thr).sum()), "pct": 100 * (hc[c] >= thr).mean() if len(hc) else np.nan,
                 "med": hc[c].median()} for x, c in zip(pops, pcs)]
        h.append(f"<h3>{html.escape(n)}: allele frequency by ancestry</h3>")
        h.append(f"<p class='note'>{len(hc):,} HC SVs match an SV in {html.escape(n)}; the columns <code>{html.escape(n)}_af_&lt;pop&gt;</code> "
                 f"give the frequency of that same SV in each genetic ancestry group. "
                 f"<b>{int(((hc[f'{n}_af'] < thr) & (pmax >= thr)).sum()):,}</b> of them have AF &lt; {thr} overall but ≥ {thr} "
                 f"in at least one group: rare overall, common in some ancestries.</p>")
        h.append(html_table(pd.DataFrame(rows), [("pop", "Group", "str"), ("n", f"HC SVs with AF ≥ {thr}", "int"),
                                                 ("pct", "% of matched", "pct"), ("med", "Median AF", "af")]))
    if "acmg_class" in sv:
        ac = sv[sv["hc"] & sv["acmg_class"].isin(["4", "5"])].copy()
        h.append(f"<h3>HC SVs with AnnotSV ACMG class 4–5 ({len(ac):,})</h3>")
        if len(ac):
            ac = ac.sort_values(["acmg_class", "n_carriers"], ascending=[False, True])
            cols = [("id", "SV", "str"), ("chrom", "Chrom", "str"), ("pos", "Pos", "int"), ("svtype", "Type", "str"),
                    ("size", "Size", "int"), ("supp", "Callers", "int"), ("acmg_class", "ACMG", "str"),
                    ("region", "Region", "str"), ("genes", "Genes", "list")]
            for c, lab in (("omim_morbid_genes", "OMIM morbid"), ("clingen_hi", "ClinGen HI"), ("clingen_ts", "ClinGen TS")):
                if c in ac:
                    cols.append((c, lab, "list"))
            if "benign_sv_afmax" in ac:
                cols.append(("benign_sv_afmax", "Benign SV AF", "af"))
            cols += [(f"{n}_af", f"{n} AF", "af") for n in freqs]
            if "hg38_problem_labels" in ac:
                cols.append(("hg38_problem_labels", "hg38-problematic", "list"))
            cols += [("n_carriers", "Carriers", "int"), ("carriers", "Samples", "list")]
            h.append(html_table(ac, cols))

    # --- genes
    h.append("<h2 id='genes'>Genes</h2>")
    gene_cols = [("genes_cds", "coding exon"), ("genes_whole", "whole gene (DEL/DUP)"), ("genes_promoter", "promoter")]
    gr = []
    hc = sv[sv["hc"] & sv["rare"]] if flags else sv[sv["hc"]]
    for col, lab in gene_cols:
        if col not in hc:
            continue
        sub = hc[hc[col] != ""]
        if sub.empty:
            continue
        for g, dd in sub.assign(g=sub[col].str.split(",")).explode("g").groupby("g"):
            car = sorted(set(",".join(dd["carriers"]).split(",")) - {""})
            afs = [dd[c] for c in ["benign_sv_afmax"] + [f"{n}_af" for n in freqs] if c in dd]
            gr.append({"gene": g, "hit": lab, "n_svs": len(dd), "types": ",".join(sorted(set(dd["svtype"]))),
                       "carriers": ",".join(car), "n_carriers": len(car),
                       "min_carriers": int(dd["n_carriers"].min()),
                       "min_af": pd.concat(afs, axis=1).max(axis=1).min() if afs else np.nan,
                       "problem": bool((dd["hg38_problem_n"] > 0).any()) if "hg38_problem_n" in dd else False})
    gr = pd.DataFrame(gr)
    if len(gr):
        gr = gr.groupby("gene").agg(hit=("hit", lambda x: ", ".join(sorted(set(x)))), n_svs=("n_svs", "max"),
                                    types=("types", lambda x: ",".join(sorted(set(",".join(x).split(","))))),
                                    carriers=("carriers", lambda x: ",".join(sorted(set(",".join(x).split(",")) - {""}))),
                                    n_carriers=("n_carriers", "max"), min_carriers=("min_carriers", "min"),
                                    min_af=("min_af", "min"), problem=("problem", "any")).reset_index()
        gr["hg38_problem"] = gr["problem"].map({True: "yes", False: ""})
        for n in glists:
            listed = set(",".join(sv[f"{n}_hit"]).split(",")) - {""}
            gr[n] = gr["gene"].isin(listed).map({True: "yes", False: ""})
        if "omim_morbid_genes" in sv:
            om = set(",".join(sv["omim_morbid_genes"]).split(",")) - {""}
            gr["OMIM morbid"] = gr["gene"].isin(om).map({True: "yes", False: ""})
        flag_cols = [n for n in glists] + (["OMIM morbid"] if "OMIM morbid" in gr else [])
        gr["_k"] = (gr[flag_cols] == "yes").sum(axis=1) if flag_cols else 0
        gr["_a"] = gr["min_af"].fillna(-1)
        gr = gr.sort_values(["_k", "problem", "min_carriers", "_a"], ascending=[False, True, True, True])
        h.append(f"<p class='note'>Genes hit by {'rare ' if flags else ''}HC SVs in coding exons, promoters, or fully "
                 f"deleted/duplicated ({len(gr):,} genes; first 300 shown). Order: genes in a list or OMIM first, then SVs "
                 f"outside hg38-problematic regions, then fewest carriers and lowest population AF. "
                 f"<b>Min. carriers</b>: carriers of the rarest SV hitting the gene; <b>Min. AF</b>: lowest allele "
                 f"frequency (benign-SV / population catalogue, highest of the two per SV) among those SVs. "
                 f"Click a column to sort.</p>")
        gcols = [("gene", "Gene", "str"), ("hit", "Hit", "list"), ("n_svs", "SVs", "int"), ("types", "Types", "str"),
                 ("min_carriers", "Min. carriers", "int"), ("n_carriers", "Carriers (any SV)", "int")]
        if gr["min_af"].notna().any():
            gcols.append(("min_af", "Min. AF", "af"))
        gcols += [("hg38_problem", "hg38-problematic", "str"), ("carriers", "Samples", "list")]
        h.append(html_table(gr.head(300), gcols + [(c, c, "str") for c in flag_cols]))
    # --- gene lists: how many listed genes the HC SVs reach (gene body / linked enhancer)
    if glists:
        hc = sv[sv["hc"]]
        sizes = summ.get("gene_list_sizes", {})
        has_links = any(f"{n}_via_links" in sv for n in glists)
        rows = []
        for n in glists:
            gset = lambda col: set(",".join(hc[col]).split(",")) - {""} if col in hc else set()
            direct, linked = gset(f"{n}_hit"), gset(f"{n}_via_links")
            sv_direct = hc[f"{n}_hit"] != ""
            sv_link = (hc[f"{n}_via_links"] != "") if f"{n}_via_links" in hc else pd.Series(False, index=hc.index)
            rows.append(dict(list=n, size=sizes.get(n, np.nan), genes_direct=len(direct),
                             genes_links_only=len(linked - direct), genes_any=len(direct | linked),
                             svs_direct=int(sv_direct.sum()), svs_links_only=int((sv_link & ~sv_direct).sum()),
                             svs_any=int((sv_direct | sv_link).sum())))
        gl = pd.DataFrame(rows)
        gl["pct_genes"] = 100 * gl["genes_any"] / gl["size"]
        h.append("<h2 id='genelists'>Gene lists</h2>")
        h.append("<p class='note'>Genes of each list reached by HC SVs: <b>gene body</b> = the SV overlaps the gene "
                 "(exons or introns); <b>linked enhancer</b> = the SV overlaps an element linked to the gene in any "
                 "element–gene link set (" + html.escape(", ".join(links)) + "), counted only if the gene body is not "
                 "also hit. Right: number of HC SVs that reach ≥1 listed gene each way.</p>")
        fig, axes = plt.subplots(1, 2, figsize=(11, 0.45 * len(gl) + 1.6))
        y = np.arange(len(gl))
        for ax, (a1, a2, xl) in zip(axes, (("genes_direct", "genes_links_only", "Listed genes reached"),
                                            ("svs_direct", "svs_links_only", "HC SVs"))):
            ax.barh(y, gl[a1], color="#08306b", height=0.6, label="gene body")
            ax.barh(y, gl[a2], left=gl[a1], color="#6baed6", height=0.6, label="linked enhancer only")
            for i, r in gl.iterrows():
                tot = r[a1] + r[a2]
                lab = f"{tot:,}"
                if a1 == "genes_direct" and pd.notna(r["size"]) and r["size"]:
                    lab += f" / {int(r['size']):,} ({100 * tot / r['size']:.0f}%)"
                ax.text(tot, i, " " + lab, va="center", fontsize=8)
            ax.set_yticks(y, gl["list"])
            ax.invert_yaxis()
            ax.set_xlabel(xl)
            ax.set_xlim(0, max(1, (gl[a1] + gl[a2]).max()) * 1.35)
            style(ax, "x")
        axes[0].set_title("Listed genes reached by HC SVs")
        axes[1].set_title("HC SVs reaching a listed gene")
        fig.tight_layout(rect=(0, 0, 1, 0.9) if has_links else None)
        if has_links:
            fig.legend(*axes[0].get_legend_handles_labels(), frameon=False, fontsize=8, ncol=2,
                       loc="upper center", bbox_to_anchor=(0.5, 1.0))
        h.append(fig_to_img(fig, "Gene lists reached by HC SVs"))
        h.append(html_table(gl, [("list", "List", "str"), ("size", "Genes in list", "int"),
                                 ("genes_direct", "Genes: gene body", "int"), ("genes_links_only", "Genes: linked only", "int"),
                                 ("genes_any", "Genes: any", "int"), ("pct_genes", "% of list", "f1"),
                                 ("svs_direct", "HC SVs: gene body", "int"), ("svs_links_only", "HC SVs: linked only", "int")], cls=""))
        for n in glists:
            um = unmatched[unmatched["gene_list"] == n] if len(unmatched) else unmatched
            if len(um):
                h.append(f"<p class='note'><b>{html.escape(n)}: {len(um)} symbols cannot match</b> (absent from the GTF, "
                         f"e.g. old aliases, or not protein-coding/lncRNA): {html.escape(', '.join(um['gene'].head(40)))}"
                         f"{', …' if len(um) > 40 else ''}. Full list: <code>tables/annot_gene_list_unmatched.tsv</code>.</p>")
        # SV tables only for the lists chosen with --gene-list-tables (default: names starting with CHD)
        for n in [x for x in glists if x in table_lists]:
            dd = hc[(hc[f"{n}_hit"] != "") | ((hc[f"{n}_via_links"] != "") if f"{n}_via_links" in hc else False)]
            h.append(f"<h3>HC SVs reaching {html.escape(n)} genes ({len(dd):,})</h3>")
            if len(dd):
                dd = dd.assign(_d=(dd[f"{n}_hit"] == "")).sort_values(["_d", "n_carriers", "chrom", "pos"])
                cols = [("id", "SV", "str"), ("chrom", "Chrom", "str"), ("pos", "Pos", "int"), ("svtype", "Type", "str"),
                        ("size", "Size", "int"), ("supp", "Callers", "int"), ("region", "Region", "str"),
                        (f"{n}_hit", "Listed genes (gene body)", "list")]
                if f"{n}_via_links" in dd:
                    cols.append((f"{n}_via_links", "Listed genes (linked)", "list"))
                # links: only the gene@celltype pairs of listed genes
                listed = [set(filter(None, f"{a_},{b_}".split(","))) for a_, b_ in
                          zip(dd[f"{n}_hit"], dd[f"{n}_via_links"] if f"{n}_via_links" in dd else [""] * len(dd))]
                for x in links:
                    if f"{x}_gene_celltypes" in dd:
                        dd[f"_{x}"] = [",".join(p_ for p_ in v.split(",") if p_.split("@")[0] in g_)
                                       for v, g_ in zip(dd[f"{x}_gene_celltypes"], listed)]
                cols += [(f"_{x}", f"{x} (listed gene@cell type)", "list") for x in links if f"_{x}" in dd]
                if "benign_sv_afmax" in dd:
                    cols.append(("benign_sv_afmax", "Benign SV AF", "af"))
                cols += [(f"{x}_af", f"{x} AF", "af") for x in freqs]
                if "hg38_problem_labels" in dd:
                    cols.append(("hg38_problem_labels", "hg38-problematic", "list"))
                cols += [(f"{r}_ref_match", f"{r} ref allele", "list") for r in summ.get("ref_diffs", []) if f"{r}_ref_match" in dd]
                cols += [("n_carriers", "Carriers", "int"), ("carriers", "Samples", "list")]
                h.append(f"<p class='note'>Gene-body hits first, then linked-enhancer only; fewest carriers first.</p>")
                h.append(html_table(dd, cols))

    # --- candidates (only with --flags)
    if flags:
        cand = sv[sv["candidate"]].copy()
        cand["_r"] = cand["region"].map({r: i for i, r in enumerate(REGION_ORDER)})
        cand = cand.sort_values(["_r", "n_carriers", "size"], ascending=[True, True, False])
        h.append("<h2 id='candidates'>Candidate SVs</h2>")
        h.append(f"<p class='note'>HC, rare, and in a coding/UTR/ncRNA exon or promoter, overlapping a cCRE or an extra "
                 f"region set, or hitting a listed gene: {len(cand):,} SVs (first {min(len(cand), a.max_candidates)} shown; "
                 f"full list in <code>tables/annot_candidates.tsv</code>). Click a column to sort.</p>")
        cols = [("id", "SV", "str"), ("chrom", "Chrom", "str"), ("pos", "Pos", "int"), ("svtype", "Type", "str"),
                ("size", "Size", "int"), ("supp", "Callers", "int"), ("region", "Region", "str"), ("genes", "Genes", "list"),
                ("nearest_gene", "Nearest gene", "str"), ("nearest_gene_dist", "Dist. (bp)", "int")]
        if "ccre_classes" in cand:
            cols.append(("ccre_classes", "cCREs", "list"))
        cols += [(f"{n}_labels", n, "list") for n in extras] + [(f"{n}_genes", n, "list") for n in links]
        cols += [(f"{n}_hit", n, "list") for n in glists]
        if "benign_sv_afmax" in cand:
            cols += [("benign_sv_afmax", "Benign SV AF", "af"), ("acmg_class", "ACMG", "str"), ("omim_morbid_genes", "OMIM morbid", "list")]
        cols += [(f"{n}_af", f"{n} AF", "af") for n in freqs]
        cols += [("n_carriers", "Carriers", "int"), ("carriers", "Samples", "list"), ("carriers_hc", "Samples ≥2 callers", "list")]
        h.append(html_table(cand.head(a.max_candidates), cols))

    # --- methods
    h.append("<h2 id='methods'>Methods and resources</h2><pre>" + html.escape(json.dumps(
        {"resources": summ["resources"], "params": p}, indent=2)) + "</pre>")
    h.append(f"<script>{SORT_JS}</script></main></body></html>")
    Path(a.out).write_text("\n".join(h))


if __name__ == "__main__":
    main()
