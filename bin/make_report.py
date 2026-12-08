#!/usr/bin/env python3
"""Self-contained HTML report for the joint SV calling pipeline."""
import argparse
import base64
import html
import io
import json
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

CALLER_COLORS = {"sawfish": "#1a9e6e", "pbsv": "#2a6fdb", "sniffles": "#e07b00", "cutesv": "#b5368a",
                 "consensus": "#555555", "hc_consensus": "#111111"}
TYPE_ORDER = ["DEL", "INS", "DUP", "INV"]
TYPE_COLORS = {"DEL": "#2a6fdb", "INS": "#e07b00", "DUP": "#1a9e6e", "INV": "#8e6bbf"}
SIZE_ORDER = ["50–100", "100–300", "300–1k", "1k–5k", "5k–10k", "10k–100k", ">100k"]
SUPP_COLORS = {1: "#c9c9c9", 2: "#7fa7d6", 3: "#1f5fa8", 4: "#0b2f5e"}
GRID = "#e3e3e3"

plt.rcParams.update({"font.size": 9, "axes.titlesize": 10, "axes.titleweight": "bold",
                     "axes.spines.top": False, "axes.spines.right": False})


# ---------------------------------------------------------------------------
# QC parsing
# ---------------------------------------------------------------------------
def parse_mosdepth(summary, dist):
    s = pd.read_csv(summary, sep="\t")
    s = s.set_index("chrom")
    auto = s[s.index.str.fullmatch(r"chr\d+")]
    auto_mean = (auto["bases"].sum() / auto["length"].sum()) if len(auto) else np.nan
    row = {
        "mean_depth": s.loc["total", "mean"] if "total" in s.index else np.nan,
        "autosome_depth": auto_mean,
        "chrX_rel": s.loc["chrX", "mean"] / auto_mean if "chrX" in s.index and auto_mean else np.nan,
        "chrY_rel": s.loc["chrY", "mean"] / auto_mean if "chrY" in s.index and auto_mean else np.nan,
    }
    d = pd.read_csv(dist, sep="\t", header=None, names=["chrom", "depth", "frac"])
    d = d[d["chrom"] == "total"]
    ceiling = d.loc[d["depth"] == d["depth"].min(), "frac"].max() if len(d) else np.nan  # >=1x (assembled genome)
    for t in (10, 20, 30):
        v = d.loc[d["depth"] == t, "frac"]
        row[f"breadth_{t}x"] = (v.iloc[0] / ceiling) if len(v) and ceiling else np.nan
    return row


def parse_samtools(stats):
    sn, rl = {}, []
    for line in open(stats):
        f = line.rstrip("\n").split("\t")
        if f[0] == "SN":
            sn[f[1].rstrip(":")] = f[2]
        elif f[0] == "RL":
            rl.append((int(f[1]), int(f[2])))
    total = float(sn.get("raw total sequences", "nan"))
    mapped = float(sn.get("reads mapped", "nan"))
    n50 = np.nan
    if rl:
        rl.sort(reverse=True)
        bases = sum(l * c for l, c in rl)
        acc = 0
        for l, c in rl:
            acc += l * c
            if acc >= bases / 2:
                n50 = l
                break
    return {"reads": total, "pct_mapped": 100 * mapped / total if total else np.nan,
            "mean_read_len": float(sn.get("average length", "nan")), "read_n50": n50,
            "mean_base_qual": float(sn.get("average quality", "nan")),
            "yield_gb": float(sn.get("total length", "nan")) / 1e9 if "total length" in sn else np.nan}


# ---------------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------------
def fig_to_img(fig, alt):
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=130, bbox_inches="tight")
    plt.close(fig)
    return f'<img alt="{html.escape(alt)}" src="data:image/png;base64,{base64.b64encode(buf.getvalue()).decode()}">'


def style(ax, axis="y"):
    ax.grid(True, axis=axis, color=GRID, lw=0.7)
    ax.set_axisbelow(True)


def plot_depth(qc):
    fig, axes = plt.subplots(1, 2, figsize=(11, max(2.4, 0.32 * len(qc) + 1.2)))
    y = np.arange(len(qc))
    axes[0].barh(y, qc["mean_depth"], color="#4a7fb5", height=0.6)
    for yi, v in zip(y, qc["mean_depth"]):
        axes[0].text(v, yi, f" {v:.1f}x", va="center", fontsize=8)
    axes[0].set_yticks(y, qc["sample_id"])
    axes[0].invert_yaxis()
    axes[0].set_xlabel("Mean depth (x)")
    axes[0].set_title("Sequencing depth")
    style(axes[0], "x")
    w = 0.27
    for j, (t, c) in enumerate([(10, "#9ecae1"), (20, "#4292c6"), (30, "#08519c")]):
        axes[1].barh(y - w + j * w, 100 * qc[f"breadth_{t}x"], height=w, color=c, label=f"≥{t}x")
    axes[1].set_yticks(y, qc["sample_id"])
    axes[1].invert_yaxis()
    axes[1].set_xlim(0, 100)
    axes[1].set_xlabel("% of assembled genome")
    axes[1].set_title("Breadth of coverage")
    axes[1].legend(frameon=False, fontsize=8, loc="upper left", bbox_to_anchor=(1.01, 1))
    style(axes[1], "x")
    fig.tight_layout()
    return fig_to_img(fig, "Depth and breadth per sample")


def plot_calls_per_sample(ps, samples, sets):
    tot = ps.groupby(["sample", "set"])["n"].sum().unstack(fill_value=0).reindex(index=samples, columns=sets,
                                                                                    fill_value=0)
    fig, ax = plt.subplots(figsize=(max(7, 0.9 * len(samples) * len(sets) / 3 + 3), 3.8))
    x = np.arange(len(samples))
    w = 0.8 / len(sets)
    for j, s in enumerate(sets):
        ax.bar(x - 0.4 + w * (j + 0.5), tot[s], width=w, color=CALLER_COLORS.get(s, "#999"),
               label=s.replace("_", " "))
    ax.set_xticks(x, samples, rotation=30 if len(samples) > 6 else 0, ha="right" if len(samples) > 6 else "center")
    ax.set_ylabel("SVs called (non-reference genotype)")
    ax.set_title("SVs per sample: each caller, consensus and HC consensus")
    ax.legend(frameon=False, fontsize=8, ncol=len(sets), loc="upper center", bbox_to_anchor=(0.5, -0.12 if len(samples) <= 6 else -0.25))
    style(ax)
    fig.tight_layout()
    return fig_to_img(fig, "SVs per sample and caller")


N_CALLER_COLORS = {1: "#c6dbef", 2: "#4f8fc8", 3: "#08306b"}


def plot_callers_fraction(pc, samples, depth=None, n_callers=3):
    """Per sample: % of its consensus SVs called by 1, 2, ... callers in that sample (FORMAT/CS)."""
    tab = pc.groupby(["sample", "n_callers"])["n"].sum().unstack(fill_value=0) \
        .reindex(index=samples, columns=range(1, n_callers + 1), fill_value=0)
    pct = 100 * tab.div(tab.sum(axis=1).replace(0, np.nan), axis=0)
    labels = [f"{s} ({depth[s]:.0f}x)" if depth and s in depth and pd.notna(depth[s]) else s for s in samples]
    fig, ax = plt.subplots(figsize=(max(7, 0.55 * len(samples) + 2.5), 4.0))
    bottom = np.zeros(len(samples))
    for k in range(1, n_callers + 1):
        v = pct[k].fillna(0).values
        ax.bar(range(len(samples)), v, bottom=bottom, width=0.75, color=N_CALLER_COLORS.get(k, "#999"),
               label=f"{k} caller{'s' if k > 1 else ''}")
        for i, (b, x) in enumerate(zip(bottom, v)):
            if x >= 8:
                ax.text(i, b + x / 2, f"{x:.0f}", ha="center", va="center", fontsize=7,
                        color="white" if k > 1 else "#333")
        bottom += v
    ax.set_xticks(range(len(samples)), labels, rotation=45 if len(samples) > 6 else 0,
                  ha="right" if len(samples) > 6 else "center", fontsize=8)
    ax.set_ylim(0, 100)
    ax.set_ylabel("% of the sample's consensus SVs")
    ax.set_title("Number of callers supporting each SV in the sample")
    ax.legend(frameon=False, fontsize=8, loc="upper left", bbox_to_anchor=(1.01, 1))
    style(ax)
    fig.tight_layout()
    return fig_to_img(fig, "Number of callers per SV, per sample"), pct


def plot_supp(cl, callers, hc_min):
    fig, axes = plt.subplots(1, 3, figsize=(14, 3.8))
    # SUPP by type
    a = axes[0]
    tab = cl.groupby(["supp", "svtype"]).size().unstack(fill_value=0).reindex(columns=[t for t in TYPE_ORDER if t in set(cl["svtype"])], fill_value=0)
    bottom = np.zeros(len(tab))
    for t in tab.columns:
        a.bar(tab.index.astype(str), tab[t], bottom=bottom, color=TYPE_COLORS[t], label=t, width=0.6)
        bottom += tab[t].to_numpy()
    for xi, v in zip(tab.index.astype(str), bottom):
        a.text(xi, v, f"{int(v):,}", ha="center", va="bottom", fontsize=8)
    a.set_xlabel("Number of callers detecting the SV (SUPP)")
    a.set_ylabel("Merged SVs")
    a.set_title(f"Caller support (HC = SUPP ≥ {hc_min})")
    a.legend(frameon=False, fontsize=8)
    style(a)
    # caller combinations
    a = axes[1]
    comb = cl["callers"].value_counts().head(10)[::-1]
    a.barh(range(len(comb)), comb.to_numpy(),
           color=[SUPP_COLORS.get(c.count(",") + 1, "#333") for c in comb.index], height=0.65)
    a.set_yticks(range(len(comb)), [c.replace(",", " + ") for c in comb.index], fontsize=8)
    for yi, v in enumerate(comb.to_numpy()):
        a.text(v, yi, f" {v:,}", va="center", fontsize=8)
    a.set_xlabel("Merged SVs")
    a.set_title("Caller combinations")
    style(a, "x")
    # size by SUPP
    a = axes[2]
    for s in sorted(cl["supp"].unique()):
        v = np.sort(cl.loc[cl["supp"] == s, "size"].to_numpy())
        a.plot(v, np.arange(1, len(v) + 1) / len(v), color=SUPP_COLORS.get(s, "#333"), lw=1.8,
               label=f"SUPP={s} (n={len(v):,})")
    a.set_xscale("log")
    a.set_xlabel("SV size (bp)")
    a.set_ylabel("Cumulative fraction")
    a.set_title("Size distribution by caller support")
    a.legend(frameon=False, fontsize=8)
    style(a)
    fig.tight_layout()
    return fig_to_img(fig, "Consensus support")


def plot_type_size(cl, hc_min):
    fig, axes = plt.subplots(1, 2, figsize=(12, 3.6))
    for a, (lab, sub) in zip(axes, [("All consensus SVs", cl), (f"HC consensus (SUPP ≥ {hc_min})", cl[cl["supp"] >= hc_min])]):
        tab = sub.groupby(["size_bin", "svtype"]).size().unstack(fill_value=0).reindex(
            index=[s for s in SIZE_ORDER if s in set(sub["size_bin"])],
            columns=[t for t in TYPE_ORDER if t in set(sub["svtype"])], fill_value=0)
        bottom = np.zeros(len(tab))
        for t in tab.columns:
            a.bar(tab.index, tab[t], bottom=bottom, color=TYPE_COLORS[t], label=t, width=0.65)
            bottom += tab[t].to_numpy()
        a.set_title(f"{lab}: size and type (n={len(sub):,})")
        a.set_xlabel("SV size (bp)")
        a.set_ylabel("SVs")
        a.legend(frameon=False, fontsize=8)
        style(a)
    fig.tight_layout()
    return fig_to_img(fig, "SV size and type")


# ---------------------------------------------------------------------------
def fmt(v, kind):
    if v is None or (isinstance(v, float) and np.isnan(v)):
        return "–"
    if kind == "str":
        return html.escape(str(v)) if str(v) != "" else "–"
    v = float(v)
    return {"int": lambda: f"{int(round(v)):,}", "f1": lambda: f"{v:.1f}", "pct": lambda: f"{v:.1f}%",
            "pct100": lambda: f"{100 * v:.1f}%", "f3": lambda: f"{v:.2f}"}[kind]()


def table(df, cols, flags=None):
    out = ["<table><thead><tr>"] + [f"<th>{html.escape(h)}</th>" for _, h, _ in cols] + ["</tr></thead><tbody>"]
    for i, r in df.iterrows():
        cls = ' class="warn"' if flags is not None and flags.get(i) else ""
        out.append(f"<tr{cls}>" + "".join(f"<td>{fmt(r[c], k)}</td>" for c, _, k in cols) + "</tr>")
    out.append("</tbody></table>")
    return "".join(out)


CSS = """
:root{--ink:#1f2328;--muted:#5d6670;--line:#e3e6ea;--bg:#ffffff;--panel:#f6f8fa;--accent:#1a6e8c;--warn:#fff4e5;--warnline:#e8a33d}
*{box-sizing:border-box}body{margin:0;font:14px/1.5 -apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,Helvetica,Arial,sans-serif;color:var(--ink);background:var(--bg)}
main{max-width:1180px;margin:0 auto;padding:28px 20px 60px}
h1{font-size:24px;margin:0 0 4px}h2{font-size:18px;margin:36px 0 10px;padding-bottom:6px;border-bottom:1px solid var(--line)}
h3{font-size:15px;margin:22px 0 8px}.sub{color:var(--muted);margin:0 0 18px}
.cards{display:grid;grid-template-columns:repeat(auto-fit,minmax(170px,1fr));gap:12px;margin:18px 0}
.card{background:var(--panel);border:1px solid var(--line);border-radius:8px;padding:12px 14px}
.card .v{font-size:24px;font-weight:600}.card .l{color:var(--muted);font-size:12px}
table{border-collapse:collapse;width:100%;font-size:13px;margin:8px 0 4px;display:block;overflow-x:auto}
th,td{padding:6px 10px;border-bottom:1px solid var(--line);text-align:right;white-space:nowrap}
th:first-child,td:first-child{text-align:left}th{background:var(--panel);font-weight:600}
tr.warn td{background:var(--warn)}tr.warn td:first-child{box-shadow:inset 3px 0 0 var(--warnline)}
img{max-width:100%;height:auto;display:block;margin:8px 0}
.note{color:var(--muted);font-size:12.5px;margin:4px 0 12px}
code,pre{font-family:ui-monospace,SFMono-Regular,Menlo,monospace;font-size:12px}
pre{background:var(--panel);border:1px solid var(--line);border-radius:6px;padding:10px;overflow-x:auto}
nav a{margin-right:14px;color:var(--accent);text-decoration:none;font-size:13px}
"""


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--samplesheet", required=True)
    ap.add_argument("--qc-dir", required=True)
    ap.add_argument("--sex", required=True)
    ap.add_argument("--tables", required=True)
    ap.add_argument("--run-info", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--min-depth", type=float, default=20)
    a = ap.parse_args()

    info = json.loads(Path(a.run_info).read_text())
    summ = json.loads((Path(a.tables) / "summary.json").read_text())
    samples, callers, hc_min = summ["samples"], summ["callers"], summ["hc_min_callers"]
    qcd = Path(a.qc_dir)

    # --- QC table ---------------------------------------------------------------------
    sex = pd.read_csv(a.sex, sep="\t", dtype=str, keep_default_na=False).set_index("sample_id")
    rows = []
    for s in samples:
        r = {"sample_id": s}
        try:
            r.update(parse_mosdepth(qcd / f"{s}.mosdepth.summary.txt", qcd / f"{s}.mosdepth.global.dist.txt"))
        except FileNotFoundError:
            pass
        try:
            r.update(parse_samtools(qcd / f"{s}.samtools_stats.txt"))
        except FileNotFoundError:
            pass
        if s in sex.index:
            r.update(sex.loc[s].to_dict())
        rows.append(r)
    qc = pd.DataFrame(rows)
    for c in ["mean_depth", "breadth_20x", "reads", "pct_mapped", "read_n50", "mean_read_len", "mean_base_qual",
              "chrX_rel", "chrY_rel", "yield_gb", "breadth_10x", "breadth_30x"]:
        if c not in qc:
            qc[c] = np.nan
    for c in ["sex_used", "sex_declared", "sex_inferred"]:
        if c not in qc:
            qc[c] = ""
    qc["sex_check"] = np.where((qc["sex_declared"] != "") & (qc["sex_declared"] != qc["sex_inferred"]),
                               "MISMATCH", "ok")
    warn = {i: (r["mean_depth"] < a.min_depth) or r["sex_check"] == "MISMATCH" for i, r in qc.iterrows()}

    # --- counts ---------------------------------------------------------------------------
    ps = pd.read_csv(Path(a.tables) / "per_sample_counts.tsv", sep="\t")
    cl = pd.read_csv(Path(a.tables) / "clusters.tsv", sep="\t", keep_default_na=False)
    sets = callers + ["consensus", "hc_consensus"]
    wide = ps.groupby(["sample", "set"])["n"].sum().unstack(fill_value=0).reindex(index=samples, columns=sets,
                                                                                    fill_value=0)
    wide.index.name = "sample_id"
    wide = wide.reset_index()
    wide["pct_hc"] = 100 * wide["hc_consensus"] / wide["consensus"].replace(0, np.nan)
    bytype = (ps[ps["set"].isin(["consensus", "hc_consensus"])]
              .pivot_table(index="sample", columns=["set", "svtype"], values="n", aggfunc="sum", fill_value=0))

    n_cons = len(cl)
    n_hc = int((cl["supp"] >= hc_min).sum())

    # --- HTML --------------------------------------------------------------------------
    h = [f"<!doctype html><html lang='en'><head><meta charset='utf-8'><meta name='viewport' content='width=device-width,initial-scale=1'>"
         f"<title>Long-read SV calling report</title><style>{CSS}</style></head><body><main>"]
    h.append(f"<h1>Long-read SV calling report — {html.escape(info.get('cohort', ''))}</h1>")
    h.append(f"<p class='sub'>Run <code>{html.escape(str(info.get('run_name')))}</code> · started "
             f"{html.escape(str(info.get('started', ''))[:19])} · report generated {datetime.now():%Y-%m-%d %H:%M} · "
             f"callers: {', '.join(callers)}</p>")
    h.append("<nav><a href='#qc'>Sample QC</a><a href='#callers'>SVs per caller</a><a href='#consensus'>Consensus</a>"
             "<a href='#methods'>Parameters</a></nav>")
    cards = [(len(samples), "samples"), (f"{n_cons:,}", "consensus SVs (cohort)"),
             (f"{n_hc:,}", f"HC consensus SVs (≥{hc_min} callers)"),
             (f"{100 * n_hc / n_cons:.0f}%" if n_cons else "–", "of consensus SVs are HC"),
             (f"{np.nanmedian(qc['mean_depth']):.1f}x" if qc["mean_depth"].notna().any() else "–", "median depth")]
    h.append("<div class='cards'>" + "".join(f"<div class='card'><div class='v'>{v}</div><div class='l'>{l}</div></div>"
                                             for v, l in cards) + "</div>")

    h.append("<h2 id='qc'>Sample QC</h2>")
    h.append(table(qc, [("sample_id", "Sample", "str"), ("mean_depth", "Mean depth (x)", "f1"),
                        ("breadth_10x", "≥10x", "pct100"), ("breadth_20x", "≥20x", "pct100"),
                        ("breadth_30x", "≥30x", "pct100"), ("reads", "Reads", "int"),
                        ("yield_gb", "Yield (Gb)", "f1"), ("pct_mapped", "Mapped", "pct"),
                        ("read_n50", "Read N50 (bp)", "int"), ("mean_base_qual", "Mean base Q", "f1"),
                        ("chrX_rel", "chrX / autosomes", "f3"), ("chrY_rel", "chrY / autosomes", "f3"),
                        ("sex_declared", "Sex (declared)", "str"), ("sex_inferred", "Sex (inferred)", "str"),
                        ("sex_check", "Sex check", "str")], flags=warn))
    h.append(f"<p class='note'>Breadth is relative to the genome covered at ≥1x (assembled, non-N sequence). "
             f"Highlighted rows: mean depth below {a.min_depth:.0f}x or declared sex not matching the sex inferred "
             f"from chrY coverage. The sex used for sawfish's expected copy number is the declared one, or the "
             f"inferred one when not declared. Reads, yield and N50 refer to primary alignments.</p>")
    if qc["mean_depth"].notna().any():
        h.append(plot_depth(qc))

    h.append("<h2 id='callers'>SVs per caller and sample</h2>")
    h.append(table(wide, [("sample_id", "Sample", "str")] + [(s, s.replace("_", " "), "int") for s in sets]
                   + [("pct_hc", "% HC", "pct")]))
    h.append(f"<p class='note'>Non-reference genotypes per sample, after filtering (PASS, {info.get('min_sv_len')} bp to "
             f"{int(info.get('max_sv_len', 0)):,} bp, no BND). <b>consensus</b>: merged SVs called by ≥1 caller in "
             f"the sample; <b>hc consensus</b>: called by ≥{hc_min} callers in the sample (FORMAT/FT = PASS).</p>")
    h.append(plot_calls_per_sample(ps, samples, sets))
    pcf = Path(a.tables) / "per_sample_callers.tsv"
    if pcf.exists():
        pc = pd.read_csv(pcf, sep="\t")
        if len(pc):
            depth = dict(zip(qc["sample_id"], qc["mean_depth"]))
            img, pct = plot_callers_fraction(pc, samples, depth, len(callers))
            h.append("<h3>Number of callers per SV, per sample</h3>")
            h.append("<p class='note'>For each sample, its consensus SVs (non-reference genotype in ≥1 caller) split by "
                     "how many callers call the SV in that sample (FORMAT/CS). Mean depth next to each sample name.</p>")
            h.append(img)
            pt = pct.round(1).reset_index().rename(columns={"sample": "sample_id"})
            pt.columns = [str(c) for c in pt.columns]
            h.append(table(pt, [("sample_id", "Sample", "str")] +
                           [(str(k), f"{k} caller{'s' if k > 1 else ''} (%)", "f1") for k in range(1, len(callers) + 1)]))
    if len(bytype):
        bt = bytype.reindex(samples).fillna(0).astype(int)
        cols = [(f"{st}|{t}", f"{'HC' if st == 'hc_consensus' else 'Cons.'} {t}", "int")
                for st in ["consensus", "hc_consensus"] for t in TYPE_ORDER if (st, t) in bt.columns]
        bt.columns = [f"{st}|{t}" for st, t in bt.columns]
        bt.index.name = "sample_id"
        h.append("<h3>Consensus SVs per sample, by type</h3>")
        h.append(table(bt.reset_index(), [("sample_id", "Sample", "str")] + cols))

    h.append("<h2 id='consensus'>Consensus across callers (cohort)</h2>")
    sites = summ["sites_per_caller"]
    h.append(table(pd.DataFrame([{"set": c, "n": sites.get(c, 0)} for c in callers]
                                + [{"set": "consensus (merged)", "n": n_cons},
                                   {"set": f"hc consensus (≥{hc_min} callers)", "n": n_hc}]),
                   [("set", "Call set", "str"), ("n", "SV sites in the cohort", "int")]))
    h.append(f"<p class='note'>Calls of different callers were merged with truvari collapse when they had the same "
             f"type (DUP treated as INS), were ≤{info.get('collapse_refdist')} bp apart and had ≥"
             f"{100 * float(info.get('collapse_pctsize', 0)):.0f}% size similarity (no sequence comparison). "
             f"Each merged SV is reported with the record of the first caller in this order: "
             f"{html.escape(str(info.get('priority')))}. SUPP = number of callers detecting the SV in any sample.</p>")
    if n_cons:
        h.append(plot_supp(cl, callers, hc_min))
        h.append(plot_type_size(cl, hc_min))
        if (cl["svclaim"].astype(str) != "").any():
            dd = cl[cl["svtype"].isin(["DEL", "DUP"]) & (cl["svclaim"].astype(str) != "")]
            t = dd.groupby(["supp", "svclaim"]).size().unstack(fill_value=0)
            t.index.name = "SUPP"
            t = t.reset_index()
            h.append("<h3>sawfish evidence for DEL/DUP (SVCLAIM) by caller support</h3>")
            h.append(table(t, [("SUPP", "SUPP", "int")] + [(c, {"J": "Breakpoint (J)", "D": "Depth only (D)",
                                                                 "DJ": "Both (DJ)"}.get(c, c), "int")
                                                           for c in t.columns if c != "SUPP"]))
            h.append("<p class='note'>Depth-only calls (copy-number changes without breakpoint reads) are made only "
                     "by sawfish, so they are rarely supported by other callers and mostly fall outside the HC set.</p>")

    h.append("<h2 id='methods'>Parameters and versions</h2>")
    h.append("<pre>" + html.escape(json.dumps(info, indent=2, default=str)) + "</pre>")
    h.append("<p class='note'>Output files: <code>consensus/&lt;cohort&gt;.consensus_joint_sv.vcf.gz</code> (all merged "
             "SVs, INFO/SUPP), <code>consensus/&lt;cohort&gt;.hc_consensus_joint_sv.vcf.gz</code> (SUPP ≥ "
             f"{hc_min}), and the joint VCF of each caller in <code>joint/</code>.</p>")
    h.append("</main></body></html>")
    Path(a.out).write_text("\n".join(h))
    print(f"Report written to {a.out}")


if __name__ == "__main__":
    main()
