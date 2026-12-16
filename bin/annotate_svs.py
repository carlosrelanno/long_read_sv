#!/usr/bin/env python3
"""
Annotate the consensus SV call set.

For each SV (one record of <cohort>.consensus_joint_sv.vcf.gz):

  SV type and size, number of callers (SUPP), carriers in the cohort
  Genomic region (GENCODE, Ensembl canonical transcripts), most severe first:
      coding_exon > utr5 > utr3 > ncRNA_exon > promoter > intron > intergenic
      promoter = TSS - promoter_up .. TSS + promoter_down
      genes overlapped, genes whose CDS is hit, genes fully contained (DEL/DUP),
      nearest protein-coding gene (TSS) and distance
  ENCODE SCREEN cCREs: number overlapped and classes (PLS, pELS, dELS, CTCF-only, ...)
  Extra region sets (--regions name=bed): number overlapped, labels (BED column 4), fraction of the
      SV covered; e.g. own cREs, ChromBPNet cREs per cell type, motif hits, GWAS hits
  Mask sets (--masks name=bed): same fields, but not counted as functional; e.g. RepeatMasker
      (label class/family), ENCODE blacklist, tandem repeats
      e.g. own cREs, ChromBPNet cREs per cell type, motif hits, GWAS hits
  Element-gene links (--links name=bed, column 4 = gene, optional column 5 = cell type): target
      genes and cell types of the overlapped elements (gene@celltype pairs in the table)
  Variant scores (--scores name=bed: chrom, start, end, score[, variant_id]), e.g. ChromBPNet-
      prioritized variants with their logFC: number of distinct variants inside the SV and the
      score of largest absolute value (sign kept)
  Gene lists (--gene-lists name=file): listed genes hit directly or through links
  AnnotSV (--annotsv): ACMG class, ranking score, OMIM morbid genes, ClinGen HI/TS, and the max
      allele frequency of matching benign SVs of the same type (benign_sv_afmax, with its sources:
      gnomAD-SV r4 short reads, CMRI / PacBio-CoLoRS / HPRC long reads, DGV, 1000G...; these catalogues
      only hold common SVs, so a missing value means "no common benign SV", not frequency 0)
  SV frequency catalogues (--sv-freq name=tsv from svfreq_from_vcf.py, e.g. CoLoRSdb): allele
      frequency of the matching catalogue SV (all frequencies, rare included). Match: same type
      (INS and DUP interchangeable); DEL/DUP/INV reciprocal overlap >= --freq-overlap; INS within
      --freq-refdist bp with size ratio >= --freq-pctsize. Highest AF among matches.

Interval used for each SV: DEL/DUP/INV from POS to END; INS a 1-bp point at POS.

Enrichment: observed fraction of SVs overlapping each feature vs the fraction for the same SVs
placed at random on the same chromosome (same size; assembly gaps avoided), --n-shuffle times.

Outputs (in --outdir):
  <cohort>.sv_annotation.tsv.gz      one row per SV
  <cohort>.consensus_joint_sv.annotated.vcf, <cohort>.hc_consensus_joint_sv.annotated.vcf
  tables/annot_enrichment.tsv, tables/annot_sample_counts.tsv, tables/annot_candidates.tsv,
  tables/annot_summary.json
"""
import argparse
import gzip
import json
import re
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

REGION_ORDER = ["coding_exon", "utr5", "utr3", "ncRNA_exon", "promoter", "intron", "intergenic"]
TYPES = ["DEL", "INS", "DUP", "INV"]


def op(p):
    with open(p, "rb") as fh:
        gz = fh.read(2) == b"\x1f\x8b"
    return gzip.open(p, "rt") if gz else open(p)


def kv_arg(values, what):
    out = []
    for v in values or []:
        if "=" not in v:
            raise SystemExit(f"--{what}: expected name=path, got {v}")
        n, p = v.split("=", 1)
        if not re.fullmatch(r"[A-Za-z0-9_]+", n):
            raise SystemExit(f"--{what}: name '{n}' must be letters, digits or _")
        out.append((n, p))
    return out


# --------------------------------------------------------------------------- genome / intervals
class Genome:
    """Chromosome offsets so that every interval can be placed on one linear axis."""

    def __init__(self, fai):
        self.length, self.offset = {}, {}
        off = 0
        for line in open(fai):
            c, l = line.split("\t")[:2]
            self.length[c] = int(l)
            self.offset[c] = off
            off += int(l)
        self.total = off

    def lin(self, chroms, pos):
        return np.array([self.offset.get(c, -1) for c in chroms], dtype=np.int64) + np.asarray(pos, dtype=np.int64)


class Features:
    """Intervals with a payload; per-query lists of overlapped payloads."""

    def __init__(self, genome, chroms, starts, ends, payload):
        keep = np.array([c in genome.offset for c in chroms], dtype=bool)
        s = genome.lin(np.asarray(chroms)[keep], np.asarray(starts)[keep])
        e = genome.lin(np.asarray(chroms)[keep], np.asarray(ends)[keep])
        o = np.argsort(s, kind="stable")
        self.s, self.e = s[o], e[o]
        self.payload = np.asarray(payload, dtype=object)[keep][o]
        self.maxlen = int((self.e - self.s).max()) if len(self.s) else 0
        # merged, disjoint version for vectorised any-overlap
        self.ms, self.me = merge(self.s, self.e)

    def __len__(self):
        return len(self.s)

    def query(self, qs, qe):
        lo = np.searchsorted(self.s, qs - self.maxlen, "left")
        hi = np.searchsorted(self.s, qe, "left")
        if hi <= lo:
            return []
        idx = np.arange(lo, hi)[self.e[lo:hi] > qs]
        return self.payload[idx]

    def any_overlap(self, qs, qe):
        return any_overlap(self.ms, self.me, qs, qe)


def merge(s, e):
    if len(s) == 0:
        return np.array([], dtype=np.int64), np.array([], dtype=np.int64)
    o = np.argsort(s, kind="stable")
    s, e = s[o], e[o]
    run_end = np.maximum.accumulate(e)
    new = np.ones(len(s), dtype=bool)
    new[1:] = s[1:] > run_end[:-1]
    grp = np.cumsum(new) - 1
    ms = s[new]
    me = np.zeros(len(ms), dtype=np.int64)
    np.maximum.at(me, grp, e)
    return ms, me


def covered_fraction(ms, me, qs, qe):
    """Vectorised: fraction of [qs, qe) covered by the disjoint sorted intervals [ms, me)."""
    if len(ms) == 0:
        return np.zeros(len(qs))
    cum = np.concatenate([[0], np.cumsum(me - ms)])

    def cov(x):
        k = np.searchsorted(ms, x, "left")
        out = np.zeros(len(x), dtype=np.int64)
        ok = k > 0
        j = k[ok] - 1
        out[ok] = cum[j] + np.minimum(me[j], x[ok]) - ms[j]
        return out

    return (cov(qe) - cov(qs)) / np.maximum(qe - qs, 1)


def any_overlap(ms, me, qs, qe):
    """Vectorised: does [qs, qe) overlap any of the disjoint sorted intervals [ms, me)?"""
    if len(ms) == 0:
        return np.zeros(len(qs), dtype=bool)
    i = np.searchsorted(ms, qe, "left") - 1
    ok = i >= 0
    out = np.zeros(len(qs), dtype=bool)
    out[ok] = me[i[ok]] > qs[ok]
    return out


# --------------------------------------------------------------------------- inputs
def read_vcf(path, hc):
    rows, samples, header = [], None, []
    with op(path) as fh:
        for line in fh:
            if line.startswith("##"):
                header.append(line)
                continue
            if line.startswith("#"):
                samples = line.rstrip("\n").split("\t")[9:]
                header.append(line)
                continue
            f = line.rstrip("\n").split("\t")
            info = dict(kv.split("=", 1) if "=" in kv else (kv, "1") for kv in f[7].split(";"))
            fmt = f[8].split(":")
            gi, ci = fmt.index("GT"), (fmt.index("CS") if "CS" in fmt else None)
            carriers, carriers_hc, ac, an = [], [], 0, 0
            for s, v in zip(samples, f[9:]):
                vals = v.split(":")
                gt = vals[gi]
                alleles = [a for a in re.split(r"[/|]", gt) if a not in (".", "")]
                an += len(alleles)
                ac += sum(a != "0" for a in alleles)
                cs = int(vals[ci]) if ci is not None and ci < len(vals) and vals[ci] not in (".", "") else (1 if any(a != "0" for a in alleles) else 0)
                if cs >= 1:
                    carriers.append(s)
                if cs >= hc:
                    carriers_hc.append(s)
            t = info.get("SVTYPE", "NA")
            pos = int(f[1])
            size = abs(int(float(info.get("SVLEN", "0").split(",")[0])))
            end = int(info["END"]) if "END" in info and t != "INS" else pos + (size if t != "INS" else 0)
            rows.append(dict(id=f[2], chrom=f[0], pos=pos, end=end, svtype=t, size=size,
                             supp=int(info.get("SUPP", 1)), callers=info.get("SUPP_CALLERS", ""),
                             rep_caller=info.get("REP_CALLER", ""), svclaim=info.get("SVCLAIM", ""),
                             n_carriers=len(carriers), n_carriers_hc=len(carriers_hc),
                             cohort_af=round(ac / an, 4) if an else np.nan,
                             carriers=",".join(carriers), carriers_hc=",".join(carriers_hc),
                             _line=line))
    df = pd.DataFrame(rows)
    df["hc"] = df["supp"] >= hc
    # 0-based query interval
    df["qs"] = np.where(df["svtype"] == "INS", df["pos"] - 1, df["pos"])
    df["qe"] = np.where(df["svtype"] == "INS", df["pos"], np.maximum(df["end"], df["pos"] + 1))
    return df, samples, header


def gtf_attr(s, key):
    m = re.search(key + r' "([^"]*)"', s)
    return m.group(1) if m else ""


def read_gtf(path, up, down):
    genes, tx_rows, exons, cds, utrs = [], {}, defaultdict(list), defaultdict(list), defaultdict(list)
    with op(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t", 8)
            feat = f[2]
            if feat not in ("gene", "transcript", "exon", "CDS", "UTR"):
                continue
            a = f[8]
            chrom, s, e, strand = f[0], int(f[3]) - 1, int(f[4]), f[6]
            if feat == "gene":
                genes.append((chrom, s, e, strand, gtf_attr(a, "gene_name"), gtf_attr(a, "gene_type")))
                continue
            if 'tag "Ensembl_canonical"' not in a:
                continue
            tid = gtf_attr(a, "transcript_id")
            if feat == "transcript":
                tx_rows[tid] = (chrom, s, e, strand, gtf_attr(a, "gene_name"), gtf_attr(a, "gene_type"))
            elif feat == "exon":
                exons[tid].append((s, e))
            elif feat == "CDS":
                cds[tid].append((s, e))
            elif feat == "UTR":
                utrs[tid].append((s, e))
    if not tx_rows:
        raise SystemExit("GTF: no transcripts tagged Ensembl_canonical (use a GENCODE GTF, release >= 38)")
    reg = defaultdict(lambda: ([], [], [], []))   # category -> chrom, start, end, gene

    def add(cat, chrom, s, e, g):
        r = reg[cat]
        r[0].append(chrom); r[1].append(s); r[2].append(e); r[3].append(g)

    for tid, (chrom, s, e, strand, g, gtype) in tx_rows.items():
        add("intron", chrom, s, e, g)          # whole transcript; exonic categories take priority
        tss = s if strand == "+" else e
        ps, pe = (tss - up, tss + down) if strand == "+" else (tss - down, tss + up)
        add("promoter", chrom, max(0, ps), pe, g)
        if gtype == "protein_coding" and cds[tid]:
            for a, b in cds[tid]:
                add("coding_exon", chrom, a, b, g)
            cmin, cmax = min(a for a, _ in cds[tid]), max(b for _, b in cds[tid])
            for a, b in utrs[tid]:
                five = (b <= cmin) if strand == "+" else (a >= cmax)
                add("utr5" if five else "utr3", chrom, a, b, g)
        else:
            for a, b in exons[tid]:
                add("ncRNA_exon", chrom, a, b, g)
    return genes, reg


def read_bed(path, label_col=3, celltype_col=None):
    """BED (a header line is skipped). Label = column label_col; with celltype_col, 'label@celltype'."""
    ch, s, e, lab = [], [], [], []
    with op(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 3 or not f[1].isdigit():
                continue
            ch.append(f[0]); s.append(int(f[1])); e.append(int(f[2]))
            x = f[label_col] if len(f) > label_col else ""
            if celltype_col is not None and len(f) > celltype_col and f[celltype_col]:
                x = f"{x}@{f[celltype_col]}"
            lab.append(x)
    return ch, s, e, lab


def benign_source_name(x):
    """AnnotSV B_*_source entry -> catalogue name."""
    for prefix, name in (("gnomAD", "gnomAD-SV"), ("CMRI", "CMRI"), ("HPRC", "HPRC"), ("PacBioCoLoRS", "PacBio-CoLoRS"),
                         ("CLN", "ClinVar"), ("TS40", "ClinGen"), ("HI40", "ClinGen"), ("DDD", "DDD"), ("1000g", "1000G"),
                         ("IMH", "IMH"), ("dbVar", "dbVar"), ("nsv", "DGV"), ("esv", "DGV"), ("dgv", "DGV")):
        if x.startswith(prefix):
            return name
    return x.split(":")[0]


def read_annotsv(path):
    """Per VCF ID: SV-level fields (full rows) and gene-level fields (split rows)."""
    t = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, low_memory=False)
    if "ID" not in t.columns or "Annotation_mode" not in t.columns:
        raise SystemExit("AnnotSV table: missing ID or Annotation_mode column")
    full = t[t["Annotation_mode"] == "full"].drop_duplicates("ID").set_index("ID")
    split = t[t["Annotation_mode"] == "split"]
    out = {}
    for vid, r in full.iterrows():
        d = {"acmg_class": r.get("ACMG_class", ""), "annotsv_score": r.get("AnnotSV_ranking_score", "")}
        for k in ("loss", "gain", "ins", "inv"):
            d[f"B_{k}_AFmax"] = r.get(f"B_{k}_AFmax", "")
            src = [x for x in re.split(r"[;,]", r.get(f"B_{k}_source", "")) if x]
            d[f"B_{k}_source"] = ",".join(sorted(set(benign_source_name(x) for x in src)))
        d["p_phen"] = ";".join(x for x in (r.get("P_loss_phen", ""), r.get("P_gain_phen", "")) if x)[:300]
        out[vid] = d
    if len(split) and "Gene_name" in split.columns:
        for vid, g in split.groupby("ID"):
            d = out.setdefault(vid, {})
            if "OMIM_morbid" in g.columns:
                d["omim_morbid_genes"] = ",".join(sorted(set(g.loc[g["OMIM_morbid"] == "yes", "Gene_name"])))
            if "OMIM_phenotype" in g.columns:
                d["omim_phenotype"] = "; ".join(sorted(set(x for x in g["OMIM_phenotype"] if x)))[:500]
            # ClinGen score 3 = sufficient evidence of haploinsufficiency / triplosensitivity
            for k, name in (("HI", "clingen_hi"), ("TS", "clingen_ts")):
                if k in g.columns:
                    d[name] = ",".join(sorted(set(gn for gn, v in zip(g["Gene_name"], g[k]) if v == "3")))
    return out


# --------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--vcf", required=True)
    ap.add_argument("--fai", required=True)
    ap.add_argument("--gtf", required=True)
    ap.add_argument("--ccre", default="", help="ENCODE SCREEN cCRE BED (class in the last column)")
    ap.add_argument("--regions", nargs="*", default=[], help="name=bed (column 4 = label)")
    ap.add_argument("--masks", nargs="*", default=[], help="name=bed (column 4 = label); repeats, blacklists")
    ap.add_argument("--links", nargs="*", default=[], help="name=bed (column 4 = target gene)")
    ap.add_argument("--scores", nargs="*", default=[],
                    help="name=bed (column 4 = score, optional column 5 = variant id); e.g. ChromBPNet logFC")
    ap.add_argument("--sv-freq", nargs="*", default=[],
                    help="name=tsv (svfreq_from_vcf.py output): population SV allele frequencies, e.g. CoLoRSdb")
    ap.add_argument("--ref-diffs", nargs="*", default=[],
                    help="name=tsv (chain_ref_diffs.py output): differences between hg38 and another assembly; "
                         "an SV matching one carries that assembly's reference allele")
    ap.add_argument("--pseudo", nargs="*", default=[],
                    help="name=sv_category.tsv from sv_pseudoreads.py (long_read_GRCh38_vs_CHM13): per-SV category of "
                         "the pseudo-read alignment to the other assembly; needs --pseudo-meta with the same name")
    ap.add_argument("--pseudo-meta", nargs="*", default=[],
                    help="name=meta.tsv from sv_pseudoreads.py: maps its sv_id to the VCF ID")
    ap.add_argument("--freq-overlap", type=float, default=0.5, help="DEL/DUP/INV: min reciprocal overlap")
    ap.add_argument("--freq-refdist", type=int, default=500, help="INS: max distance (bp)")
    ap.add_argument("--freq-pctsize", type=float, default=0.5, help="INS: min size ratio")
    ap.add_argument("--gene-lists", nargs="*", default=[], help="name=file (one gene per line)")
    ap.add_argument("--annotsv", default="")
    ap.add_argument("--gaps", default="", help="BED of assembly gaps, avoided in the random placements")
    ap.add_argument("--gap-flank", type=int, default=-1,
                    help="add the mask 'AssemblyGap' = gaps extended by this many bp (negative: off)")
    ap.add_argument("--problem-masks", default="",
                    help="comma-separated mask names whose union is reported as hg38_problem")
    ap.add_argument("--promoter-up", type=int, default=2000)
    ap.add_argument("--promoter-down", type=int, default=500)
    ap.add_argument("--hc-min-callers", type=int, default=2)
    ap.add_argument("--flags", action="store_true", help="add the RARE and CANDIDATE flags and the candidate table")
    ap.add_argument("--rare-af", type=float, default=0.01)
    ap.add_argument("--max-carriers", type=int, default=2)
    ap.add_argument("--n-shuffle", type=int, default=10)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--cohort", required=True)
    ap.add_argument("--outdir", default=".")
    a = ap.parse_args()

    out = Path(a.outdir)
    (out / "tables").mkdir(parents=True, exist_ok=True)
    masks = kv_arg(a.masks, "masks")
    regions, links, gene_lists = kv_arg(a.regions, "regions"), kv_arg(a.links, "links"), kv_arg(a.gene_lists, "gene-lists")

    genome = Genome(a.fai)
    sv, samples, header = read_vcf(a.vcf, a.hc_min_callers)
    sv = sv[sv["chrom"].isin(genome.offset)].reset_index(drop=True)
    qs = genome.lin(sv["chrom"], sv["qs"])
    qe = genome.lin(sv["chrom"], sv["qe"])
    print(f"{len(sv)} SVs, {int(sv['hc'].sum())} HC, {len(samples)} samples")

    # --- features ---------------------------------------------------------------------
    genes, reg = read_gtf(a.gtf, a.promoter_up, a.promoter_down)
    feats = {cat: Features(genome, *reg[cat][:3], reg[cat][3]) for cat in REGION_ORDER if cat in reg}
    gch, gs, ge, gstr, gname, gtype = zip(*genes)
    keep_g = [t in ("protein_coding", "lncRNA") for t in gtype]
    gene_feat = Features(genome, [c for c, k in zip(gch, keep_g) if k], [x for x, k in zip(gs, keep_g) if k],
                         [x for x, k in zip(ge, keep_g) if k],
                         [(n, t, s_, e_) for n, t, s_, e_, k in zip(gname, gtype, gs, ge, keep_g) if k])
    pc = [(c, (s_ if st == "+" else e_ - 1), n) for c, s_, e_, st, n, t in genes if t == "protein_coding" and c in genome.offset]
    tss_lin = genome.lin([p[0] for p in pc], [p[1] for p in pc])
    o = np.argsort(tss_lin)
    tss_lin, tss_name = tss_lin[o], np.array([p[2] for p in pc], dtype=object)[o]

    ccre = None
    if a.ccre:
        ch, s, e, _ = read_bed(a.ccre)
        last = []
        with op(a.ccre) as fh:
            for line in fh:
                if line.strip() and not line.startswith("#"):
                    last.append(line.rstrip("\n").split("\t")[-1].split(",")[0])
        ccre = Features(genome, ch, s, e, last)
        ccre_classes = sorted(set(last))
    extra = {n: Features(genome, *read_bed(p)) for n, p in regions}
    mask_sets = {n: Features(genome, *read_bed(p)) for n, p in masks}
    clash = set(extra) & set(mask_sets)
    if clash:
        raise SystemExit(f"names used both in --regions and --masks: {clash}")
    if a.gaps and a.gap_flank >= 0:
        ch, s0, e0, _ = read_bed(a.gaps)
        mask_sets["AssemblyGap"] = Features(genome, ch, [max(0, x - a.gap_flank) for x in s0],
                                            [min(genome.length.get(c, y) , y + a.gap_flank) for c, y in zip(ch, e0)],
                                            [f"N-gap ±{a.gap_flank // 1000} kb" if a.gap_flank >= 1000 else "N-gap"] * len(ch))
    problem = [n for n in a.problem_masks.split(",") if n and n in mask_sets]
    if problem:
        ps_ = np.concatenate([mask_sets[n].ms for n in problem])
        pe_ = np.concatenate([mask_sets[n].me for n in problem])
        union = Features.__new__(Features)
        union.ms, union.me = merge(ps_, pe_)
    allsets = {**extra, **mask_sets}
    link = {n: Features(genome, *read_bed(p, 3, 4)) for n, p in links}
    freq_sets, freq_pops = {}, {}
    for n, p in kv_arg(a.sv_freq, "sv-freq"):
        t_ = pd.read_csv(p, sep="\t", dtype={"chrom": str, "svtype": str, "id": str})
        t_ = t_[t_["chrom"].isin(genome.offset)].reset_index(drop=True)
        pcols = [c for c in t_.columns if c.startswith("af_")]
        grp = {}
        for g_, sub in t_.groupby(np.where(t_["svtype"].isin(["INS", "DUP"]), "INS", t_["svtype"])):
            sub = sub.reset_index(drop=True)
            st = sub["start"].to_numpy(np.int64)
            en = np.where(g_ == "INS", st + 1, np.maximum(sub["end"].to_numpy(np.int64), st + 1))
            grp[g_] = (Features(genome, sub["chrom"].tolist(), st, en, np.arange(len(sub))),
                       sub["svlen"].to_numpy(float), sub["af"].to_numpy(float), sub["id"].to_numpy(object),
                       genome.lin(sub["chrom"], st), genome.lin(sub["chrom"], en),
                       {c[3:]: pd.to_numeric(sub[c], errors="coerce").to_numpy(float) for c in pcols})
        freq_sets[n] = grp
        freq_pops[n] = [c[3:] for c in pcols]
        print(f"sv-freq {n}: {len(t_):,} SVs" + (f"; ancestry AFs: {', '.join(freq_pops[n])}" if pcols else ""))
    ref_sets = {}
    for n, p in kv_arg(a.ref_diffs, "ref-diffs"):
        t_ = pd.read_csv(p, sep="\t", dtype={"chrom": str, "svtype": str, "id": str})
        t_ = t_[t_["chrom"].isin(genome.offset)].reset_index(drop=True)
        grp = {}
        for g_, sub in t_.groupby(np.where(t_["svtype"].isin(["INS", "DUP"]), "INS", t_["svtype"])):
            sub = sub.reset_index(drop=True)
            st = sub["start"].to_numpy(np.int64)
            en = np.where(g_ == "INS", st + 1, np.maximum(sub["end"].to_numpy(np.int64), st + 1))
            grp[g_] = (Features(genome, sub["chrom"].tolist(), st, en, np.arange(len(sub))),
                       sub["svlen"].to_numpy(float), sub["id"].to_numpy(object),
                       genome.lin(sub["chrom"], st), genome.lin(sub["chrom"], en))
        ref_sets[n] = grp
        print(f"ref-diffs {n}: {len(t_):,} differences ({(t_['svtype'] == 'DEL').sum():,} DEL, {(t_['svtype'] == 'INS').sum():,} INS)")
    pseudo_sets = {}
    metas = dict(kv_arg(a.pseudo_meta, "pseudo-meta"))
    for n, p in kv_arg(a.pseudo, "pseudo"):
        if n not in metas:
            raise SystemExit(f"--pseudo {n}: missing --pseudo-meta {n}=<label>.meta.tsv")
        cat = pd.read_csv(p, sep="\t", dtype=str)
        mt = pd.read_csv(metas[n], sep="\t", usecols=["sv_id", "vcf_id"], dtype=str).drop_duplicates("sv_id")
        cat = cat.merge(mt, on="sv_id", how="left").dropna(subset=["vcf_id"]).drop_duplicates("vcf_id")
        pseudo_sets[n] = cat.set_index("vcf_id")[["category", "alt_in_chm13", "ref_in_chm13"]]
        print(f"pseudo {n}: {len(cat):,} SVs with a category ({cat.category.value_counts().to_dict()})")
    score_sets = {}
    for n, p in kv_arg(a.scores, "scores"):
        ch, s0, e0, lab = read_bed(p, 3, 4)          # label = 'score@id' (or 'score')
        score_sets[n] = Features(genome, ch, s0, e0, lab)
        print(f"scores {n}: {len(score_sets[n]):,} variants")
    glist = {n: set(x.strip().split("\t")[0] for x in op(p) if x.strip() and not x.startswith("#")) for n, p in gene_lists}
    # gene-list symbols that cannot match: absent from the GTF (old aliases, other naming) or of a
    # gene type other than protein_coding/lncRNA (only these are reported as overlapped genes)
    gtf_type = {}
    for g_, t_ in zip(gname, gtype):
        gtf_type.setdefault(g_, t_)
    unmatched = []
    for n, gl in glist.items():
        missing = sorted(g_ for g_ in gl if g_ not in gtf_type)
        other = sorted(g_ for g_ in gl if g_ in gtf_type and gtf_type[g_] not in ("protein_coding", "lncRNA"))
        unmatched += [dict(gene_list=n, gene=g_, problem="not in GTF (old alias?)") for g_ in missing]
        unmatched += [dict(gene_list=n, gene=g_, problem=f"gene type {gtf_type[g_]}") for g_ in other]
        if missing or other:
            print(f"WARNING gene list {n}: {len(missing)} of {len(gl)} symbols not in the GTF"
                  + (f" ({', '.join(missing[:15])}{', ...' if len(missing) > 15 else ''})" if missing else "")
                  + (f"; {len(other)} not protein-coding/lncRNA" if other else ""))
    pd.DataFrame(unmatched, columns=["gene_list", "gene", "problem"]).to_csv(
        out / "tables" / "annot_gene_list_unmatched.tsv", sep="\t", index=False)

    # --- region category (vectorised) ------------------------------------------------
    def categorise(qs_, qe_):
        cat = np.array(["intergenic"] * len(qs_), dtype=object)
        done = np.zeros(len(qs_), dtype=bool)
        hits = {}
        for c in REGION_ORDER[:-1]:
            if c not in feats:
                continue
            h = feats[c].any_overlap(qs_, qe_)
            hits[c] = h
            sel = h & ~done
            cat[sel] = c
            done |= h
        return cat, hits

    sv["region"], _ = categorise(qs, qe)

    # --- per-SV details ---------------------------------------------------------------
    cols = defaultdict(list)
    for i in range(len(sv)):
        s_, e_, t = qs[i], qe[i], sv.at[i, "svtype"]
        g = gene_feat.query(s_, e_)
        names = sorted(set(x[0] for x in g))
        cols["genes"].append(",".join(names))
        cds_g = sorted(set(feats["coding_exon"].query(s_, e_))) if "coding_exon" in feats else []
        cols["genes_cds"].append(",".join(cds_g))
        prom_g = sorted(set(feats["promoter"].query(s_, e_))) if "promoter" in feats else []
        cols["genes_promoter"].append(",".join(prom_g))
        if t in ("DEL", "DUP"):
            off = genome.offset[sv.at[i, "chrom"]]
            whole = sorted(set(x[0] for x in g if off + x[2] >= s_ and off + x[3] <= e_))
        else:
            whole = []
        cols["genes_whole"].append(",".join(whole))
        if len(tss_lin):
            j = np.searchsorted(tss_lin, s_)
            cand = [k for k in (j - 1, j) if 0 <= k < len(tss_lin)]
            d = [0 if s_ <= tss_lin[k] < e_ else min(abs(tss_lin[k] - s_), abs(tss_lin[k] - (e_ - 1))) for k in cand]
            k = cand[int(np.argmin(d))]
            same_chrom = genome.offset[sv.at[i, "chrom"]] <= tss_lin[k] < genome.offset[sv.at[i, "chrom"]] + genome.length[sv.at[i, "chrom"]]
            cols["nearest_gene"].append(tss_name[k] if same_chrom else "")
            cols["nearest_gene_dist"].append(int(min(d)) if same_chrom else np.nan)
        else:
            cols["nearest_gene"].append("")
            cols["nearest_gene_dist"].append(np.nan)
        if ccre is not None:
            c = ccre.query(s_, e_)
            cols["ccre_n"].append(len(c))
            cols["ccre_classes"].append(",".join(sorted(set(c))))
        for n, fe in allsets.items():
            lab = fe.query(s_, e_)
            cols[f"{n}_n"].append(len(lab))
            labs = sorted(set(x for x in lab if x))
            cols[f"{n}_labels"].append(",".join(labs[:50]) + (",..." if len(labs) > 50 else ""))
        for n, grp in freq_sets.items():
            g_ = "INS" if t in ("INS", "DUP") else t
            best, bid, nm, jbest = None, "", 0, None
            if g_ in grp:
                fe, flen, faf, fid, fs, fe_, fpop = grp[g_]
                size = max(1, int(sv.at[i, "size"]))
                if g_ == "INS":
                    cand = fe.query(s_ - a.freq_refdist, s_ + a.freq_refdist + 1)
                    ok = [j for j in cand if abs(fs[j] - s_) <= a.freq_refdist
                          and min(size, flen[j]) / max(size, flen[j], 1) >= a.freq_pctsize]
                else:
                    cand = fe.query(s_, e_)
                    ok = [j for j in cand
                          if (min(e_, fe_[j]) - max(s_, fs[j])) / max(e_ - s_, fe_[j] - fs[j], 1) >= a.freq_overlap]
                nm = len(ok)
                if ok:
                    j = max(ok, key=lambda k: faf[k])
                    best, bid, jbest = float(faf[j]), str(fid[j]), j
            cols[f"{n}_af"].append(best if best is not None else np.nan)
            cols[f"{n}_n_match"].append(nm)
            cols[f"{n}_match"].append(bid)
            for pop in freq_pops[n]:      # ancestry AFs of the same matching SV
                cols[f"{n}_af_{pop}"].append(float(fpop[pop][jbest]) if jbest is not None else np.nan)
        for n, grp in ref_sets.items():
            g_ = "INS" if t in ("INS", "DUP") else t
            ok = []
            if g_ in grp:
                fe, flen, fid, fs, fe_ = grp[g_]
                size = max(1, int(sv.at[i, "size"]))
                if g_ == "INS":
                    cand = fe.query(s_ - a.freq_refdist, s_ + a.freq_refdist + 1)
                    ok = [j for j in cand if abs(fs[j] - s_) <= a.freq_refdist
                          and min(size, flen[j]) / max(size, flen[j], 1) >= a.freq_pctsize]
                else:
                    cand = fe.query(s_, e_)
                    ok = [j for j in cand
                          if (min(e_, fe_[j]) - max(s_, fs[j])) / max(e_ - s_, fe_[j] - fs[j], 1) >= a.freq_overlap]
            cols[f"{n}_ref"].append(bool(ok))
            cols[f"{n}_ref_match"].append(",".join(sorted(set(str(fid[j]) for j in ok))[:5]))
        for n, fe in score_sets.items():
            hits = fe.query(s_, e_)
            best, ids = None, set()
            for x in hits:
                v, _, vid = x.partition("@")
                ids.add(vid or x)
                try:
                    v = float(v)
                except ValueError:
                    continue
                if best is None or abs(v) > abs(best):
                    best = v
            cols[f"{n}_n"].append(len(ids))
            cols[f"{n}_max_logfc"].append(round(best, 4) if best is not None else np.nan)
        targets_all = set()
        for n, fe in link.items():
            hits = set(x for x in fe.query(s_, e_) if x)
            tg = sorted(set(x.split("@")[0] for x in hits))
            ct = sorted(set(x.split("@")[1] for x in hits if "@" in x))
            targets_all |= set(tg)
            cols[f"{n}_genes"].append(",".join(tg))
            cols[f"{n}_celltypes"].append(",".join(ct))
            gct = sorted(hits)
            cols[f"{n}_gene_celltypes"].append(",".join(gct[:200]) + (",..." if len(gct) > 200 else ""))
        for n, gl in glist.items():
            cols[f"{n}_hit"].append(",".join(sorted(gl & set(names))))
            if link:
                cols[f"{n}_via_links"].append(",".join(sorted(gl & targets_all)))
    for k, v in cols.items():
        sv[k] = v
    for n, fe in allsets.items():
        sv[f"{n}_frac"] = np.round(covered_fraction(fe.ms, fe.me, qs, qe), 3)
    if problem:
        hit = np.array([[sv.at[i, f"{n}_n"] > 0 for n in problem] for i in range(len(sv))]).reshape(len(sv), len(problem))
        sv["hg38_problem_n"] = hit.sum(axis=1)
        sv["hg38_problem_labels"] = [",".join(n for n, h in zip(problem, row) if h) for row in hit]
        sv["hg38_problem_frac"] = np.round(covered_fraction(union.ms, union.me, qs, qe), 3)
    sv["nearest_gene_dist"] = sv["nearest_gene_dist"].astype("Int64")
    # pseudo-read categories (by VCF ID); empty = not evaluated (not in that VCF, > 100 kb, ...)
    for n, t_ in pseudo_sets.items():
        sv[f"{n}_category"] = sv["id"].map(t_["category"]).fillna("")
        for c in ("alt_in_chm13", "ref_in_chm13"):
            sv[f"{n}_{c}"] = pd.to_numeric(sv["id"].map(t_[c]), errors="coerce").astype("Int64")
        print(f"pseudo {n}: {int((sv[f'{n}_category'] != '').sum()):,} of {len(sv):,} SVs annotated")

    # --- AnnotSV ------------------------------------------------------------------------
    if a.annotsv:
        ann = read_annotsv(a.annotsv)
        afkey = {"DEL": "B_loss_AFmax", "DUP": "B_gain_AFmax", "INS": "B_ins_AFmax", "INV": "B_inv_AFmax"}
        sv["acmg_class"] = [ann.get(v, {}).get("acmg_class", "") for v in sv["id"]]
        sv["annotsv_score"] = [ann.get(v, {}).get("annotsv_score", "") for v in sv["id"]]
        af = []
        for v, t in zip(sv["id"], sv["svtype"]):
            x = ann.get(v, {}).get(afkey.get(t, ""), "")
            try:
                af.append(float(x))
            except ValueError:
                af.append(np.nan)
        sv["benign_sv_afmax"] = af
        skey = {"DEL": "B_loss_source", "DUP": "B_gain_source", "INS": "B_ins_source", "INV": "B_inv_source"}
        sv["benign_sv_source"] = [ann.get(v, {}).get(skey.get(t, ""), "") for v, t in zip(sv["id"], sv["svtype"])]
        for k in ("omim_morbid_genes", "omim_phenotype", "clingen_hi", "clingen_ts", "p_phen"):
            sv[k] = [ann.get(v, {}).get(k, "") for v in sv["id"]]
        print(f"AnnotSV: {sum(v in ann for v in sv['id'])} of {len(sv)} SVs annotated")

    # --- candidates -----------------------------------------------------------------------
    rare = sv["n_carriers"] <= a.max_carriers
    for c in ["benign_sv_afmax"] + [f"{n}_af" for n in freq_sets]:
        if c in sv:
            rare &= sv[c].isna() | (sv[c] < a.rare_af)
    func = sv["region"].isin(["coding_exon", "utr5", "utr3", "promoter", "ncRNA_exon"])
    if "ccre_n" in sv:
        func |= sv["ccre_n"] > 0
    for n in extra:
        func |= sv[f"{n}_n"] > 0
    for n in glist:
        func |= sv[f"{n}_hit"] != ""
    sv["rare"] = rare if a.flags else False
    sv["candidate"] = (sv["hc"] & rare & func) if a.flags else False

    # --- outputs: table -----------------------------------------------------------------
    first = ["id", "chrom", "pos", "end", "svtype", "size", "supp", "callers", "hc", "rep_caller", "svclaim",
             "n_carriers", "n_carriers_hc", "cohort_af", "region"]
    table = sv.drop(columns=["_line", "qs", "qe"] + ([] if a.flags else ["rare", "candidate"]))
    table = table[first + [c for c in table.columns if c not in first]]
    table.to_csv(out / f"{a.cohort}.sv_annotation.tsv.gz", sep="\t", index=False, compression="gzip")
    if a.flags:
        table[table["candidate"]].sort_values(["chrom", "pos"]).to_csv(out / "tables" / "annot_candidates.tsv", sep="\t", index=False)

    # --- outputs: annotated VCFs ------------------------------------------------------------
    info_def = [("REGION", "1", "String", "Most severe genomic region (GENCODE canonical transcripts): " + ",".join(REGION_ORDER)),
                ("GENES", ".", "String", "Protein-coding/lncRNA genes overlapped"),
                ("GENES_CDS", ".", "String", "Genes whose coding exons are overlapped"),
                ("GENES_PROMOTER", ".", "String", "Genes whose promoter (canonical TSS) is overlapped"),
                ("GENES_WHOLE", ".", "String", "Genes fully contained in the DEL/DUP"),
                ("NEAREST_GENE", "1", "String", "Nearest protein-coding TSS"),
                ("NEAREST_GENE_DIST", "1", "Integer", "Distance to the nearest protein-coding TSS")]
    vcf_cols = [("REGION", "region"), ("GENES", "genes"), ("GENES_CDS", "genes_cds"), ("GENES_PROMOTER", "genes_promoter"), ("GENES_WHOLE", "genes_whole"),
                ("NEAREST_GENE", "nearest_gene"), ("NEAREST_GENE_DIST", "nearest_gene_dist")]
    if ccre is not None:
        info_def += [("CCRE_N", "1", "Integer", "ENCODE cCREs overlapped"), ("CCRE_CLASSES", ".", "String", "ENCODE cCRE classes overlapped")]
        vcf_cols += [("CCRE_N", "ccre_n"), ("CCRE_CLASSES", "ccre_classes")]
    for n in allsets:
        info_def += [(f"{n.upper()}_N", "1", "Integer", f"{n} elements overlapped"),
                     (f"{n.upper()}_LABELS", ".", "String", f"{n} labels overlapped"),
                     (f"{n.upper()}_FRAC", "1", "Float", f"Fraction of the SV covered by {n} (insertions: 1 if inside)")]
        vcf_cols += [(f"{n.upper()}_N", f"{n}_n"), (f"{n.upper()}_LABELS", f"{n}_labels"), (f"{n.upper()}_FRAC", f"{n}_frac")]
    if problem:
        info_def += [("HG38_PROBLEM", ".", "String", "hg38-problematic region sets overlapped: " + ",".join(problem)),
                     ("HG38_PROBLEM_FRAC", "1", "Float", "Fraction of the SV covered by any hg38-problematic region")]
        vcf_cols += [("HG38_PROBLEM", "hg38_problem_labels"), ("HG38_PROBLEM_FRAC", "hg38_problem_frac")]
    for n in link:
        info_def += [(f"{n.upper()}_GENES", ".", "String", f"Target genes of {n} elements overlapped"),
                     (f"{n.upper()}_CELLTYPES", ".", "String", f"Cell types of the {n} links of the elements overlapped")]
        vcf_cols += [(f"{n.upper()}_GENES", f"{n}_genes"), (f"{n.upper()}_CELLTYPES", f"{n}_celltypes")]
    for n in freq_sets:
        info_def += [(f"{n.upper()}_AF", "1", "Float", f"{n}: allele frequency of the matching SV (highest if several)"),
                     (f"{n.upper()}_ID", "1", "String", f"{n}: ID of that SV")]
        vcf_cols += [(f"{n.upper()}_AF", f"{n}_af"), (f"{n.upper()}_ID", f"{n}_match")]
        for pop in freq_pops[n]:
            info_def += [(f"{n.upper()}_AF_{pop.upper()}", "1", "Float", f"{n}: {pop} allele frequency of that SV")]
            vcf_cols += [(f"{n.upper()}_AF_{pop.upper()}", f"{n}_af_{pop}")]
    for n in ref_sets:
        info_def += [(f"{n.upper()}_REF", "0", "Flag", f"SV matches a reference difference between hg38 and {n}: the sample carries the {n} reference allele"),
                     (f"{n.upper()}_REF_ID", ".", "String", f"Matching hg38-{n} reference differences")]
        vcf_cols += [(f"{n.upper()}_REF_ID", f"{n}_ref_match")]
    for n in pseudo_sets:
        info_def += [(f"{n.upper()}", "1", "String", f"{n}: pseudo-read alignment category (chm13_has_alt, novel_vs_both, "
                      "chm13_diff_allele, both_supported, maps_elsewhere, unresolved)")]
        vcf_cols += [(f"{n.upper()}", f"{n}_category")]
    for n in score_sets:
        info_def += [(f"{n.upper()}_N", "1", "Integer", f"{n}: number of scored variants inside the SV"),
                     (f"{n.upper()}_MAX_LOGFC", "1", "Float", f"{n}: score (logFC) of largest absolute value, sign kept")]
        vcf_cols += [(f"{n.upper()}_N", f"{n}_n"), (f"{n.upper()}_MAX_LOGFC", f"{n}_max_logfc")]
    for n in glist:
        info_def += [(f"GL_{n.upper()}", ".", "String", f"Genes of list {n} overlapped")]
        vcf_cols += [(f"GL_{n.upper()}", f"{n}_hit")]
    if "acmg_class" in sv:
        info_def += [("ACMG_CLASS", "1", "String", "AnnotSV ACMG class (1 benign .. 5 pathogenic)"),
                     ("BENIGN_SV_AFMAX", "1", "Float", "AnnotSV: max AF of matching benign SVs of the same type (gnomAD-SV r4, CMRI, PacBio-CoLoRS, HPRC, DGV, 1000G...; common SVs only)"),
                     ("BENIGN_SV_SOURCE", ".", "String", "AnnotSV: sources of the matching benign SVs"),
                     ("OMIM_MORBID_GENES", ".", "String", "AnnotSV: OMIM morbid genes overlapped")]
        vcf_cols += [("ACMG_CLASS", "acmg_class"), ("BENIGN_SV_AFMAX", "benign_sv_afmax"), ("BENIGN_SV_SOURCE", "benign_sv_source"), ("OMIM_MORBID_GENES", "omim_morbid_genes")]
    if a.flags:
        info_def += [("RARE", "0", "Flag", f"<= {a.max_carriers} carriers in the cohort, and benign-SV AF and population AF < {a.rare_af} (or absent)"),
                     ("CANDIDATE", "0", "Flag", "HC, rare and functional (exonic/UTR/promoter, cCRE, extra region or gene list)")]

    def fmt(v):
        if v is None or v is pd.NA or (isinstance(v, float) and np.isnan(v)) or v == "":
            return None
        if isinstance(v, (float, np.floating)):
            v = int(v) if float(v).is_integer() else f"{v:.4g}"
        return re.sub(r"[;=\s]", "_", str(v))

    hdr_extra = [f'##INFO=<ID={i},Number={n},Type={t},Description="{d}">\n' for i, n, t, d in info_def]
    for name, mask in (("consensus_joint_sv", np.ones(len(sv), dtype=bool)), ("hc_consensus_joint_sv", sv["hc"].values)):
        with open(out / f"{a.cohort}.{name}.annotated.vcf", "w") as o:
            o.writelines(header[:-1] + hdr_extra + [header[-1]])
            for i in np.where(mask)[0]:
                f = sv.at[i, "_line"].rstrip("\n").split("\t")
                add = [f"{k}={x}" for k, c in vcf_cols if (x := fmt(sv.at[i, c])) is not None]
                add += [f"{n.upper()}_REF" for n in ref_sets if sv.at[i, f"{n}_ref"]]
                if sv.at[i, "rare"]:
                    add.append("RARE")
                if sv.at[i, "candidate"]:
                    add.append("CANDIDATE")
                f[7] = f[7] + (";" + ";".join(add) if add else "")
                o.write("\t".join(f) + "\n")

    # --- enrichment vs random placement ---------------------------------------------------------
    rng = np.random.default_rng(a.seed)
    gap_s, gap_e = np.array([], dtype=np.int64), np.array([], dtype=np.int64)
    if a.gaps:
        ch, s, e, _ = read_bed(a.gaps)
        gap_s, gap_e = merge(genome.lin(ch, s), genome.lin(ch, e))
    chrom_off = np.array([genome.offset[c] for c in sv["chrom"]], dtype=np.int64)
    chrom_len = np.array([genome.length[c] for c in sv["chrom"]], dtype=np.int64)
    width = (qe - qs).astype(np.int64)

    def place():
        ps = np.empty(len(sv), dtype=np.int64)
        todo = np.arange(len(sv))
        for _ in range(50):
            span = np.maximum(chrom_len[todo] - width[todo], 1)
            ps[todo] = chrom_off[todo] + (rng.random(len(todo)) * span).astype(np.int64)
            bad = any_overlap(gap_s, gap_e, ps[todo], ps[todo] + width[todo])
            todo = todo[bad]
            if not len(todo):
                break
        return ps, ps + width

    feature_sets = [(c, feats[c]) for c in REGION_ORDER[:-1] if c in feats]
    if ccre is not None:
        for cl in ccre_classes:
            sel = ccre.payload == cl
            fs = Features.__new__(Features)
            fs.ms, fs.me = merge(ccre.s[sel], ccre.e[sel])
            feature_sets.append((f"cCRE:{cl}", fs))
        feature_sets.append(("cCRE:any", ccre))
    for n, fe in allsets.items():
        feature_sets.append((n, fe))
    if problem:
        feature_sets.append(("hg38_problem", union))

    groups = {"all": np.ones(len(sv), dtype=bool), "hc": sv["hc"].values}
    types = {"all types": np.ones(len(sv), dtype=bool)}
    types.update({t: (sv["svtype"] == t).values for t in TYPES if (sv["svtype"] == t).any()})
    obs = {name: fs.any_overlap(qs, qe) for name, fs in feature_sets}
    obs_region = sv["region"].values
    sims = []
    for _ in range(a.n_shuffle):
        rs, re_ = place()
        cat_r, _ = categorise(rs, re_)
        sims.append(({name: fs.any_overlap(rs, re_) for name, fs in feature_sets}, cat_r))
    enr = []
    for gname, gm in groups.items():
        for tname, tm in types.items():
            m = gm & tm
            n = int(m.sum())
            if n == 0:
                continue
            rows = [(name, "overlap", obs[name][m].mean(), [s_[0][name][m].mean() for s_ in sims]) for name, _ in feature_sets]
            rows += [(c, "region", (obs_region[m] == c).mean(), [(s_[1][m] == c).mean() for s_ in sims]) for c in REGION_ORDER]
            for feat, kind, o_, ex in rows:
                ex = np.array(ex) if ex else np.array([np.nan])
                mu = float(np.nanmean(ex))
                enr.append(dict(set=gname, svtype=tname, n_svs=n, feature=feat, kind=kind, observed=round(float(o_), 5),
                                expected=round(mu, 5), expected_lo=round(float(np.nanmin(ex)), 5),
                                expected_hi=round(float(np.nanmax(ex)), 5),
                                ratio=round(float(o_) / mu, 3) if mu > 0 else np.nan))
    pd.DataFrame(enr).to_csv(out / "tables" / "annot_enrichment.tsv", sep="\t", index=False)

    # --- per-sample counts -----------------------------------------------------------------
    pcount = Counter()
    for col, st in (("carriers", "consensus"), ("carriers_hc", "hc_consensus")):
        for car, reg_, t, cand in zip(sv[col], sv["region"], sv["svtype"], sv["candidate"]):
            for s_ in car.split(",") if car else []:
                pcount[(s_, st, t, reg_, bool(cand and st == "hc_consensus"))] += 1
    pd.DataFrame([dict(sample=k[0], set=k[1], svtype=k[2], region=k[3], candidate=k[4], n=v) for k, v in pcount.items()]) \
        .to_csv(out / "tables" / "annot_sample_counts.tsv", sep="\t", index=False)

    summary = dict(cohort=a.cohort, samples=samples, flags=a.flags, n_svs=len(sv), n_hc=int(sv["hc"].sum()),
                   n_rare_hc=int((sv["hc"] & sv["rare"]).sum()), n_candidates=int(sv["candidate"].sum()),
                   region_counts=sv["region"].value_counts().to_dict(),
                   resources=dict(gtf=a.gtf, ccre=a.ccre, regions=dict(regions), masks=dict(masks), links=dict(links), scores=dict(kv_arg(a.scores, "scores")), sv_freq=dict(kv_arg(a.sv_freq, "sv-freq")),
                                  gene_lists=dict(gene_lists), annotsv=bool(a.annotsv)),
                   extra_regions=list(extra), masks=list(mask_sets) + (["hg38_problem"] if problem else []),
                   problem_masks=problem, links=list(link), gene_lists=list(glist), gene_list_sizes={n: len(g_) for n, g_ in glist.items()},
                   scores=list(score_sets), sv_freq=list(freq_sets), sv_freq_pops=freq_pops, ref_diffs=list(ref_sets), pseudo=list(pseudo_sets),
                   params=dict(promoter_up=a.promoter_up, promoter_down=a.promoter_down, rare_af=a.rare_af,
                               max_carriers=a.max_carriers, n_shuffle=a.n_shuffle, hc_min_callers=a.hc_min_callers,
                               freq_overlap=a.freq_overlap, freq_refdist=a.freq_refdist, freq_pctsize=a.freq_pctsize))
    (out / "tables" / "annot_summary.json").write_text(json.dumps(summary, indent=2, default=str))
    print(json.dumps({k: summary[k] for k in ("n_svs", "n_hc", "n_rare_hc", "n_candidates", "region_counts")}, indent=2))


if __name__ == "__main__":
    main()
