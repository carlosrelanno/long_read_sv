#!/usr/bin/env python3
"""
Build the cohort consensus SV call sets from the truvari collapse clusters.

  <cohort>.consensus_joint_sv.vcf     every merged SV (found by >= 1 caller)
  <cohort>.hc_consensus_joint_sv.vcf  merged SVs found by >= --hc-min-callers callers

One record per merged SV. The record (position, alleles, size) comes from the highest-priority
caller that detects it (--priority, sawfish first by default).

INFO
  SUPP          number of callers that detect the SV (in any sample)
  SUPP_CALLERS  which callers
  REP_CALLER    caller whose record is reported
  CALLER_IDS    original record ID in each caller (caller:ID)
  SVCLAIM       sawfish evidence (J breakpoint, D depth, DJ both), when the record is sawfish's
FORMAT (per sample)
  GT    genotype from the highest-priority caller that calls the SV in this sample
        (0/0 if callers genotype it as reference, ./. if no caller has a genotype)
  CS    number of callers that call the SV in this sample
  FT    PASS if CS >= --hc-min-callers, otherwise LowSupport
  CGT   genotype from each caller, in the order given in the header

Also writes tables/ for the report.
"""
import argparse
import gzip
import json
import re
from collections import Counter, defaultdict
from pathlib import Path

import pandas as pd


def is_alt(gt):
    return any(a not in (".", "0", "") for a in re.split(r"[/|]", gt))


def is_called(gt):
    return any(a not in (".", "") for a in re.split(r"[/|]", gt))


def read_records(path):
    op = gzip.open if str(path).endswith(".gz") else open
    out = []
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t", 8)
            info = dict(kv.split("=", 1) if "=" in kv else (kv, True) for kv in f[7].split(";"))
            out.append((f[2], info))
    return out


def size_bin(s):
    for edge, lab in [(100, "50–100"), (300, "100–300"), (1_000, "300–1k"), (5_000, "1k–5k"),
                      (10_000, "5k–10k"), (100_000, "10k–100k")]:
        if s < edge:
            return lab
    return ">100k"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sites", required=True)
    ap.add_argument("--kept", required=True)
    ap.add_argument("--removed", required=True)
    ap.add_argument("--fai", required=True)
    ap.add_argument("--cohort", required=True)
    ap.add_argument("--samples", required=True, help="comma-separated sample IDs (samples.tsv order)")
    ap.add_argument("--priority", default="sawfish,pbsv,sniffles")
    ap.add_argument("--hc-min-callers", type=int, default=2)
    ap.add_argument("--outdir", default=".")
    a = ap.parse_args()

    out = Path(a.outdir)
    (out / "tables").mkdir(parents=True, exist_ok=True)

    sites = pd.read_csv(a.sites, sep="\t", dtype=str, keep_default_na=False)
    samples = a.samples.split(",")          # same order as the 'gts' column (samples.tsv order)
    present = list(dict.fromkeys(sites["caller"]))
    prio = [c for c in a.priority.split(",") if c in present] + [c for c in present if c not in a.priority.split(",")]
    rank = {c: i for i, c in enumerate(prio)}

    # --- clusters ----------------------------------------------------------------------
    cluster_of, cid_to_kept = {}, {}
    for rid, info in read_records(a.kept):
        cluster_of[rid] = rid
        if "CollapseId" in info:
            cid_to_kept[info["CollapseId"]] = rid
    for rid, info in read_records(a.removed):
        k = cid_to_kept.get(info.get("MatchId"))
        if k is None:
            raise SystemExit(f"collapse output: {rid} has no kept record (MatchId={info.get('MatchId')})")
        cluster_of[rid] = k
    sites["cluster"] = sites["id"].map(cluster_of).fillna(sites["id"])

    contigs = []
    for line in open(a.fai):
        f = line.split("\t")
        contigs.append((f[0], f[1]))


    # --- build records -----------------------------------------------------------------
    records, cl_rows = [], []
    per_sample = Counter()        # (sample, set, svtype) -> n
    per_sample_cs = Counter()     # (sample, number of callers in the sample, svtype) -> n
    for cl, g in sites.groupby("cluster", sort=False):
        g = g.assign(_r=g["caller"].map(rank)).sort_values("_r")
        g = g.drop_duplicates("caller")            # never more than one per caller (--gt all)
        rep = g.iloc[0]
        by_caller = {r.caller: r for r in g.itertuples()}
        supp_callers = [c for c in prio if c in by_caller]
        gts = {c: by_caller[c].gts.split(",") for c in supp_callers}
        sample_fields, n_called, n_hc = [], 0, 0
        for i, s in enumerate(samples):
            cg = [gts[c][i] if c in gts else "." for c in prio]
            alt_callers = [c for c in prio if c in gts and is_alt(gts[c][i])]
            cs = len(alt_callers)
            if cs:
                gt = gts[alt_callers[0]][i]
            elif any(c in gts and is_called(gts[c][i]) for c in prio):
                gt = "0/0"
            else:
                gt = "./."
            ft = "PASS" if cs >= a.hc_min_callers else "LowSupport"
            sample_fields.append(f"{gt}:{ft}:{cs}:{','.join(cg)}")
            if cs:
                n_called += 1
                per_sample[(s, "consensus", rep.svtype)] += 1
                per_sample_cs[(s, cs, rep.svtype)] += 1
            if cs >= a.hc_min_callers:
                n_hc += 1
        supp = len(supp_callers)
        size = int(rep["size"])
        svlen = -size if rep.svtype == "DEL" else size
        info = [f"SVTYPE={rep.svtype}", f"SVLEN={svlen}", f"END={rep.end if rep.svtype != 'INS' else rep.pos}",
                f"SUPP={supp}", f"SUPP_CALLERS={','.join(supp_callers)}", f"REP_CALLER={rep.caller}",
                "CALLER_IDS=" + ",".join(f"{c}:{by_caller[c].orig_id}" for c in supp_callers)]
        if rep.svclaim:
            info.append(f"SVCLAIM={rep.svclaim}")
        vid = f"{a.cohort}_{rep.caller}_{rep.id.split('_')[-1]}"
        records.append((rep.chrom, int(rep.pos), vid, rep.ref, rep.alt, rep.qual or ".", ";".join(info),
                        sample_fields, supp))
        cl_rows.append({"cluster": vid, "chrom": rep.chrom, "pos": int(rep.pos), "svtype": rep.svtype,
                        "size": size, "size_bin": size_bin(size), "supp": supp,
                        "callers": ",".join(supp_callers), "rep_caller": rep.caller,
                        "svclaim": rep.svclaim, "n_samples_called": n_called, "n_samples_hc": n_hc})
        if supp >= a.hc_min_callers:
            for i, s in enumerate(samples):
                fields = sample_fields[i].split(":")
                if int(fields[2]) >= a.hc_min_callers:
                    per_sample[(s, "hc_consensus", rep.svtype)] += 1

    # --- VCFs ---------------------------------------------------------------------------
    def header(title):
        h = ["##fileformat=VCFv4.2", f"##source=longread_sv consensus ({title})",
             f"##consensus_callers={','.join(prio)}",
             f"##consensus_hc_min_callers={a.hc_min_callers}"]
        h += [f"##contig=<ID={c},length={l}>" for c, l in contigs]
        h += ['##FILTER=<ID=PASS,Description="All filters passed">',
              '##ALT=<ID=DEL,Description="Deletion">', '##ALT=<ID=INS,Description="Insertion">',
              '##ALT=<ID=DUP,Description="Duplication">', '##ALT=<ID=INV,Description="Inversion">',
              '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">',
              '##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Length of the SV (negative for deletions)">',
              '##INFO=<ID=END,Number=1,Type=Integer,Description="End position of the SV">',
              '##INFO=<ID=SUPP,Number=1,Type=Integer,Description="Number of callers detecting the SV in the cohort">',
              '##INFO=<ID=SUPP_CALLERS,Number=.,Type=String,Description="Callers detecting the SV">',
              '##INFO=<ID=REP_CALLER,Number=1,Type=String,Description="Caller whose record is reported">',
              '##INFO=<ID=CALLER_IDS,Number=.,Type=String,Description="Original record ID per caller (caller:ID)">',
              '##INFO=<ID=SVCLAIM,Number=1,Type=String,Description="sawfish evidence: J breakpoint, D depth, DJ both">',
              '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype from the highest-priority caller calling the SV in this sample">',
              f'##FORMAT=<ID=FT,Number=1,Type=String,Description="PASS if called by >= {a.hc_min_callers} callers in this sample, else LowSupport">',
              '##FORMAT=<ID=CS,Number=1,Type=Integer,Description="Number of callers calling the SV in this sample">',
              f'##FORMAT=<ID=CGT,Number=.,Type=String,Description="Genotype from each caller, in this order: {",".join(prio)}">',
              "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples)]
        return "\n".join(h) + "\n"

    for name, keep in [("consensus_joint_sv", lambda r: True),
                       ("hc_consensus_joint_sv", lambda r: r[8] >= a.hc_min_callers)]:
        with open(out / f"{a.cohort}.{name}.vcf", "w") as o:
            o.write(header(name))
            for chrom, pos, vid, ref, alt, qual, info, sf, supp in records:
                if keep((chrom, pos, vid, ref, alt, qual, info, sf, supp)):
                    o.write(f"{chrom}\t{pos}\t{vid}\t{ref}\t{alt}\t{qual}\tPASS\t{info}\tGT:FT:CS:CGT\t"
                            + "\t".join(sf) + "\n")

    # --- tables for the report --------------------------------------------------------
    cl = pd.DataFrame(cl_rows)
    cl.to_csv(out / "tables" / "clusters.tsv", sep="\t", index=False)
    for c in prio:
        sub = sites[sites["caller"] == c]
        for gts, t in zip(sub["gts"], sub["svtype"]):
            for s, g in zip(samples, gts.split(",")):
                if is_alt(g):
                    per_sample[(s, c, t)] += 1
    ps = pd.DataFrame([{"sample": s, "set": st, "svtype": t, "n": n} for (s, st, t), n in per_sample.items()])
    ps.to_csv(out / "tables" / "per_sample_counts.tsv", sep="\t", index=False)
    pd.DataFrame([{"sample": s, "n_callers": k, "svtype": t, "n": n} for (s, k, t), n in per_sample_cs.items()],
                 columns=["sample", "n_callers", "svtype", "n"]) \
        .to_csv(out / "tables" / "per_sample_callers.tsv", sep="\t", index=False)
    summary = {
        "samples": samples, "callers": prio, "hc_min_callers": a.hc_min_callers,
        "sites_per_caller": {c: int((sites["caller"] == c).sum()) for c in prio},
        "consensus_svs": len(cl), "hc_consensus_svs": int((cl["supp"] >= a.hc_min_callers).sum()) if len(cl) else 0,
    }
    (out / "tables" / "summary.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
