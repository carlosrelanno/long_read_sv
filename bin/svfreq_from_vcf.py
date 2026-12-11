#!/usr/bin/env python3
"""
SV sites VCF of a population catalogue (e.g. CoLoRSdb pbsv/jasmine) -> frequency table for the SV
annotation (resource kind 'sv_freq').

Output (TSV, gzip): chrom, start (0-based POS), end, svtype (DEL/INS/DUP/INV), svlen, af, id[, af_<pop>...]
AF: INFO/AF (first ALT); otherwise INFO/AC / INFO/AN; otherwise counted from the genotypes.
Ancestry-specific AFs (--pops auto, the default): every Float INFO field named AF_<pop> or <pop>_AF in the
header (gnomAD-SV v4.1: AF_afr, AF_nfe...; v4.0: afr_AF...), except sex and max strata (XX, XY, MALE,
FEMALE, POPMAX, GRPMAX...), becomes a column af_<pop>. --pops none: global AF only; --pops afr,nfe: those.
BND, CPX, CNV and SVs shorter than --min-size are dropped.

Usage: svfreq_from_vcf.py in.vcf.gz out.tsv.gz [--min-size 50] [--pops auto|none|afr,nfe,...]
Standard library only (runs with the system python3).
"""
import argparse
import gzip
import re

ap = argparse.ArgumentParser()
ap.add_argument("vcf")
ap.add_argument("out")
ap.add_argument("--min-size", type=int, default=50)
ap.add_argument("--pops", default="auto", help="auto (default), none, or comma-separated population codes")
a = ap.parse_args()

SKIP = {"XX", "XY", "MALE", "FEMALE", "POPMAX", "GRPMAX", "FAF95", "FAF99", "HOM", "HET", "HEMI", "ALL", "RAW", "ADJ"}
want = None if a.pops in ("auto", "none") else {x.strip().lower() for x in a.pops.split(",") if x.strip()}


def first_num(x):
    try:
        return float(str(x).split(",")[0])
    except (TypeError, ValueError):
        return None


n_in = n_out = n_noaf = 0
op = gzip.open if a.vcf.endswith(".gz") else open
pops = []                       # (INFO key, population code)
with op(a.vcf, "rt") as fh, gzip.open(a.out, "wt") as o:
    for line in fh:
        if line.startswith("##INFO=<"):
            m = re.match(r"##INFO=<ID=([^,]+),.*Type=Float", line)
            if m and a.pops != "none":
                key = m.group(1)
                pm = re.fullmatch(r"AF_([A-Za-z]+)", key) or re.fullmatch(r"([A-Za-z]+)_AF", key)
                if pm and pm.group(1).upper() not in SKIP and (want is None or pm.group(1).lower() in want):
                    pops.append((key, pm.group(1).lower()))
            continue
        if line.startswith("#"):
            if line.startswith("#CHROM"):
                pops = list(dict((p, k) for k, p in pops).items())          # one key per population
                pops = [(k, p) for p, k in pops]
                o.write("chrom\tstart\tend\tsvtype\tsvlen\taf\tid" + "".join(f"\taf_{p}" for _, p in pops) + "\n")
                if pops:
                    print("ancestry AF fields: " + ", ".join(k for k, _ in pops))
            continue
        n_in += 1
        f = line.rstrip("\n").split("\t")
        if f[6] not in ("PASS", "."):
            continue
        info = {}
        for kv in f[7].split(";"):
            k, _, v = kv.partition("=")
            info[k] = v
        t = info.get("SVTYPE", "").upper()
        t = "DUP" if t.startswith("DUP") else t
        if t not in ("DEL", "INS", "DUP", "INV"):
            continue
        pos = int(f[1])
        svlen = first_num(info.get("SVLEN"))
        end = first_num(info.get("END"))
        if svlen is None or svlen == 0:
            if t != "INS" and end is not None:
                svlen = end - pos
            elif not f[4].startswith("<"):
                svlen = len(f[4].split(",")[0]) - len(f[3])
        if svlen is None:
            continue
        size = abs(int(svlen))
        if size < a.min_size:
            continue
        end = pos if t == "INS" else int(end) if end is not None else pos + size
        af = first_num(info.get("AF"))
        if af is None:
            ac, an = first_num(info.get("AC")), first_num(info.get("AN"))
            if ac is not None and an:
                af = ac / an
        if af is None and len(f) > 9:
            gi = f[8].split(":").index("GT") if "GT" in f[8].split(":") else None
            if gi is not None:
                alle = [x for s in f[9:] for x in re.split(r"[/|]", s.split(":")[gi]) if x not in (".", "")]
                af = sum(x != "0" for x in alle) / len(alle) if alle else None
        if af is None:
            n_noaf += 1
            continue
        vid = f[2] if f[2] != "." else f"{f[0]}:{pos}:{t}:{size}"
        pa = [first_num(info.get(k)) for k, _ in pops]
        o.write(f"{f[0]}\t{pos}\t{end}\t{t}\t{size}\t{af:.6g}\t{vid}"
                + "".join("\t" + ("" if x is None else f"{x:.6g}") for x in pa) + "\n")
        n_out += 1
print(f"{n_in:,} records read, {n_out:,} SVs written" + (f", {n_noaf:,} without allele frequency skipped" if n_noaf else ""))
