#!/usr/bin/env python3
"""
SV sites VCF of a population catalogue (e.g. CoLoRSdb pbsv/jasmine) -> frequency table for the SV
annotation (resource kind 'sv_freq').

Output (TSV, gzip): chrom, start (0-based POS), end, svtype (DEL/INS/DUP/INV), svlen, af, id
AF: INFO/AF (first ALT); otherwise INFO/AC / INFO/AN; otherwise counted from the genotypes.
BND and SVs shorter than --min-size are dropped.

Usage: svfreq_from_vcf.py in.vcf.gz out.tsv.gz [--min-size 50]
Standard library only (runs with the system python3).
"""
import argparse
import gzip
import re

ap = argparse.ArgumentParser()
ap.add_argument("vcf")
ap.add_argument("out")
ap.add_argument("--min-size", type=int, default=50)
a = ap.parse_args()


def first_num(x):
    try:
        return float(str(x).split(",")[0])
    except (TypeError, ValueError):
        return None


n_in = n_out = n_noaf = 0
op = gzip.open if a.vcf.endswith(".gz") else open
with op(a.vcf, "rt") as fh, gzip.open(a.out, "wt") as o:
    o.write("chrom\tstart\tend\tsvtype\tsvlen\taf\tid\n")
    for line in fh:
        if line.startswith("#"):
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
        o.write(f"{f[0]}\t{pos}\t{end}\t{t}\t{size}\t{af:.6g}\t{vid}\n")
        n_out += 1
print(f"{n_in:,} records read, {n_out:,} SVs written" + (f", {n_noaf:,} without allele frequency skipped" if n_noaf else ""))
