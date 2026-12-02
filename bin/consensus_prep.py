#!/usr/bin/env python3
"""
Prepare the joint (multi-sample) VCFs of several SV callers for merging across callers.

For each caller VCF, keeps the sites that pass the filters below and writes:

  --out-vcf    one record per site and one column per CALLER (only that caller's column has a
               genotype), with symbolic alleles and SVLEN/END. truvari collapse on this file
               merges matching sites of different callers (position + size, no sequence),
               and never merges two sites of the same caller (--gt all).
               Duplications are written as insertions so that DUP/INS labels of the same event
               from different callers can be matched.
  --out-sites  table (gzip TSV) with one row per site: caller, position, type, size, alleles,
               quality and the genotype of every cohort sample.

Filters: FILTER PASS (or '.'), SVTYPE DEL/INS/DUP/INV (BND excluded),
         --sizemin <= size <= --sizemax, at least one sample with a non-reference genotype.
"""
import argparse
import gzip
import re
import sys

TYPES = {"DEL", "INS", "DUP", "INV"}


def open_vcf(p):
    with open(p, "rb") as fh:
        magic = fh.read(2)
    return gzip.open(p, "rt") if magic == b"\x1f\x8b" else open(p)


def parse_info(field):
    out = {}
    for kv in field.split(";"):
        k, _, v = kv.partition("=")
        out[k] = v if _ else True
    return out


def norm_type(t):
    t = (t or "").upper()
    return "DUP" if t.startswith("DUP") else t


def first_num(x):
    if x is None or x is True:
        return None
    try:
        return float(str(x).split(",")[0])
    except ValueError:
        return None


def sv_size(svtype, info, pos, ref, alt):
    v = first_num(info.get("SVLEN"))
    if v is not None and v != 0:
        return abs(int(v))
    end = first_num(info.get("END"))
    if svtype != "INS" and end is not None:
        return abs(int(end) - pos)
    if not alt.startswith("<"):
        return abs(len(alt) - len(ref))
    return None


def is_alt(gt):
    return any(a not in (".", "0", "") for a in re.split(r"[/|]", gt))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("callsets", nargs="+", help="caller=joint.vcf.gz")
    ap.add_argument("--samples", required=True, help="comma-separated cohort sample IDs")
    ap.add_argument("--sizemin", type=int, default=50)
    ap.add_argument("--sizemax", type=int, default=1_000_000)
    ap.add_argument("--out-vcf", required=True)
    ap.add_argument("--out-sites", required=True)
    a = ap.parse_args()

    cohort = a.samples.split(",")
    callsets = [cs.split("=", 1) for cs in a.callsets]
    callers = [c for c, _ in callsets]

    contig_lines, contig_order = [], {}
    merged = []
    sites = gzip.open(a.out_sites, "wt")
    sites.write("\t".join(["id", "caller", "chrom", "pos", "end", "svtype", "size", "qual", "orig_id",
                           "svclaim", "ref", "alt", "gts"]) + "\n")

    for ci, (caller, path) in enumerate(callsets):
        n_in = n_kept = 0
        col_of = None
        with open_vcf(path) as fh:
            for line in fh:
                if line.startswith("##"):
                    if line.startswith("##contig"):
                        m = re.search(r"ID=([^,>]+)", line)
                        if m and m.group(1) not in contig_order:
                            contig_order[m.group(1)] = len(contig_order)
                            contig_lines.append(line)
                    continue
                if line.startswith("#"):
                    names = line.rstrip("\n").split("\t")[9:]
                    missing = [s for s in cohort if s not in names]
                    extra = [s for s in names if s not in cohort]
                    if missing:
                        print(f"WARNING [{caller}]: samples not in VCF: {missing}", file=sys.stderr)
                    if extra:
                        print(f"WARNING [{caller}]: VCF samples not in samples.tsv (ignored): {extra}",
                              file=sys.stderr)
                    col_of = {s: 9 + names.index(s) for s in cohort if s in names}
                    continue
                n_in += 1
                f = line.rstrip("\n").split("\t")
                if f[6] not in ("PASS", "."):
                    continue
                info = parse_info(f[7])
                t = norm_type(info.get("SVTYPE"))
                if t not in TYPES:
                    continue
                pos = int(f[1])
                size = sv_size(t, info, pos, f[3], f[4])
                if size is None or size < a.sizemin or size > a.sizemax:
                    continue
                fmt = f[8].split(":")
                gi = fmt.index("GT") if "GT" in fmt else None
                gts = []
                for s in cohort:
                    if gi is None or s not in col_of or col_of[s] >= len(f):
                        gts.append(".")
                        continue
                    vals = f[col_of[s]].split(":")
                    gts.append(vals[gi] if gi < len(vals) else ".")
                if not any(is_alt(g) for g in gts):
                    continue
                n_kept += 1
                sid = f"{caller}_{n_kept}"
                end = pos if t in ("INS", "DUP") else pos + size
                claim = info.get("SVCLAIM") if info.get("SVCLAIM") not in (None, True) else ""
                sites.write("\t".join(map(str, [sid, caller, f[0], pos, pos + (1 if t == "INS" else size), t,
                                                size, f[5], f[2], claim, f[3], f[4], ",".join(gts)])) + "\n")
                mtype = "INS" if t == "DUP" else t
                cols = ["./."] * len(callers)
                cols[ci] = "0/1"
                merged.append((f[0], pos, sid, mtype, size, end, cols))
        print(f"{caller}: {n_in} records, {n_kept} sites kept", file=sys.stderr)
    sites.close()

    merged.sort(key=lambda r: (contig_order.get(r[0], 10**9), r[0], r[1]))
    with open(a.out_vcf, "w") as o:
        o.write("##fileformat=VCFv4.2\n")
        o.writelines(contig_lines)
        o.write('##FILTER=<ID=PASS,Description="All filters passed">\n')
        o.write('##INFO=<ID=SVTYPE,Number=1,Type=String,Description="SV type">\n')
        o.write('##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="SV length">\n')
        o.write('##INFO=<ID=END,Number=1,Type=Integer,Description="End position">\n')
        o.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        o.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(callers) + "\n")
        for chrom, pos, sid, t, size, end, cols in merged:
            svlen = -size if t == "DEL" else size
            o.write(f"{chrom}\t{pos}\t{sid}\tN\t<{t}>\t.\tPASS\tSVTYPE={t};SVLEN={svlen};END={end}\tGT\t"
                    + "\t".join(cols) + "\n")


if __name__ == "__main__":
    main()
