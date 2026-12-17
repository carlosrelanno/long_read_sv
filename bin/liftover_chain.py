#!/usr/bin/env python3
"""
Lift BED or GTF intervals through a UCSC chain file (e.g. grch38-chm13v2.chain, GRCh38 -> T2T-CHM13).

Each feature [start, end) is mapped by its two ends: an end inside an alignment gap moves inwards to the
nearest aligned base of the feature. A feature is kept when both ends fall in the same chain and the
lifted length is within --max-ratio of the original (for features of at least --min-len-check bp).
Features on '-' strand chains are flipped (GTF strand column swapped).
GTF lines are lifted one by one; a transcript whose exons cannot all be lifted keeps the ones that can.

Usage: liftover_chain.py --chain file.chain[.gz] --in in.{bed,gtf}[.gz] --out out[.gz] [--format bed|gtf]
Standard library only.
"""
import argparse
import bisect
import gzip
import sys
from collections import defaultdict


def op(p, mode="rt"):
    return gzip.open(p, mode) if p.endswith(".gz") else open(p, mode)


def read_chain(path):
    """target chrom -> sorted list of blocks (tStart, tEnd, qStart, chain_index); chains: (qName, qStrand, qSize)."""
    blocks, chains = defaultdict(list), []
    with op(path) as fh:
        for line in fh:
            f = line.split()
            if not f:
                continue
            if f[0] == "chain":
                tn, tp, qn, qsize, qs, qp = f[2], int(f[5]), f[7], int(f[8]), f[9], int(f[10])
                if f[4] != "+":
                    sys.exit("target strand '-' not supported")
                chains.append((qn, qs, qsize))
                ci = len(chains) - 1
                continue
            b = int(f[0])
            blocks[tn].append((tp, tp + b, qp, ci))
            tp += b
            qp += b
            if len(f) >= 3:
                tp += int(f[1])
                qp += int(f[2])
    idx = {}
    for tn, bl in blocks.items():
        bl.sort()
        idx[tn] = ([b[0] for b in bl], bl)
    return idx, chains


def map_end(idx, chrom, p, lo, hi, inward):
    """Map target base p (0-based); if in a gap, move inward (+1 or -1) within [lo, hi). -> (chain, qpos) or None."""
    if chrom not in idx:
        return None
    starts, bl = idx[chrom]
    i = bisect.bisect_right(starts, p) - 1
    if i >= 0 and bl[i][0] <= p < bl[i][1]:
        b = bl[i]
        return b[3], b[2] + (p - b[0])
    # in a gap: next block start (inward=+1) or previous block end (inward=-1), if still inside the feature
    if inward > 0:
        j = i + 1
        if j < len(bl) and bl[j][0] < hi:
            b = bl[j]
            return b[3], b[2]
    else:
        if i >= 0 and bl[i][1] - 1 >= lo:
            b = bl[i]
            return b[3], b[2] + (b[1] - 1 - b[0])
    return None


def lift(idx, chains, chrom, s, e, max_ratio, min_len_check):
    """[s, e) on the target -> (qchrom, qs, qe, flipped) or a failure reason string."""
    a = map_end(idx, chrom, s, s, e, +1)
    b = map_end(idx, chrom, e - 1, s, e, -1)
    if a is None or b is None:
        return "unmapped"
    if a[0] != b[0]:
        return "split"
    qn, qstrand, qsize = chains[a[0]]
    lo, hi = sorted((a[1], b[1]))
    qs, qe = lo, hi + 1
    flipped = qstrand == "-"
    if flipped:                      # chain query coordinates are on the reverse strand
        qs, qe = qsize - qe, qsize - qs
    n0, n1 = e - s, qe - qs
    if n0 >= min_len_check and not (1 / max_ratio <= n1 / n0 <= max_ratio):
        return "length"
    return qn, qs, qe, flipped


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chain", required=True)
    ap.add_argument("--in", dest="inp", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--format", choices=["bed", "gtf"], default=None)
    ap.add_argument("--max-ratio", type=float, default=2.0)
    ap.add_argument("--min-len-check", type=int, default=20)
    a = ap.parse_args()
    fmt = a.format or ("gtf" if ".gtf" in a.inp else "bed")
    idx, chains = read_chain(a.chain)
    n_in = n_out = 0
    fails = defaultdict(int)
    with op(a.inp) as fh, op(a.out, "wt") as o:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                if line.startswith("#"):
                    o.write(line)
                continue
            f = line.rstrip("\n").split("\t")
            n_in += 1
            if fmt == "gtf":
                chrom, s, e = f[0], int(f[3]) - 1, int(f[4])
            else:
                if len(f) < 3 or not f[1].isdigit():
                    continue
                chrom, s, e = f[0], int(f[1]), int(f[2])
            if e <= s:
                fails["empty"] += 1
                continue
            r = lift(idx, chains, chrom, s, e, a.max_ratio, a.min_len_check)
            if isinstance(r, str):
                fails[r] += 1
                continue
            qn, qs, qe, flipped = r
            if fmt == "gtf":
                f[0], f[3], f[4] = qn, str(qs + 1), str(qe)
                if flipped and f[6] in "+-":
                    f[6] = "-" if f[6] == "+" else "+"
            else:
                f[0], f[1], f[2] = qn, str(qs), str(qe)
                if flipped and len(f) >= 6 and f[5] in ("+", "-"):
                    f[5] = "-" if f[5] == "+" else "+"
            o.write("\t".join(f) + "\n")
            n_out += 1
    print(f"{a.inp}: {n_out:,} of {n_in:,} features lifted ({100 * n_out / max(n_in, 1):.1f}%); "
          f"failed: {dict(fails)}", file=sys.stderr)


if __name__ == "__main__":
    main()
