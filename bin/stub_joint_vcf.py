#!/usr/bin/env python3
"""Only for 'nextflow run -stub': writes a small simulated joint VCF for a caller."""
import argparse, gzip, random
ap = argparse.ArgumentParser()
ap.add_argument("--caller"); ap.add_argument("--samples"); ap.add_argument("--out")
a = ap.parse_args()
samples = a.samples.split(",")
truth_rng = random.Random(42)
chroms = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
truth = []
for i in range(3000):
    c = truth_rng.choice(chroms); p = truth_rng.randint(10_000, 40_000_000)
    t = truth_rng.choices(["DEL", "INS", "DUP", "INV"], [45, 45, 6, 4])[0]
    s = int(10 ** truth_rng.uniform(1.75, 4.6))
    gts = [truth_rng.choice(["0/0", "0/1", "0/1", "1/1"]) for _ in samples]
    truth.append((c, p, t, s, gts))
rng = random.Random(hash(a.caller) % 1000)
keep = {"sawfish": 0.93, "pbsv": 0.88, "sniffles": 0.85}.get(a.caller, 0.85)
recs = []
for c, p, t, s, gts in truth:
    if rng.random() > keep:
        continue
    jp = p + rng.randint(-20, 20); js = max(50, int(s * rng.uniform(0.93, 1.07)))
    if t == "DUP" and a.caller == "sniffles" and rng.random() < 0.5:
        t = "INS"
    g = [x if rng.random() > 0.05 else "./." for x in gts]
    recs.append((c, jp, t, js, g, "J"))
for _ in range({"sawfish": 400, "pbsv": 250, "sniffles": 150}.get(a.caller, 100)):
    c = rng.choice(chroms); recs.append((c, rng.randint(10_000, 40_000_000), rng.choice(["DEL", "INS"]),
                                         rng.randint(50, 3000), [rng.choice(["0/0", "0/1"]) for _ in samples],
                                         "D" if rng.random() < 0.3 else "J"))
recs.sort(key=lambda r: (chroms.index(r[0]), r[1]))
op = gzip.open if a.out.endswith(".gz") else open
with op(a.out, "wt") as f:
    f.write("##fileformat=VCFv4.2\n")
    f.writelines(f"##contig=<ID={c},length=50000000>\n" for c in chroms)
    f.write('##FILTER=<ID=PASS,Description="ok">\n##INFO=<ID=SVTYPE,Number=1,Type=String,Description="t">\n'
            '##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="l">\n##INFO=<ID=END,Number=1,Type=Integer,Description="e">\n'
            '##INFO=<ID=SVCLAIM,Number=1,Type=String,Description="c">\n##FORMAT=<ID=GT,Number=1,Type=String,Description="g">\n')
    f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples) + "\n")
    for i, (c, p, t, s, g, claim) in enumerate(recs):
        alt = f"<{t}>" if t in ("DUP", "INV") or s > 5000 else ("A" + "C" * s if t == "INS" else "A")
        ref = "A" + "G" * s if t == "DEL" and s <= 5000 else "A"
        end = p if t == "INS" else p + s
        extra = f";SVCLAIM={claim}" if a.caller == "sawfish" and t in ("DEL", "DUP") else ""
        f.write(f"{c}\t{p}\t{a.caller}.{i}\t{ref}\t{alt}\t30\tPASS\tSVTYPE={t};SVLEN={-s if t == 'DEL' else s};END={end}{extra}\tGT\t" + "\t".join(g) + "\n")
