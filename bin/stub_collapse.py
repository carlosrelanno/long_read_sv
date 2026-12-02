#!/usr/bin/env python3
"""Only for 'nextflow run -stub': run truvari collapse from a local Python install if present."""
import sys, types, shutil, pysam
args = sys.argv[1:]
src = args[0]
pysam.tabix_index(src, preset="vcf", force=True, keep_original=True)
try:
    m = types.ModuleType("bwapy"); m.BwaAligner = object; sys.modules["bwapy"] = m
    from truvari.__main__ import main
    sys.argv = ["truvari", "collapse", "-i", src + ".gz", "-o", "kept.vcf", "-c", "removed.vcf"] + args[1:]
    main()
except ImportError:
    shutil.copy(src, "kept.vcf")
    open("removed.vcf", "w").writelines(l for l in open(src) if l.startswith("#"))
