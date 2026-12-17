#!/bin/bash
# Resources for running the pipeline on T2T-CHM13v2.0 (-profile chm13), to compare with GRCh38.
# Run once from the repository folder, after setup_annotation.sh (it reuses its GENCODE, RepeatMasker
# and the GRCh38 TRF annotation):
#   bash setup_chm13.sh [annot_dir] [chm13_fasta]
# Writes <annot_dir>/chm13/:
#   grch38-chm13v2.chain                       official T2T liftover chain (kept for comparisons)
#   gencode.v48.basic.chm13v2.lifted.gtf.gz    GENCODE v48 basic lifted to CHM13 (keeps Ensembl_canonical tags)
#   rmsk.chm13v2.lifted.bed.gz                 RepeatMasker lifted
#   trf.chm13v2.lifted.bed                     tandem repeats for pbsv/Sniffles2 (lifted GRCh38 TRF annotation)
#   expected_cn.chm13v2.{XX,XY}.bed            sawfish expected copy number (from the CHM13 PARs)
#   CoLoRSdb.CHM13.v1.2.0.svfreq.tsv.gz        long-read SV allele frequencies on CHM13
# Lifted annotations miss sequence that exists only in CHM13 (~8% of the assembly, mostly satellites).
# Existing files are skipped. Standard library Python only.
set -euo pipefail

DIR=${1:-/oak/stanford/groups/caseyg21/ruperez/longread_sv/resources/annotation}
REF=${2:-/oak/stanford/groups/caseyg21/reference/CHM13_reference_genome/chm13v2.0_maskedY_rCRS.fa}
OUT=$DIR/chm13
mkdir -p "$OUT"
[[ -s "$REF.fai" ]] || { echo "ERROR: $REF.fai not found; index the FASTA first (samtools faidx $REF)" >&2; exit 1; }

chain=$OUT/grch38-chm13v2.chain
if [[ ! -s $chain ]]; then
    echo "Downloading the GRCh38 -> CHM13v2.0 chain"
    wget -q -O "$chain" \
        https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/chain/v1_nflo/grch38-chm13v2.chain
fi

gtf_in=$DIR/gencode.v48.basic.annotation.gtf.gz
gtf=$OUT/gencode.v48.basic.chm13v2.lifted.gtf.gz
if [[ ! -s $gtf ]]; then
    [[ -s $gtf_in ]] || { echo "ERROR: $gtf_in not found; run setup_annotation.sh first" >&2; exit 1; }
    echo "Lifting GENCODE to CHM13"
    python3 bin/liftover_chain.py --chain "$chain" --in "$gtf_in" --out "$gtf" --format gtf
fi

rmsk_in=$DIR/rmsk.hg38.bed.gz
rmsk=$OUT/rmsk.chm13v2.lifted.bed.gz
if [[ ! -s $rmsk && -s $rmsk_in ]]; then
    echo "Lifting RepeatMasker to CHM13"
    python3 bin/liftover_chain.py --chain "$chain" --in "$rmsk_in" --out "$rmsk" --format bed
fi

trf_in=$(grep -oE 'trf_bed *= *"[^"]+"' nextflow.config | head -1 | sed 's/.*"\(.*\)"/\1/')
trf=$OUT/trf.chm13v2.lifted.bed
if [[ ! -s $trf ]]; then
    [[ -s $trf_in ]] || { echo "ERROR: GRCh38 TRF annotation $trf_in not found" >&2; exit 1; }
    echo "Lifting the tandem-repeat annotation to CHM13"
    python3 bin/liftover_chain.py --chain "$chain" --in "$trf_in" --out "$trf.tmp" --format bed
    sort -k1,1 -k2,2n "$trf.tmp" > "$trf" && rm "$trf.tmp"
fi

if [[ ! -s $OUT/expected_cn.chm13v2.XY.bed ]]; then
    echo "sawfish expected copy number from the CHM13 PARs"
    wget -q -O "$OUT/chm13v2.0_PAR.bed" \
        https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/analysis_set/chm13v2.0_PAR.bed
    python3 bin/make_expected_cn.py "$REF.fai" "$OUT/chm13v2.0_PAR.bed" "$OUT/expected_cn.chm13v2"
fi

colors=$OUT/CoLoRSdb.CHM13.v1.2.0.svfreq.tsv.gz
if [[ ! -s $colors ]]; then
    echo "Downloading CoLoRSdb v1.2.0 (CHM13) SVs"
    wget -q -O "$OUT/CoLoRSdb.CHM13.v1.2.0.pbsv.jasmine.vcf.gz" \
        https://zenodo.org/records/14814308/files/CoLoRSdb.CHM13.v1.2.0.pbsv.jasmine.vcf.gz
    python3 bin/svfreq_from_vcf.py "$OUT/CoLoRSdb.CHM13.v1.2.0.pbsv.jasmine.vcf.gz" "$colors" \
        && rm "$OUT/CoLoRSdb.CHM13.v1.2.0.pbsv.jasmine.vcf.gz"
fi

echo "CHM13 resources in $OUT:"
ls -lh "$OUT"
