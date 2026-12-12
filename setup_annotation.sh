#!/bin/bash
# Downloads the public resources of the SV annotation module (run once).
#   - GENCODE basic gene annotation (GRCh38)            ~50 MB
#   - ENCODE SCREEN registry of cCREs, version 4         ~100 MB
#   - RepeatMasker (UCSC hg38) as BED                     ~50 MB
#   - ENCODE blacklists (Boyle v2 + unified ENCFF356LFX)  <1 MB
#   - CoLoRSdb v1.2.0 long-read SV allele frequencies      ~40 MB
#   - gnomAD-SV v4.1 AFs, global and per ancestry group    download several GB, kept ~100 MB
#   - GIAB GRCh38 false/collapsed duplications            <1 MB
#   - hg38 regions not aligned 1:1 to T2T-CHM13, and
#     hg38-vs-CHM13 indels >= 50 bp (T2T chain)           download ~100 MB, kept a few MB
#   - AnnotSV human annotations + Exomiser data          ~20-30 GB (gnomAD-SV, OMIM, ClinGen, ...)
# The AnnotSV step uses the AnnotSV container: run check_containers.sh first, and run this
# script in an interactive job (sh_dev) or with sbatch, not on a login node.
# Usage: bash setup_annotation.sh [annot_dir]
set -euo pipefail
cd "$(dirname "$0")"
DIR=${1:-/oak/stanford/groups/caseyg21/ruperez/longread_sv/resources/annotation}
GENCODE=48
ANNOTSV_HUMAN=3.5
EXOMISER=2406
mkdir -p "$DIR"

gtf=$DIR/gencode.v${GENCODE}.basic.annotation.gtf.gz
if [[ ! -s $gtf ]]; then
    echo "Downloading GENCODE v${GENCODE} basic annotation"
    wget -q -O "$gtf" "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_${GENCODE}/gencode.v${GENCODE}.basic.annotation.gtf.gz"
fi
set +o pipefail; zcat "$gtf" | grep -m1 -q Ensembl_canonical; ok=$?; set -o pipefail; [[ $ok -eq 0 ]] || { echo "ERROR: $gtf has no Ensembl_canonical tags" >&2; exit 1; }

ccre=$DIR/GRCh38-cCREs.V4.bed
if [[ ! -s $ccre ]]; then
    echo "Downloading ENCODE cCREs (SCREEN v4)"
    wget -q -O "$ccre" https://downloads.wenglab.org/Registry-V4/GRCh38-cCREs.bed
fi
head -1 "$ccre" | grep -q '^chr' || { echo "ERROR: $ccre does not look like a BED file" >&2; exit 1; }

rmsk=$DIR/rmsk.hg38.bed.gz
if [[ ! -s $rmsk ]]; then
    echo "Downloading RepeatMasker (UCSC hg38) and converting to BED (label: class/family)"
    wget -q -O "$DIR/rmsk.txt.gz" https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/rmsk.txt.gz
    # rmsk.txt: bin swScore milliDiv milliDel milliIns genoName genoStart genoEnd genoLeft strand repName repClass repFamily ...
    zcat "$DIR/rmsk.txt.gz" | awk 'BEGIN{OFS="\t"} {print $6, $7, $8, $12"/"$13}' | gzip > "$rmsk"
    rm "$DIR/rmsk.txt.gz"
fi
set +o pipefail; n=$(zcat "$rmsk" | head -1000 | grep -c '^chr'); set -o pipefail
[[ $n -gt 0 ]] || { echo "ERROR: $rmsk does not look like a BED file" >&2; exit 1; }

# --- Regions where hg38 is problematic (artefactual SVs/CNVs) -------------------------------
# Blacklists: Boyle lab v2 (Amemiya et al. 2019) + ENCODE unified GRCh38 exclusion list (ENCFF356LFX)
bl=$DIR/blacklist.hg38.bed.gz
if [[ ! -s $bl ]]; then
    echo "Downloading ENCODE blacklists (Boyle v2 + ENCFF356LFX)"
    [[ -s $DIR/hg38-blacklist.v2.bed.gz ]] || wget -q -O "$DIR/hg38-blacklist.v2.bed.gz" \
        https://raw.githubusercontent.com/Boyle-Lab/Blacklist/master/lists/hg38-blacklist.v2.bed.gz
    [[ -s $DIR/ENCFF356LFX.bed.gz ]] || wget -q -O "$DIR/ENCFF356LFX.bed.gz" \
        https://www.encodeproject.org/files/ENCFF356LFX/@@download/ENCFF356LFX.bed.gz
    { zcat "$DIR/hg38-blacklist.v2.bed.gz" | awk 'BEGIN{FS=OFS="\t"} {print $1, $2, $3, "Boyle_v2:" $4}'
      zcat "$DIR/ENCFF356LFX.bed.gz" | awk 'BEGIN{FS=OFS="\t"} {print $1, $2, $3, "ENCODE_unified"}'
    } | sort -k1,1 -k2,2n | gzip > "$bl"
fi

# GIAB stratifications: GRCh38 false duplications and collapsed duplications (found with T2T-CHM13)
giab=$DIR/giab_false_dup_collapsed.hg38.bed.gz
if [[ ! -s $giab ]]; then
    echo "Downloading GIAB false-duplication / collapsed-duplication stratifications"
    BASE=https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/genome-stratifications
    ver=$(curl -sfL "$BASE/" | grep -oE 'href="v3\.[0-9]+/' | sed 's/href="//; s#/##' | sort -V | tail -1)
    tmp=$(mktemp -d)
    for sub in "GRCh38@all" "GRCh38"; do
        for d in OtherDifficult GenomeSpecific; do
            url="$BASE/$ver/$sub/$d/"
            for f in $(curl -sfL "$url" | grep -oE 'href="[^"]*(false_dup|collapsed_dup)[^"]*\.bed\.gz"' | sed 's/href="//; s/"$//' | sort -u); do
                f=$(basename "$f")
                echo "   $ver/$sub/$d/$f"
                curl -sfL -o "$tmp/$f" "$url$f" || true
            done
        done
        ls "$tmp"/*.bed.gz >/dev/null 2>&1 && break
    done
    if ls "$tmp"/*.bed.gz >/dev/null 2>&1; then
        for f in "$tmp"/*.bed.gz; do
            lab=$(basename "$f" .bed.gz | sed 's/^GRCh38_//')
            zcat "$f" | grep -v '^#' | awk -v l="$lab" 'BEGIN{FS=OFS="\t"} NF>=3 {print $1, $2, $3, l}'
        done | sort -k1,1 -k2,2n | gzip > "$giab"
    else
        echo "WARNING: GIAB stratifications not found under $BASE/$ver; download the false_duplications and" >&2
        echo "         collapsed_duplication BEDs by hand and write them (chrom, start, end, label) to $giab" >&2
    fi
    rm -rf "$tmp"
fi

# From the official T2T liftover chain GRCh38 -> CHM13v2.0:
#   hg38 regions without a 1:1 alignment to CHM13 (mask), and hg38-vs-CHM13 indels >= 50 bp
uniq=$DIR/hg38_unique_to_chm13v2.bed.gz
rdiff=$DIR/hg38_chm13v2_refdiffs.tsv.gz
if [[ ! -s $uniq || ! -s $rdiff ]]; then
    echo "Downloading the GRCh38 -> CHM13v2.0 chain"
    wget -q -O "$DIR/grch38-chm13v2.chain" \
        https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/chain/v1_nflo/grch38-chm13v2.chain
    if [[ ! -s $uniq ]]; then
        echo "Extracting hg38 regions not aligned to CHM13"
        fai=$(grep -oE 'ref *= *"[^"]+"' nextflow.config | head -1 | sed 's/.*"\(.*\)"/\1/').fai
        python3 bin/chain_uncovered.py "$DIR/grch38-chm13v2.chain" "$DIR/hg38_unique.tmp.bed" 1000 \
            no_1to1_alignment_to_CHM13 $( [[ -s $fai ]] && echo "$fai" )
        grep -vE '_(random|alt)|chrUn|chrEBV|chrM' "$DIR/hg38_unique.tmp.bed" | gzip > "$uniq"
        rm "$DIR/hg38_unique.tmp.bed"
    fi
    if [[ ! -s $rdiff ]]; then
        echo "Extracting hg38-vs-CHM13 insertions and deletions >= 50 bp"
        python3 bin/chain_ref_diffs.py "$DIR/grch38-chm13v2.chain" "$rdiff"
    fi
    rm "$DIR/grch38-chm13v2.chain"
fi

# Long-read SV allele frequencies: CoLoRSdb v1.2.0 (PacBio HiFi, pbsv + jasmine; Zenodo 14814308)
colors=$DIR/CoLoRSdb.GRCh38.v1.2.0.svfreq.tsv.gz
if [[ ! -s $colors ]]; then
    echo "Downloading CoLoRSdb v1.2.0 structural variants and extracting allele frequencies"
    wget -q -O "$DIR/CoLoRSdb.GRCh38.v1.2.0.pbsv.jasmine.vcf.gz" \
        "https://zenodo.org/records/14814308/files/CoLoRSdb.GRCh38.v1.2.0.pbsv.jasmine.vcf.gz?download=1"
    python3 bin/svfreq_from_vcf.py "$DIR/CoLoRSdb.GRCh38.v1.2.0.pbsv.jasmine.vcf.gz" "$colors"
fi

# SV allele frequencies with ancestry breakdown: gnomAD-SV v4.1 (63k genomes, GATK-SV, short reads)
gnomad=$DIR/gnomad.v4.1.sv.svfreq.tsv.gz
if [[ ! -s $gnomad ]]; then
    echo "Downloading gnomAD-SV v4.1 sites and extracting allele frequencies (global and per ancestry group)"
    wget -q -O "$DIR/gnomad.v4.1.sv.sites.vcf.gz" \
        https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/genome_sv/gnomad.v4.1.sv.sites.vcf.gz
    python3 bin/svfreq_from_vcf.py "$DIR/gnomad.v4.1.sv.sites.vcf.gz" "$gnomad" && rm "$DIR/gnomad.v4.1.sv.sites.vcf.gz"
fi

if [[ ! -d $DIR/AnnotSV_annotations/Annotations_Human ]]; then
    tag=$(grep -o "biocontainers/annotsv:[^']*" nextflow.config | head -1 | cut -d: -f2)
    [[ $tag == __ANNOTSV_TAG__ || -z $tag ]] && { echo "ERROR: run check_containers.sh first" >&2; exit 1; }
    echo "Downloading AnnotSV ${ANNOTSV_HUMAN} human annotations and Exomiser ${EXOMISER} data (annotsv:$tag)"
    ( cd "$DIR" && singularity exec "docker://quay.io/biocontainers/annotsv:$tag" \
        INSTALL_annotations.sh "$ANNOTSV_HUMAN" "$EXOMISER" )
fi
ls -lh "$DIR"
du -sh "$DIR"/AnnotSV_annotations 2>/dev/null || true
