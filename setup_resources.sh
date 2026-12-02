#!/bin/bash
# Downloads the auxiliary files used by the pipeline (run once, on a login node).
#   - sawfish expected copy number per sex (hg38) and CNV excluded regions (hg38), from the sawfish repository
#   - tandem-repeat annotation for GRCh38 no-alt (pbsv repository), used by pbsv and Sniffles2
# Usage: bash setup_resources.sh [resources_dir]   (default: /oak/stanford/groups/caseyg21/ruperez/longread_sv/resources)
set -euo pipefail
DIR=${1:-/oak/stanford/groups/caseyg21/ruperez/longread_sv/resources}
SAWFISH_VERSION=v2.3.1
mkdir -p "$DIR/sawfish"
base=https://raw.githubusercontent.com/PacificBiosciences/sawfish/${SAWFISH_VERSION}/data
for f in expected_cn/expected_cn.hg38.XX.bed expected_cn/expected_cn.hg38.XY.bed \
         cnv_excluded_regions/annotation_and_common_cnv.hg38.bed.gz \
         cnv_excluded_regions/annotation_and_common_cnv.hg38.bed.gz.tbi; do
    echo "Downloading $f"
    wget -q -O "$DIR/sawfish/$(basename $f)" "$base/$f"
done
TRF=$DIR/human_GRCh38_no_alt_analysis_set.trf.bed
if [[ ! -s $TRF ]]; then
    echo "Downloading TRF annotation"
    wget -q -O "$TRF" https://raw.githubusercontent.com/PacificBiosciences/pbsv/master/annotations/human_GRCh38_no_alt_analysis_set.trf.bed
fi
ls -lh "$DIR/sawfish" "$TRF"
