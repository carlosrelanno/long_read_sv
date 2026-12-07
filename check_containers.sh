#!/bin/bash
# Fills the samtools and mosdepth container tags in nextflow.config with the latest Bioconda
# builds, and lists the recent tags of every container used. Run once on a login node.
set -euo pipefail
cd "$(dirname "$0")"
latest () {
    curl -s "https://quay.io/api/v1/repository/$1/tag/?onlyActiveTags=true&limit=$2" \
      | python3 -c 'import json,sys; [print(t["name"]) for t in json.load(sys.stdin).get("tags", [])]'
}
for pair in samtools:__SAMTOOLS_TAG__ mosdepth:__MOSDEPTH_TAG__ annotsv:__ANNOTSV_TAG__; do
    tool=${pair%%:*}; ph=${pair#*:}
    if grep -q "$ph" nextflow.config; then
        tag=$(latest biocontainers/$tool 25 | sort -V | tail -1)   # highest version, not the last pushed
        [[ -n $tag ]] && sed -i "s/$ph/$tag/" nextflow.config && echo "$tool -> $tag" \
            || echo "Could not get a tag for $tool; edit nextflow.config by hand" >&2
    fi
done
echo
for repo in biocontainers/sawfish pacbio/pbsv pacbio/pbmm2 biocontainers/annotsv biocontainers/sniffles biocontainers/truvari biocontainers/bcftools; do
    echo "== quay.io/$repo"; latest "$repo" 4 | sed 's/^/   /'
done
echo; echo "Containers in nextflow.config:"
grep -o "container *= *'[^']*'" nextflow.config | sort -u | sed 's/^/   /'
