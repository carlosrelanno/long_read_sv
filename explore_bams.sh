#!/bin/bash
# Inventario de BAM: tamaño, índices, si están alineados, SM y SMRT Cell
DIRS=(
  /oak/stanford/groups/caseyg21/H202SC25095470_01_22_26_FcrO_lrDNA
  /oak/stanford/groups/caseyg21/fiberseq/raw_data/20250731
  /oak/stanford/groups/caseyg21/jrico/nextflow
)
out=bam_inventory.tsv
printf "bam\tsize\tindex\taligned\tn_SQ\taligner\tSM\tmovie\tplatform\tkinetics\tmods\n" > $out
for d in "${DIRS[@]}"; do
  find "$d" -name "*.bam" 2>/dev/null | while read -r b; do
    h=$(samtools view -H "$b" 2>/dev/null)
    nsq=$(grep -c '^@SQ' <<<"$h")
    aln=$([ "$nsq" -gt 0 ] && echo yes || echo no)
    pg=$(grep '^@PG' <<<"$h" | grep -oE 'PN:[^[:space:]]+' | sort -u | tr '\n' ',' )
    sm=$(grep '^@RG' <<<"$h" | grep -oE 'SM:[^[:space:]]+' | sort -u | tr '\n' ',')
    mv=$(grep '^@RG' <<<"$h" | grep -oE 'PU:[^[:space:]]+' | sort -u | tr '\n' ',')
    pl=$(grep '^@RG' <<<"$h" | grep -oE 'PM:[^[:space:]]+|PL:[^[:space:]]+' | sort -u | tr '\n' ',')
    idx=$(for e in .bai .csi .pbi; do [ -e "$b$e" ] && printf "%s" "$e"; done)
    tags=$(samtools view "$b" 2>/dev/null | head -1 | cut -f12- | tr '\t' '\n' | cut -d: -f1 | tr '\n' ' ')
    kin=$(grep -qE '\b(fi|ri|fp|rp)\b' <<<"$tags" && echo yes || echo no)
    mods=$(grep -qE '\bMM\b' <<<"$tags" && echo MM/ML || echo none)
    printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$b" "$(du -h "$b" | cut -f1)" "${idx:-none}" \
      "$aln" "$nsq" "$pg" "$sm" "$mv" "$pl" "$kin" "$mods" >> $out
  done
done
column -t -s$'\t' $out | cut -c1-250
