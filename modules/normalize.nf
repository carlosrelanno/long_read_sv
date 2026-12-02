process MAKE_REGIONS {
    label 'tiny'

    input:
    path fai

    output:
    path 'primary_chroms.bed'

    script:
    """
    awk -v OFS='\\t' '\$1 ~ /^chr([0-9]+|X|Y)\$/ {print \$1, 0, \$2}' ${fai} > primary_chroms.bed
    """
}

process NORMALIZE_VCF {
    tag "$caller"
    label 'bcftools'
    publishDir "${params.outdir}/joint/${caller}", mode: 'copy'

    input:
    tuple val(caller), path(vcf)
    path regions
    path sample_map

    output:
    tuple val(caller), path("${params.cohort}.${caller}.joint.vcf.gz"), path("${params.cohort}.${caller}.joint.vcf.gz.tbi"), emit: vcf

    script:
    def out = "${params.cohort}.${caller}.joint.vcf.gz"
    """
    # Sample names -> sample_id from samples.tsv (sawfish uses the BAM SM tag)
    bcftools query -l ${vcf} > names.txt
    awk -F'\\t' 'NR==FNR {n[\$1]; next} (\$1 in n) && \$1 != \$2 {print \$1" "\$2}' names.txt ${sample_map} > rename.txt
    if [ -s rename.txt ]; then
        bcftools reheader -s rename.txt -o renamed.vcf.gz ${vcf}
    else
        ln -s ${vcf} renamed.vcf.gz
    fi
    mkdir -p tmp
    bcftools sort -T tmp -Oz -o sorted.vcf.gz renamed.vcf.gz
    bcftools index -t sorted.vcf.gz
    bcftools view -R ${regions} -Oz -o ${out} sorted.vcf.gz
    bcftools index -t ${out}
    """

    stub:
    """
    stub_sort_index.py ${vcf} ${params.cohort}.${caller}.joint.vcf.gz
    """
}
