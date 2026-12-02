// Consensus across callers: one site per SV, with the number of callers that detect it

process CONSENSUS_PREP {
    label 'python'

    input:
    tuple val(callers), path(vcfs), path(tbis)
    val sample_ids

    output:
    path 'merged_sites.vcf',    emit: merged
    path 'sites.tsv.gz',        emit: sites

    script:
    def args = [callers, vcfs instanceof List ? vcfs : [vcfs]].transpose().collect { c, v -> "${c}=${v}" }.join(' ')
    """
    consensus_prep.py --samples ${sample_ids} --sizemin ${params.min_sv_len} --sizemax ${params.max_sv_len} \\
        --out-vcf merged_sites.vcf --out-sites sites.tsv.gz ${args}
    """
}

process TRUVARI_COLLAPSE {
    label 'truvari'

    input:
    path merged

    output:
    tuple path('kept.vcf'), path('removed.vcf')

    script:
    // Same matching criteria as the depth benchmark; no sequence comparison (not all callers report
    // allele sequences); two calls of the same caller are never merged (--gt all)
    """
    python -c "import pysam; pysam.tabix_index('${merged}', preset='vcf', force=True, keep_original=True)"
    truvari collapse -i ${merged}.gz -o kept.vcf -c removed.vcf \\
        --refdist ${params.collapse_refdist} --pctseq 0 --pctsize ${params.collapse_pctsize} --pctovl 0 \\
        --sizemin ${params.min_sv_len} --sizemax ${params.max_sv_len} --gt all
    """

    stub:
    """
    stub_collapse.py ${merged} --refdist ${params.collapse_refdist} --pctseq 0 --pctsize ${params.collapse_pctsize} \\
        --pctovl 0 --sizemin ${params.min_sv_len} --sizemax ${params.max_sv_len} --gt all
    """
}

process CONSENSUS_BUILD {
    label 'python'

    input:
    path sites
    tuple path(kept), path(removed)
    path fai
    val sample_ids

    output:
    path "*consensus_joint_sv.vcf",   emit: vcfs
    path "tables",                   emit: tables

    script:
    """
    consensus_build.py --sites ${sites} --kept ${kept} --removed ${removed} --fai ${fai} \\
        --cohort ${params.cohort} --samples ${sample_ids} --priority ${params.priority} --hc-min-callers ${params.hc_min_callers} \\
        --outdir .
    """
}

process FINALIZE_VCF {
    tag "$name"
    label 'bcftools'
    publishDir "${params.outdir}/consensus", mode: 'copy'

    input:
    tuple val(name), path(vcf)

    output:
    tuple path("${name}.vcf.gz"), path("${name}.vcf.gz.tbi")

    script:
    """
    mkdir -p tmp
    bcftools sort -T tmp -Oz -o ${name}.vcf.gz ${vcf}
    bcftools index -t ${name}.vcf.gz
    """

    stub:
    """
    stub_sort_index.py ${vcf} ${name}.vcf.gz
    """
}
