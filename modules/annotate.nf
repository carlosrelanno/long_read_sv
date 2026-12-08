// SV annotation of the consensus call sets: genomic region (GENCODE), ENCODE cCREs, AnnotSV
// (benign SV frequencies, OMIM, ClinGen, ACMG class), CoLoRSdb long-read SV frequencies and user resources (region sets, element-gene links,
// gene lists) listed in params.annot_resources.

process PREP_GAPS {
    label 'python'
    storeDir "${params.store_dir}/_reference"

    input:
    path ref

    output:
    path "assembly_gaps.bed"

    script:
    """
    make_gaps.py ${ref} assembly_gaps.bed 100
    """

    stub:
    """
    touch assembly_gaps.bed
    """
}

process ANNOTSV {
    label 'annotsv'

    input:
    tuple path(vcf), path(tbi)

    output:
    path "${params.cohort}.annotsv.tsv"

    script:
    """
    AnnotSV -SVinputFile ${vcf} -genomeBuild GRCh38 -annotationsDir ${params.annotsv_dir} \\
        -SVminSize ${params.min_sv_len} -outputDir . -outputFile ${params.cohort}.annotsv.tsv -overwrite 1
    [ -s ${params.cohort}.annotsv.tsv ] || { echo "AnnotSV produced no output" >&2; exit 1; }
    """

    stub:
    """
    printf "AnnotSV_ID\\tID\\tAnnotation_mode\\n" > ${params.cohort}.annotsv.tsv
    """
}

process ANNOTATE_SV {
    label 'annotate'
    publishDir "${params.outdir}/annotation", mode: 'copy', pattern: "*.sv_annotation.tsv.gz"
    publishDir "${params.outdir}/annotation", mode: 'copy', pattern: "tables"

    input:
    tuple path(vcf), path(tbi)
    path fai
    path gtf
    path ccre
    path gaps
    path annotsv
    path resource_files
    val resource_args

    output:
    path "${params.cohort}.sv_annotation.tsv.gz", emit: table
    path "*.annotated.vcf",                       emit: vcfs
    path "tables",                                emit: tables

    script:
    def ccre_arg    = ccre.name.startsWith('no_') ? '' : "--ccre ${ccre}"
    def annotsv_arg = annotsv.name.startsWith('no_') ? '' : "--annotsv ${annotsv}"
    def gaps_arg    = gaps.name.startsWith('no_') ? '' : "--gaps ${gaps}"
    """
    annotate_svs.py --vcf ${vcf} --fai ${fai} --gtf ${gtf} ${ccre_arg} ${gaps_arg} ${annotsv_arg} \\
        ${resource_args} \\
        --promoter-up ${params.promoter_up} --promoter-down ${params.promoter_down} \\
        --hc-min-callers ${params.hc_min_callers} ${params.annot_flags ? '--flags' : ''} --rare-af ${params.rare_af} --max-carriers ${params.max_carriers} \\
        --gap-flank ${params.gap_flank} --problem-masks ${params.problem_masks} \\
        --n-shuffle ${params.n_shuffle} --cohort ${params.cohort} --outdir .
    """

    stub:
    """
    mkdir -p tables
    echo stub | gzip > ${params.cohort}.sv_annotation.tsv.gz
    touch ${params.cohort}.consensus_joint_sv.annotated.vcf ${params.cohort}.hc_consensus_joint_sv.annotated.vcf
    touch tables/annot_summary.json
    """
}

process COMPRESS_ANNOTATED {
    tag "$name"
    label 'bcftools'
    publishDir "${params.outdir}/annotation", mode: 'copy'

    input:
    tuple val(name), path(vcf)

    output:
    tuple path("${name}.vcf.gz"), path("${name}.vcf.gz.tbi")

    script:
    """
    bcftools view -Oz -o ${name}.vcf.gz ${vcf}
    bcftools index -t ${name}.vcf.gz
    """

    stub:
    """
    touch ${name}.vcf.gz ${name}.vcf.gz.tbi
    """
}

process ANNOT_REPORT {
    label 'python'
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path table
    path tables

    output:
    path "${params.cohort}_sv_annotation_report.html"

    script:
    """
    make_annot_report.py --annotation ${table} --tables ${tables} --out ${params.cohort}_sv_annotation_report.html \\
        ${params.annot_gene_list_tables ? "--gene-list-tables ${params.annot_gene_list_tables}" : ''}
    """

    stub:
    """
    touch ${params.cohort}_sv_annotation_report.html
    """
}
