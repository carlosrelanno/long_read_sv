process SNIFFLES_SNF {
    tag "$id"
    label 'sniffles_snf'
    storeDir "${params.store_dir}/${id}/sniffles"

    input:
    tuple val(id), path(bam), path(bai)
    path ref
    path fai
    path trf

    output:
    tuple val(id), path("${id}.snf")

    script:
    """
    sniffles --input ${bam} --snf ${id}.snf --reference ${ref} --tandem-repeats ${trf} \\
        --sample-id ${id} --minsvlen ${params.min_sv_len} --threads ${task.cpus}
    """

    stub:
    """
    touch ${id}.snf
    """
}

process SNIFFLES_JOINT_CALL {
    label 'sniffles_joint'
    publishDir "${params.outdir}/joint_raw/sniffles", mode: 'copy', pattern: 'sniffles.raw.vcf'

    input:
    path snfs
    path ref
    path fai

    output:
    tuple val('sniffles'), path('sniffles.raw.vcf')

    script:
    """
    sniffles --input ${snfs} --vcf sniffles.raw.vcf --reference ${ref} \\
        --minsvlen ${params.min_sv_len} --threads ${task.cpus}
    """

    stub:
    def ids = (snfs instanceof List ? snfs : [snfs]).collect { it.name.replace('.snf', '') }
    """
    stub_joint_vcf.py --caller sniffles --samples ${ids.join(',')} --out sniffles.raw.vcf
    """
}
