process PBSV_DISCOVER {
    tag "$id"
    label 'pbsv_discover'
    storeDir "${params.store_dir}/${id}/pbsv"

    input:
    tuple val(id), path(bam), path(bai)
    path trf

    output:
    tuple val(id), path("${id}.svsig.gz")

    script:
    """
    pbsv discover --sample ${id} --tandem-repeats ${trf} ${bam} ${id}.svsig.gz
    """

    stub:
    """
    touch ${id}.svsig.gz
    """
}

process PBSV_JOINT_CALL {
    label 'pbsv_joint'
    publishDir "${params.outdir}/joint_raw/pbsv", mode: 'copy', pattern: 'pbsv.raw.vcf'

    input:
    path svsigs
    path ref
    path fai

    output:
    tuple val('pbsv'), path('pbsv.raw.vcf')

    script:
    // pbsv only recognises the reference by its extension (.fa/.fasta)
    """
    ln -s ${ref} reference.fasta
    ln -s ${fai} reference.fasta.fai
    pbsv call -j ${task.cpus} --hifi -m ${params.min_sv_len} reference.fasta ${svsigs} pbsv.raw.vcf
    """

    stub:
    def ids = (svsigs instanceof List ? svsigs : [svsigs]).collect { it.name.replace('.svsig.gz', '') }
    """
    stub_joint_vcf.py --caller pbsv --samples ${ids.join(',')} --out pbsv.raw.vcf
    """
}
