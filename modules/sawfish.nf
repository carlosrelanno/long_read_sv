process SAWFISH_DISCOVER {
    tag "$id"
    label 'sawfish_discover'
    storeDir "${params.store_dir}/${id}/sawfish"

    input:
    tuple val(id), path(bam), path(bai), path(expected_cn)
    path ref
    path fai
    path cnv_excluded
    path cnv_excluded_idx

    output:
    tuple val(id), path("${id}_sawfish_discover")

    script:
    def cn   = expected_cn.name.startsWith('no_') ? '' : "--expected-cn ${expected_cn}"
    def excl = cnv_excluded.name.startsWith('no_') ? '' : "--cnv-excluded-regions ${cnv_excluded}"
    """
    sawfish discover --threads ${task.cpus} --ref ${ref} --bam ${bam} \\
        ${cn} ${excl} --output-dir ${id}_sawfish_discover
    """

    stub:
    """
    mkdir -p ${id}_sawfish_discover && touch ${id}_sawfish_discover/stub
    """
}

process SAWFISH_JOINT_CALL {
    label 'sawfish_joint'
    publishDir "${params.outdir}/joint_raw/sawfish", mode: 'copy', pattern: 'sawfish.raw.vcf.gz*'

    input:
    tuple val(ids), path(discover_dirs), val(bams)
    path ref
    path fai

    output:
    tuple val('sawfish'), path('sawfish.raw.vcf.gz')

    script:
    // Real BAM paths are given explicitly, so the joint call does not depend on where discover was run
    def csv = [discover_dirs instanceof List ? discover_dirs : [discover_dirs], bams].transpose()
        .collect { d, b -> "${d},${b}" }.join('\n')
    """
    cat > samples.csv <<'END'
${csv}
END
    sawfish joint-call --threads ${task.cpus} --ref ${ref} --sample-csv samples.csv --output-dir joint
    cp joint/genotyped.sv.vcf.gz sawfish.raw.vcf.gz
    """

    stub:
    """
    stub_joint_vcf.py --caller sawfish --samples ${ids.join(',')} --out sawfish.raw.vcf.gz
    """
}
