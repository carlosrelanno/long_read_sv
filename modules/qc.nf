// Per-sample QC. Outputs are kept in params.store_dir and reused in later runs.

process MOSDEPTH {
    tag "$id"
    label 'qc'
    storeDir "${params.store_dir}/${id}/qc"

    input:
    tuple val(id), path(bam), path(bai)

    output:
    tuple val(id), path("${id}.mosdepth.summary.txt"),     emit: summary
    tuple val(id), path("${id}.mosdepth.global.dist.txt"), emit: dist

    script:
    """
    mosdepth -n --fast-mode -t ${task.cpus} ${id} ${bam}
    """

    stub:
    """
    printf "chrom\\tlength\\tbases\\tmean\\tmin\\tmax\\nchr1\\t1000\\t50000\\t50\\t0\\t90\\nchrX\\t1000\\t25000\\t25\\t0\\t50\\nchrY\\t500\\t9000\\t18\\t0\\t40\\ntotal\\t2500\\t84000\\t33.6\\t0\\t90\\n" > ${id}.mosdepth.summary.txt
    printf "total\\t30\\t0.89\\ntotal\\t20\\t0.93\\ntotal\\t10\\t0.94\\ntotal\\t5\\t0.94\\ntotal\\t1\\t0.94\\n" > ${id}.mosdepth.global.dist.txt
    """
}

process SAMTOOLS_STATS {
    tag "$id"
    label 'qc'
    storeDir "${params.store_dir}/${id}/qc"

    input:
    tuple val(id), path(bam), path(bai)

    output:
    tuple val(id), path("${id}.samtools_stats.txt"), emit: stats
    tuple val(id), path("${id}.bam_sm.txt"),         emit: sm

    script:
    """
    # Sample name in the BAM read groups (first SM tag)
    samtools view -H ${bam} | grep '^@RG' | grep -o 'SM:[^[:space:]]*' | head -1 | cut -d: -f2 > ${id}.bam_sm.txt
    [ -s ${id}.bam_sm.txt ] || echo "${id}" > ${id}.bam_sm.txt

    # Summary numbers and read-length histogram (primary alignments only)
    samtools stats -@ ${task.cpus} -F 0x900 ${bam} | grep -E '^(SN|RL)' > ${id}.samtools_stats.txt
    """

    stub:
    """
    echo "${id}" > ${id}.bam_sm.txt
    printf "SN\\traw total sequences:\\t1000\\nSN\\treads mapped:\\t990\\nSN\\taverage length:\\t15000\\nSN\\taverage quality:\\t35\\nRL\\t10000\\t300\\nRL\\t15000\\t400\\nRL\\t20000\\t300\\n" > ${id}.samtools_stats.txt
    """
}
