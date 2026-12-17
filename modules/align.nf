// Alignment of unaligned HiFi BAMs with pbmm2. Aligned BAMs are kept in params.aligned_dir
// and reused in later runs (a sample is not aligned again if its BAM is there).

process PBMM2_INDEX {
    label 'pbmm2_index'
    storeDir "${params.store_dir}/_reference"

    input:
    path ref

    output:
    path "reference.HIFI.mmi"

    script:
    // pbmm2 only recognises the reference by its extension (.fa/.fasta)
    """
    ln -s ${ref} reference.fasta
    pbmm2 index --preset HIFI reference.fasta reference.HIFI.mmi
    """

    stub:
    """
    touch reference.HIFI.mmi
    """
}

process ALIGN_PBMM2 {
    tag "$id"
    label 'pbmm2_align'
    storeDir "${params.aligned_dir}/${id}/aligned"

    input:
    tuple val(id), path(reads, stageAs: 'input?/*')
    path mmi

    output:
    tuple val(id), path("${id}.${params.ref_name}.bam"), path("${id}.${params.ref_name}.bam.bai")

    script:
    // --strip removes the kinetics tags (large, not needed for SV calling); base-modification
    // calls (MM/ML, e.g. 5mC and Fiber-seq m6A) are kept
    def strip = params.align_strip_kinetics ? '--strip' : ''
    """
    ls input*/*.bam > reads.fofn
    pbmm2 align --preset HIFI --sort -j ${task.cpus} --sort-threads 4 --sort-memory 4G \\
        --sample ${id} ${strip} --unmapped ${mmi} reads.fofn ${id}.${params.ref_name}.bam
    # older pbmm2 versions name the index .bam.pbi/.bam.index; make sure a .bai exists
    [ -f ${id}.${params.ref_name}.bam.bai ] || { [ -f ${id}.${params.ref_name}.bam.index ] && mv ${id}.${params.ref_name}.bam.index ${id}.${params.ref_name}.bam.bai; }
    [ -f ${id}.${params.ref_name}.bam.bai ] || { echo "No .bai index produced for ${id}" >&2; exit 1; }
    """

    stub:
    """
    touch ${id}.${params.ref_name}.bam ${id}.${params.ref_name}.bam.bai
    """
}
