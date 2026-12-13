process AMPLICONCLIP {
    tag "${meta.id}"
    label 'process_medium'
    conda "bioconda::samtools=1.19.2"
    container "quay.io/biocontainers/samtools:1.19.2--h50ea8bc_0"

    input:
    tuple val(meta), path(bam), path(bai), path(reference), path(primer_bed)

    output:
    tuple val(meta), path("${meta.id}.clipped.bam"), path("${meta.id}.clipped.bam.bai"), path(reference), emit: bam
    path "versions.yml",                                                                                  emit: versions

    script:
    """
    samtools ampliconclip \\
        --both-ends \\
        --strand \\
        --filter-len 50 \\
        --hard-clip \\
        -b ${primer_bed} \\
        -o ${meta.id}.clip.unsorted.bam \\
        ${bam}

    samtools sort -@ ${task.cpus} -o ${meta.id}.clipped.bam ${meta.id}.clip.unsorted.bam
    samtools index ${meta.id}.clipped.bam

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(samtools --version | head -n 1 | sed 's/samtools //')
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}.clipped.bam ${meta.id}.clipped.bam.bai
    printf '"%s":\\n    samtools: stub\\n' "${task.process}" > versions.yml
    """
}
