process SAMTOOLS_SORT {
    tag "${meta.id}"
    label 'process_medium'
    conda "bioconda::samtools=1.19.2"
    container "quay.io/biocontainers/samtools:1.19.2--h50ea8bc_0"

    input:
    tuple val(meta), path(sam), path(reference)

    output:
    tuple val(meta), path("${meta.id}.sorted.bam"), path("${meta.id}.sorted.bam.bai"), path(reference), emit: bam
    path "${meta.id}.flagstat.txt",                                                                    emit: flagstat
    path "${meta.id}.stats.txt",                                                                       emit: stats
    path "versions.yml",                                                                               emit: versions

    script:
    """
    samtools sort -@ ${task.cpus} -o ${meta.id}.sorted.bam ${sam}
    samtools index ${meta.id}.sorted.bam
    samtools flagstat ${meta.id}.sorted.bam > ${meta.id}.flagstat.txt
    samtools stats ${meta.id}.sorted.bam > ${meta.id}.stats.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(samtools --version | head -n 1 | sed 's/samtools //')
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}.sorted.bam ${meta.id}.sorted.bam.bai ${meta.id}.flagstat.txt ${meta.id}.stats.txt
    printf '"%s":\\n    samtools: stub\\n' "${task.process}" > versions.yml
    """
}
