process MINIMAP2_ALIGN {
    tag "${meta.id}"
    label 'process_high'
    conda "bioconda::minimap2=2.26 bioconda::samtools=1.17"
    container "quay.io/biocontainers/mulled-v2-66534bcbb7031a148b13e2ad42583020b9cd25c4:7e6194c85b2f194e301c71cdda1c002a754e8cc1-0"

    input:
    tuple val(meta), path(reads), path(reference)

    output:
    tuple val(meta), path("${meta.id}.sorted.bam"), path("${meta.id}.sorted.bam.bai"), path(reference), emit: bam
    path "${meta.id}.flagstat.txt",                                                                    emit: flagstat
    path "${meta.id}.stats.txt",                                                                       emit: stats
    path "versions.yml",                                                                               emit: versions

    script:
    """
    minimap2 -a -x map-ont -t ${task.cpus} \\
        -R "@RG\\tID:${meta.id}\\tSM:${meta.id}\\tPL:ONT" \\
        ${reference} ${reads} \\
        | samtools sort -@ ${task.cpus} -o ${meta.id}.sorted.bam -
    samtools index ${meta.id}.sorted.bam
    samtools flagstat ${meta.id}.sorted.bam > ${meta.id}.flagstat.txt
    samtools stats ${meta.id}.sorted.bam > ${meta.id}.stats.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        minimap2: \$(minimap2 --version)
        samtools: \$(samtools --version | head -n 1 | sed 's/samtools //')
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}.sorted.bam ${meta.id}.sorted.bam.bai ${meta.id}.flagstat.txt ${meta.id}.stats.txt
    printf '"%s":\\n    minimap2: stub\\n' "${task.process}" > versions.yml
    """
}
