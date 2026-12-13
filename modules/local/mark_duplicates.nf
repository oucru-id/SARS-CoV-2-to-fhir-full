process MARK_DUPLICATES {
    tag "${meta.id}"
    label 'process_medium'
    conda "bioconda::picard=3.1.1 bioconda::samtools=1.19.2"
    container "quay.io/biocontainers/picard:3.1.1--hdfd78af_0"

    input:
    tuple val(meta), path(bam), path(bai), path(reference)

    output:
    tuple val(meta), path("${meta.id}.md.bam"), path("${meta.id}.md.bam.bai"), path(reference), emit: bam
    path "${meta.id}.markdup.metrics.txt",                                                      emit: metrics
    path "versions.yml",                                                                       emit: versions

    script:
    """
    PICARD_BIN=\$(command -v picard || command -v PicardCommandLine)
    \$PICARD_BIN MarkDuplicates \\
        --INPUT ${bam} \\
        --OUTPUT ${meta.id}.md.bam \\
        --METRICS_FILE ${meta.id}.markdup.metrics.txt \\
        --REMOVE_DUPLICATES false \\
        --VALIDATION_STRINGENCY LENIENT \\
        --CREATE_INDEX true

    if [ -f "${meta.id}.md.bai" ] && [ ! -f "${meta.id}.md.bam.bai" ]; then
        cp ${meta.id}.md.bai ${meta.id}.md.bam.bai
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        picard: \$(\$PICARD_BIN MarkDuplicates --version 2>&1 | tail -n 1 || echo unknown)
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}.md.bam ${meta.id}.md.bam.bai ${meta.id}.markdup.metrics.txt
    printf '"%s":\\n    picard: stub\\n' "${task.process}" > versions.yml
    """
}
