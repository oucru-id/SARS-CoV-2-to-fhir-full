process CHOPPER {
    tag "${meta.id}"
    label 'process_low'
    conda "bioconda::chopper=0.12.0"
    container "quay.io/biocontainers/chopper:0.12.0--hcdda2d0_0"

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${meta.id}.trimmed.fastq.gz"), emit: reads
    path "${meta.id}.chopper.log",                        emit: log
    path "versions.yml",                                  emit: versions

    script:
    def min_len = meta.min_len ?: params.nanopore_min_l
    def max_len = meta.max_len ?: params.nanopore_max_l
    """
    zcat ${reads} \\
        | chopper \\
            --quality ${params.nanopore_min_q} \\
            --minlength ${min_len} \\
            --maxlength ${max_len} \\
            --threads ${task.cpus} \\
            2> ${meta.id}.chopper.log \\
        | gzip > ${meta.id}.trimmed.fastq.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        chopper: \$(chopper --version 2>&1 | sed 's/chopper //')
    END_VERSIONS
    """

    stub:
    """
    echo | gzip > ${meta.id}.trimmed.fastq.gz
    touch ${meta.id}.chopper.log
    printf '"%s":\\n    chopper: stub\\n' "${task.process}" > versions.yml
    """
}
