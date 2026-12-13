process CUTADAPT {
    tag "${meta.id}"
    label 'process_medium'
    conda "bioconda::cutadapt=4.9"
    container "quay.io/biocontainers/cutadapt:4.9--py312h0fa9677_3"

    input:
    tuple val(meta), path(reads), path(primer_fasta)

    output:
    tuple val(meta), path("${meta.id}_{1,2}.primerless.fastq.gz"), emit: reads
    path "${meta.id}.cutadapt.log",                                  emit: log
    path "versions.yml",                                           emit: versions

    script:
    """
    cutadapt \\
        -g file:${primer_fasta} \\
        -G file:${primer_fasta} \\
        --overlap 5 \\
        --minimum-length 30 \\
        --error-rate 0.1 \\
        --times 2 \\
        --cores ${task.cpus} \\
        -o ${meta.id}_1.primerless.fastq.gz \\
        -p ${meta.id}_2.primerless.fastq.gz \\
        ${reads[0]} ${reads[1]} \\
        > ${meta.id}.cutadapt.log

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        cutadapt: \$(cutadapt --version)
    END_VERSIONS
    """

    stub:
    """
    echo | gzip > ${meta.id}_1.primerless.fastq.gz
    echo | gzip > ${meta.id}_2.primerless.fastq.gz
    touch ${meta.id}.cutadapt.log
    printf '"%s":\\n    cutadapt: stub\\n' "${task.process}" > versions.yml
    """
}
