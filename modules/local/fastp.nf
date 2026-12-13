process FASTP {
    tag "${meta.id}"
    label 'process_medium'
    conda "bioconda::fastp=0.23.4"
    container "quay.io/biocontainers/fastp:0.23.4--h125f33a_5"

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${meta.id}_R{1,2}_trimmed.fastq.gz"), emit: reads
    tuple val(meta), path("${meta.id}.fastp.json"),              emit: json
    path "${meta.id}.fastp.html",                                emit: html
    path "versions.yml",                                         emit: versions

    script:
    """
    fastp \\
        --in1 ${reads[0]} --in2 ${reads[1]} \\
        --out1 ${meta.id}_R1_trimmed.fastq.gz \\
        --out2 ${meta.id}_R2_trimmed.fastq.gz \\
        --cut_front --cut_tail --cut_mean_quality ${params.min_base_quality} \\
        --length_required ${params.illumina_min_len} \\
        --detect_adapter_for_pe \\
        --thread ${task.cpus} \\
        --json ${meta.id}.fastp.json \\
        --html ${meta.id}.fastp.html \\
        2> ${meta.id}.fastp.log

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        fastp: \$(fastp --version 2>&1 | sed 's/fastp //')
    END_VERSIONS
    """

    stub:
    """
    echo | gzip > ${meta.id}_R1_trimmed.fastq.gz
    echo | gzip > ${meta.id}_R2_trimmed.fastq.gz
    echo '{}' > ${meta.id}.fastp.json
    touch ${meta.id}.fastp.html
    printf '"%s":\\n    fastp: stub\\n' "${task.process}" > versions.yml
    """
}
