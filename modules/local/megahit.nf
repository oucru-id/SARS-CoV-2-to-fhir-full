process MEGAHIT {
    tag "${meta.id}"
    label 'process_high'
    conda "bioconda::megahit=1.2.9"
    container "quay.io/biocontainers/megahit:1.2.9--h43eeafb_5"

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${meta.id}.contigs.fa"), emit: contigs
    path "${meta.id}.megahit.log",                   emit: log
    path "versions.yml",                            emit: versions

    script:
    """
    megahit \\
        -1 ${reads[0]} -2 ${reads[1]} \\
        --presets meta-sensitive \\
        --num-cpu-threads ${task.cpus} \\
        --memory 0.4 \\
        --out-dir megahit_out \\
        --out-prefix ${meta.id} \\
        > ${meta.id}.megahit.log 2>&1

    cp megahit_out/${meta.id}.contigs.fa ${meta.id}.contigs.fa

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        megahit: \$(megahit --version 2>&1 | sed 's/MEGAHIT v//')
    END_VERSIONS
    """

    stub:
    """
    printf '>contig_1\\nACGTACGTACGT\\n' > ${meta.id}.contigs.fa
    touch ${meta.id}.megahit.log
    printf '"%s":\\n    megahit: stub\\n' "${task.process}" > versions.yml
    """
}
