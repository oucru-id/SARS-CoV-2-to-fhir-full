process BOWTIE2_ALIGN {
    tag "${meta.id}"
    label 'process_high'
    conda "bioconda::bowtie2=2.5.5"
    container "quay.io/biocontainers/bowtie2:2.5.5--h63e9258_2"

    input:
    tuple val(meta), path(reads), path(reference)
    path index_dir

    output:
    tuple val(meta), path("${meta.id}.sam"), path(reference), emit: sam
    path "${meta.id}.bowtie2.log",                             emit: log
    path "versions.yml",                                      emit: versions

    script:
    """
    bowtie2 \\
        --threads ${task.cpus} \\
        -x ${index_dir}/${params.contig} \\
        -1 ${reads[0]} -2 ${reads[1]} \\
        --rg-id ${meta.id} --rg "SM:${meta.id}" --rg "PL:ILLUMINA" \\
        -S ${meta.id}.sam \\
        2> ${meta.id}.bowtie2.log

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bowtie2: \$(bowtie2 --version | head -n 1 | awk '{print \$NF}')
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}.sam ${meta.id}.bowtie2.log
    printf '"%s":\\n    bowtie2: stub\\n' "${task.process}" > versions.yml
    """
}
