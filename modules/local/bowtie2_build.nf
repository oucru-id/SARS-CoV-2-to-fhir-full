process BOWTIE2_BUILD {
    tag "${reference.name}"
    label 'process_low'
    conda "bioconda::bowtie2=2.5.5"
    container "quay.io/biocontainers/bowtie2:2.5.5--h63e9258_2"

    input:
    path reference

    output:
    path "bowtie2_index", emit: index
    path "versions.yml",  emit: versions

    script:
    """
    mkdir -p bowtie2_index
    bowtie2-build --threads ${task.cpus} ${reference} bowtie2_index/${params.contig}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bowtie2: \$(bowtie2 --version | head -n 1 | awk '{print \$NF}')
    END_VERSIONS
    """

    stub:
    """
    mkdir -p bowtie2_index
    touch bowtie2_index/${params.contig}.1.bt2
    printf '"%s":\\n    bowtie2: stub\\n' "${task.process}" > versions.yml
    """
}
