process IVAR_TSV_TO_VCF {
    tag "${meta.id}"
    label 'process_single'
    conda "conda-forge::python=3.12"
    container "quay.io/biocontainers/python:3.12.12"

    input:
    tuple val(meta), path(tsv), path(reference)

    output:
    tuple val(meta), path("${meta.id}.filtered.vcf"), path(reference),  emit: raw_vcf
    tuple val(meta), path("${meta.id}.consensus.vcf"), path(reference), emit: raw_consensus_vcf
    path "versions.yml",                                                emit: versions

    script:
    """
    ivar_variants_to_vcf.py \\
        --input ${tsv} \\
        --output ${meta.id}.filtered.vcf \\
        --consensus_output ${meta.id}.consensus.vcf \\
        --consensus_min_af ${params.consensus_min_af} \\
        --contig ${params.contig} \\
        --sample '${meta.id}'

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    """
    printf '##fileformat=VCFv4.2\\n#CHROM\\tPOS\\tID\\tREF\\tALT\\tQUAL\\tFILTER\\tINFO\\n' > ${meta.id}.filtered.vcf
    cp ${meta.id}.filtered.vcf ${meta.id}.consensus.vcf
    printf '"%s":\\n    python: stub\\n' "${task.process}" > versions.yml
    """
}
