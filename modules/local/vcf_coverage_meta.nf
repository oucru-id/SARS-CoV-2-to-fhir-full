process VCF_COVERAGE_META {
    tag "${meta.id}"
    label 'process_single'
    conda "conda-forge::python=3.12"
    container "quay.io/biocontainers/python:3.12.12"

    input:
    tuple val(meta), path(vcf), path(tbi), path(reference)

    output:
    tuple val(meta), path("${meta.id}.coverage.json"), emit: coverage
    path "versions.yml",                               emit: versions

    script:
    """
    summarize_coverage.py \\
        --mode vcf \\
        --sample_id '${meta.id}' \\
        --reference ${reference} \\
        --output_json ${meta.id}.coverage.json

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    """
    echo '{"sample_id": "${meta.id}", "assessed": false, "status": "submitted_vcf"}' > ${meta.id}.coverage.json
    printf '"%s":\\n    python: stub\\n' "${task.process}" > versions.yml
    """
}
