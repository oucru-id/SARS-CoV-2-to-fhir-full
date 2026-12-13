process SAMPLE_REPORT {
    tag "${meta.id}"
    label 'process_single'
    conda "conda-forge::python=3.12"
    container "quay.io/biocontainers/python:3.12.12"

    input:
    tuple val(meta), path(annotated_vcf, stageAs: 'vcf/*'), path(lineage_json, stageAs: 'lin/*'), path(coverage_json)

    output:
    path "${meta.id}.summary_report.txt", emit: report
    path "versions.yml",                  emit: versions

    script:
    def vcf_arg = annotated_vcf.name != 'NO_FILE' ? "--annotated_vcf ${annotated_vcf}" : ""
    def lin_arg = lineage_json.name != 'NO_FILE' ? "--lineage_json ${lineage_json}" : ""
    """
    generate_sample_report.py \\
        --sample_id '${meta.id}' \\
        --platform '${meta.platform}' \\
        --protocol '${meta.protocol ?: 'unknown'}' \\
        --primer_scheme '${meta.primer_scheme ?: 'none'}' \\
        --reference '${params.contig} (${params.fhir_reference_accession})' \\
        --coverage_json ${coverage_json} \\
        ${vcf_arg} \\
        ${lin_arg} \\
        --output_dir .

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}.summary_report.txt
    printf '"%s":\\n    python: stub\\n' "${task.process}" > versions.yml
    """
}
