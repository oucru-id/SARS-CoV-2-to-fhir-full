include { asFlag } from '../../subworkflows/local/utils_params'

process FHIR_GENOMIC {
    tag "${meta.id}"
    label 'process_single'
    conda "conda-forge::python=3.12"
    container "quay.io/biocontainers/python:3.12.12"

    input:
    tuple val(meta), path(consensus, stageAs: 'cons/*'), path(annotated_vcf, stageAs: 'vcf/*'), path(lineage_json, stageAs: 'lin/*'), path(coverage_json)
    path gff

    output:
    tuple val(meta), path("${meta.id}.genomic.fhir.json"), emit: json
    path "versions.yml",                                   emit: versions

    script:
    def args = []
    if (consensus.name != 'NO_FILE')          args << "--consensus ${consensus}"
    if (annotated_vcf.name != 'NO_FILE')      args << "--vcf ${annotated_vcf}"
    if (lineage_json.name != 'NO_FILE')       args << "--lineage_json ${lineage_json}"
    if (asFlag(params.fhir_include_sequence)) args << "--include_sequence"
    if (params.performer_org_id)              args << "--performer_org_id '${params.performer_org_id}'"
    if (params.performer_org_name)            args << "--performer_org_name '${params.performer_org_name}'"
    if (params.identifier_system_base)        args << "--identifier_system_base '${params.identifier_system_base}'"
    """
    covfhir_genomic.py \\
        --sample_id '${meta.id}' \\
        --coverage_json ${coverage_json} \\
        --gff ${gff} \\
        --reference_accession '${params.fhir_reference_accession}' \\
        --output ${meta.id}.genomic.fhir.json \\
        --fhir_profile ${params.fhir_profile} \\
        --pipeline_version '${workflow.manifest.version}' \\
        --variant_caller '${params.variant_caller}' \\
        --consensus_min_depth ${params.consensus_min_depth} \\
        --consensus_min_af ${params.consensus_min_af} \\
        --variant_min_af ${params.variant_min_af} \\
        --variant_min_quality ${params.variant_min_quality} \\
        --min_completeness ${params.min_completeness} \\
        --host_removal '${asFlag(params.skip_host_removal) ? 'disabled' : params.hostile_index_name}' \\
        ${args.join(' ')}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
        fhir_profile: ${params.fhir_profile}
    END_VERSIONS
    """

    stub:
    """
    echo '{"resourceType": "Bundle", "type": "collection", "entry": [{"resource": {"resourceType": "DiagnosticReport", "id": "${meta.id}-genomic-report"}}]}' > ${meta.id}.genomic.fhir.json
    printf '"%s":\\n    python: stub\\n' "${task.process}" > versions.yml
    """
}
