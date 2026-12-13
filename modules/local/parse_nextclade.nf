process PARSE_NEXTCLADE {
    tag "${meta.id}"
    label 'process_single'
    conda "conda-forge::python=3.12"
    container "quay.io/biocontainers/python:3.12.12"

    input:
    tuple val(meta), path(consensus, stageAs: 'cons/*'), path(coverage_json), path(nextclade_csv, stageAs: 'nc/*')
    path dataset_dir, stageAs: 'ds/*'
    path who_table
    path pangolin_csv, stageAs: 'pang/*'

    output:
    tuple val(meta), path("${meta.id}.lineage.json"), emit: json
    path "versions.yml",                              emit: versions

    script:
    def cons_arg = consensus.name != 'NO_FILE' ? "--consensus ${consensus}" : ""
    def csv_arg  = nextclade_csv.name != 'NO_FILE' ? "--nextclade_csv ${nextclade_csv}" : ""
    def ds_arg   = dataset_dir.name != 'NO_FILE' ? "--dataset ${dataset_dir}" : ""
    def pang_arg = pangolin_csv.name != 'NO_FILE' ? "--pangolin_csv ${pangolin_csv}" : ""
    """
    parse_nextclade.py \\
        --sample_id '${meta.id}' \\
        --coverage_json ${coverage_json} \\
        --who_table ${who_table} \\
        --min_completeness ${params.min_completeness} \\
        --output ${meta.id}.lineage.json \\
        ${cons_arg} \\
        ${csv_arg} \\
        ${ds_arg} \\
        ${pang_arg}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    """
    echo '{"sample_id": "${meta.id}", "lineage": "BA.2", "clade": "21L", "qc_status": "PASS"}' > ${meta.id}.lineage.json
    printf '"%s":\\n    python: stub\\n' "${task.process}" > versions.yml
    """
}
