process QUAST {
    label 'process_medium'
    conda "bioconda::quast=5.3.0"
    container "quay.io/biocontainers/quast:5.3.0--py312pl5321hdcc493e_1"

    input:
    path assemblies
    path reference
    path gff

    output:
    path "quast_results/*",          emit: results
    path "quast_results/report.tsv", emit: report
    path "versions.yml",             emit: versions

    script:
    """
    QUAST_BIN=\$(command -v quast.py || command -v quast)
    "\$QUAST_BIN" \\
        -r ${reference} \\
        --features ${gff} \\
        --threads ${task.cpus} \\
        --min-contig 200 \\
        -o quast_results \\
        ${assemblies}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        quast: \$("\$QUAST_BIN" --version 2>&1 | sed 's/QUAST v//' | awk '{print \$1}')
    END_VERSIONS
    """

    stub:
    """
    mkdir -p quast_results
    touch quast_results/report.tsv
    printf '"%s":\\n    quast: stub\\n' "${task.process}" > versions.yml
    """
}
