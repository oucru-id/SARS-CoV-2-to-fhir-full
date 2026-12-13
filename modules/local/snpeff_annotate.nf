process SNPEFF_ANNOTATE {
    tag "${meta.id}"
    label 'process_low'
    conda "bioconda::snpeff=5.2"
    container "quay.io/biocontainers/snpeff:5.2--hdfd78af_1"

    input:
    tuple val(meta), path(vcf), path(tbi), path(reference)
    path snpeff_db

    output:
    tuple val(meta), path("${meta.id}.annotated.vcf.gz"), emit: vcf
    path "${meta.id}.snpeff.csv",                          emit: csv
    path "versions.yml",                                  emit: versions

    script:
    """
    if [[ "${vcf}" == *.gz ]]; then
        gzip -dc ${vcf} > input.vcf
    else
        cp ${vcf} input.vcf
    fi

    cat > run_snpeff.config <<EOF
data.dir = \$PWD/${snpeff_db}
${params.contig}.genome : SARS-CoV-2 (${params.contig})
${params.contig}.chromosomes : ${params.contig}
EOF

    snpEff \\
        -config run_snpeff.config \\
        -dataDir "\$PWD/${snpeff_db}" \\
        -csvStats ${meta.id}.snpeff.csv \\
        -noLog \\
        ${params.contig} \\
        input.vcf > ${meta.id}.annotated.vcf

    gzip -f ${meta.id}.annotated.vcf

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        snpeff: \$(snpEff -version 2>&1 | sed 's/.*SnpEff\\s*//' | awk '{print \$1}')
    END_VERSIONS
    """

    stub:
    """
    printf '##fileformat=VCFv4.2\\n#CHROM\\tPOS\\tID\\tREF\\tALT\\tQUAL\\tFILTER\\tINFO\\n' | gzip > ${meta.id}.annotated.vcf.gz
    touch ${meta.id}.snpeff.csv
    printf '"%s":\\n    snpeff: stub\\n' "${task.process}" > versions.yml
    """
}
