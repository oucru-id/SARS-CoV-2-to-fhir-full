process SNPEFF_BUILD {
    tag "${params.contig}"
    label 'process_low'
    conda "bioconda::snpeff=5.2"
    container "quay.io/biocontainers/snpeff:5.2--hdfd78af_1"

    input:
    path reference
    path gff

    output:
    path "snpeff_db",    emit: db
    path "versions.yml", emit: versions

    script:
    """
    mkdir -p snpeff_db/${params.contig}
    cp -L ${gff}       snpeff_db/${params.contig}/genes.gff
    cp -L ${reference} snpeff_db/${params.contig}/sequences.fa

    cat > snpeff_db/snpEff.config <<EOF
data.dir = ./snpeff_db
${params.contig}.genome : SARS-CoV-2 (${params.contig})
${params.contig}.chromosomes : ${params.contig}
EOF

    snpEff build -gff3 -v -noCheckCds -noCheckProtein \\
        -config snpeff_db/snpEff.config \\
        -dataDir "\$PWD/snpeff_db" \\
        ${params.contig}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        snpeff: \$(snpEff -version 2>&1 | sed 's/.*SnpEff\\s*//' | awk '{print \$1}')
    END_VERSIONS
    """

    stub:
    """
    mkdir -p snpeff_db/${params.contig}
    touch snpeff_db/snpEff.config snpeff_db/${params.contig}/snpEffectPredictor.bin
    printf '"%s":\\n    snpeff: stub\\n' "${task.process}" > versions.yml
    """
}
