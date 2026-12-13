process BLAST_CONTIGS {
    tag "${meta.id}"
    label 'process_low'
    conda "bioconda::blast=2.16.0"
    container "quay.io/biocontainers/blast:2.16.0--hc155240_2"

    input:
    tuple val(meta), path(contigs)
    path reference

    output:
    tuple val(meta), path("${meta.id}.blast.tsv"), emit: hits
    path "versions.yml",                           emit: versions

    script:
    """
    makeblastdb -in ${reference} -dbtype nucl -out ref_db > /dev/null

    printf 'qseqid\\tsseqid\\tpident\\tlength\\tmismatch\\tgapopen\\tqstart\\tqend\\tsstart\\tsend\\tevalue\\tbitscore\\tqlen\\tslen\\n' \\
        > ${meta.id}.blast.tsv

    if [ -s "${contigs}" ]; then
        blastn \\
            -query ${contigs} \\
            -db ref_db \\
            -outfmt '6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen' \\
            -num_threads ${task.cpus} \\
            -evalue 1e-10 \\
            >> ${meta.id}.blast.tsv
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        blast: \$(blastn -version | head -n 1 | sed 's/blastn: //')
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}.blast.tsv
    printf '"%s":\\n    blast: stub\\n' "${task.process}" > versions.yml
    """
}
