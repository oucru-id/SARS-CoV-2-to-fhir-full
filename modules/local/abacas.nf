process ABACAS {
    tag "${meta.id}"
    label 'process_low'
    conda "bioconda::abacas=1.3.1"
    container "quay.io/biocontainers/abacas:1.3.1--pl5321hdfd78af_3"

    input:
    tuple val(meta), path(contigs)
    path reference

    output:
    path "${meta.id}.abacas*", emit: results
    path "versions.yml",       emit: versions

    script:
    """
    ABACAS_BIN=\$(command -v abacas.pl || command -v abacas)
    "\$ABACAS_BIN" -r ${reference} -q ${contigs} -p nucmer -m -b -o ${meta.id}.abacas \\
        > ${meta.id}.abacas.log 2>&1 || {
        echo "abacas failed for ${meta.id}; see log" >> ${meta.id}.abacas.log
    }
    for f in ${contigs}_*; do
        [ -e "\$f" ] && mv "\$f" "${meta.id}.abacas.\${f##*_}" || true
    done
    touch ${meta.id}.abacas.log

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        abacas: 1.3.1
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}.abacas.log
    printf '"%s":\\n    abacas: stub\\n' "${task.process}" > versions.yml
    """
}
