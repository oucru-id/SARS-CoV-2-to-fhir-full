process IVAR_VARIANTS {
    tag "${meta.id}"
    label 'process_medium'
    conda "bioconda::ivar=1.4.4 bioconda::samtools=1.19.2"
    container "quay.io/biocontainers/ivar:1.4.4--h077b44d_0"

    input:
    tuple val(meta), path(bam), path(bai), path(reference)

    output:
    tuple val(meta), path("${meta.id}.tsv"), path(reference), emit: tsv
    path "versions.yml",                                      emit: versions

    script:
    """
    samtools mpileup \\
        --ignore-overlaps \\
        --count-orphans \\
        --no-BAQ \\
        --max-depth ${params.mpileup_max_depth} \\
        --min-BQ ${params.min_base_quality} \\
        --reference ${reference} \\
        ${bam} \\
        | ivar variants \\
            -t ${params.variant_min_af} \\
            -q ${params.min_base_quality} \\
            -m ${params.consensus_min_depth} \\
            -r ${reference} \\
            -p ${meta.id}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        ivar: \$(ivar version | head -n 1 | sed 's/iVar version //')
        samtools: \$(samtools --version | head -n 1 | sed 's/samtools //')
    END_VERSIONS
    """

    stub:
    """
    printf 'REGION\\tPOS\\tREF\\tALT\\tREF_DP\\tREF_RV\\tREF_QUAL\\tALT_DP\\tALT_RV\\tALT_QUAL\\tALT_FREQ\\tTOTAL_DP\\tPVAL\\tPASS\\tGFF_FEATURE\\tREF_CODON\\tREF_AA\\tALT_CODON\\tALT_AA\\n' > ${meta.id}.tsv
    printf '"%s":\\n    ivar: stub\\n' "${task.process}" > versions.yml
    """
}
