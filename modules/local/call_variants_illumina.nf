process CALL_VARIANTS_ILLUMINA {
    tag "${meta.id}"
    label 'process_medium'
    conda "bioconda::bcftools=1.19"
    container "quay.io/biocontainers/bcftools:1.19--h8b25389_1"

    input:
    tuple val(meta), path(bam), path(bai), path(reference)

    output:
    tuple val(meta), path("${meta.id}.filtered.vcf.gz"), path("${meta.id}.filtered.vcf.gz.tbi"), path(reference),   emit: vcf
    tuple val(meta), path("${meta.id}.consensus.vcf.gz"), path("${meta.id}.consensus.vcf.gz.tbi"), path(reference), emit: consensus_vcf
    path "versions.yml",                                                                                           emit: versions

    script:
    """
    bcftools mpileup \\
        --ignore-RG \\
        --count-orphans \\
        --no-BAQ \\
        -a FORMAT/AD,FORMAT/DP \\
        -d ${params.mpileup_max_depth} \\
        -Q ${params.min_base_quality} \\
        -q 20 \\
        -f ${reference} \\
        ${bam} \\
    | bcftools call --ploidy 1 -mv -Ou \\
    | bcftools norm -f ${reference} -m -any -Oz -o ${meta.id}.raw.vcf.gz

    bcftools filter \\
        -i "FORMAT/DP>=${params.consensus_min_depth} && QUAL>=${params.variant_min_quality} && (FORMAT/AD[0:1]/FORMAT/DP)>=${params.variant_min_af}" \\
        ${meta.id}.raw.vcf.gz \\
        -Oz -o ${meta.id}.filtered.vcf.gz
    bcftools index -t ${meta.id}.filtered.vcf.gz

    bcftools filter \\
        -i "FORMAT/DP>=${params.consensus_min_depth} && QUAL>=${params.variant_min_quality} && (FORMAT/AD[0:1]/FORMAT/DP)>=${params.consensus_min_af}" \\
        ${meta.id}.raw.vcf.gz \\
        -Oz -o ${meta.id}.consensus.vcf.gz
    bcftools index -t ${meta.id}.consensus.vcf.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version | head -n 1 | sed 's/bcftools //')
    END_VERSIONS
    """

    stub:
    """
    printf '##fileformat=VCFv4.2\\n#CHROM\\tPOS\\tID\\tREF\\tALT\\tQUAL\\tFILTER\\tINFO\\n' | gzip > ${meta.id}.filtered.vcf.gz
    touch ${meta.id}.filtered.vcf.gz.tbi
    cp ${meta.id}.filtered.vcf.gz ${meta.id}.consensus.vcf.gz
    touch ${meta.id}.consensus.vcf.gz.tbi
    printf '"%s":\\n    bcftools: stub\\n' "${task.process}" > versions.yml
    """
}
