process BGZIP_TABIX_VCF {
    tag "${meta.id}"
    label 'process_single'
    conda "bioconda::bcftools=1.19"
    container "quay.io/biocontainers/bcftools:1.19--h8b25389_1"

    input:
    tuple val(meta), path(filtered_vcf), path(consensus_vcf), path(reference)

    output:
    tuple val(meta), path("${meta.id}.filtered.vcf.gz"), path("${meta.id}.filtered.vcf.gz.tbi"), path(reference),   emit: vcf
    tuple val(meta), path("${meta.id}.consensus.vcf.gz"), path("${meta.id}.consensus.vcf.gz.tbi"), path(reference), emit: consensus_vcf
    path "versions.yml",                                                                                           emit: versions

    script:
    """
    bcftools norm -f ${reference} -m -any ${filtered_vcf} -Ou | bcftools sort -Oz -o ${meta.id}.filtered.vcf.gz
    bcftools index -t ${meta.id}.filtered.vcf.gz

    bcftools norm -f ${reference} -m -any ${consensus_vcf} -Ou | bcftools sort -Oz -o ${meta.id}.consensus.vcf.gz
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
