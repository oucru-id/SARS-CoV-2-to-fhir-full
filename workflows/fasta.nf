#!/usr/bin/env nextflow

nextflow.enable.dsl = 2


process FASTA_PREP {
    tag "$meta.id"

    input:
    tuple val(meta), path(fasta)

    output:
    tuple val(meta), path("${meta.id}.consensus.fa"), emit: consensus
    tuple val(meta), path("${meta.id}.refnamed.fa"),  emit: refnamed

    script:
    """

    awk -v s="${meta.id}" 'NR==1 {print ">" s; next} /^>/ {exit} {print}' \\
        ${fasta} > ${meta.id}.consensus.fa

    awk -v c="${params.contig}" 'NR==1 {print ">" c; next} /^>/ {exit} {print}' \\
        ${fasta} > ${meta.id}.refnamed.fa

    if [ ! -s ${meta.id}.consensus.fa ]; then
        echo "ERROR: ${fasta} yielded no sequence" >&2
        exit 1
    fi
    """

    stub:
    """
    echo ">${meta.id}" > ${meta.id}.consensus.fa
    echo "ACGT" >> ${meta.id}.consensus.fa
    echo ">${params.contig}" > ${meta.id}.refnamed.fa
    echo "ACGT" >> ${meta.id}.refnamed.fa
    """
}

process CONSENSUS_TO_VCF {
    tag "$meta.id"
    publishDir "${params.results_dir}/variants", mode: 'copy', pattern: '*_coverage*.bed'

    input:
    tuple val(meta), path(refnamed)
    path reference

    output:
    tuple val(meta), path("${meta.id}.vcf.gz"), emit: vcf
    path "${meta.id}_coverage*.bed",            emit: coverage, optional: true

    script:
    """
    cp -L ${reference} reference.fasta
    samtools faidx reference.fasta

    medaka tools consensus2vcf \\
        --out_prefix ${meta.id} \\
        ${refnamed} \\
        reference.fasta

    awk 'BEGIN{FS=OFS="\\t"} /^#/ {print; next} {\$7="PASS"; print}' \\
        ${meta.id}.vcf > ${meta.id}.pass.vcf

    bcftools sort ${meta.id}.pass.vcf -Oz -o ${meta.id}.vcf.gz
    tabix -f -p vcf ${meta.id}.vcf.gz

    n=\$(bcftools view -H ${meta.id}.vcf.gz | wc -l)
    echo "${meta.id}: \${n} variants from consensus alignment"
    """

    stub:
    "echo | gzip > ${meta.id}.vcf.gz"
}

process FASTA_STATS {
    tag "$meta.id"
    publishDir "${params.results_dir}/consensus", mode: 'copy'

    input:
    tuple val(meta), path(consensus)

    output:
    tuple val(meta), path("${meta.id}.consensus.fa"),       emit: fasta
    tuple val(meta), path("${meta.id}.consensus_stats.tsv"), emit: stats

    script:
    """
    python3 ${projectDir}/scripts/consensus_stats.py \\
        --fasta ${consensus} \\
        --sample ${meta.id} \\
        --min-coverage ${params.min_coverage} \\
        --output ${meta.id}.consensus_stats.tsv
    """

    stub:
    "touch ${meta.id}.consensus_stats.tsv"
}

workflow FASTA_PROCESSING {
    take:
    fastas          
    reference

    main:
    prepped = FASTA_PREP(fastas)
    variants = CONSENSUS_TO_VCF(prepped.refnamed, reference)
    stats = FASTA_STATS(prepped.consensus)

    emit:
    vcf       = variants.vcf
    consensus = stats.fasta
    stats     = stats.stats
}
