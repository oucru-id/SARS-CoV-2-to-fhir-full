include { asFlag } from '../../subworkflows/local/utils_params'

process IVAR_TRIM {
    tag "${meta.id}"
    label 'process_medium'
    conda "bioconda::ivar=1.4.4 bioconda::samtools=1.19.2"
    container "quay.io/biocontainers/ivar:1.4.4--h077b44d_0"

    input:
    tuple val(meta), path(bam), path(bai), path(reference), path(primer_bed)

    output:
    tuple val(meta), path("${meta.id}.trimmed.bam"), path("${meta.id}.trimmed.bam.bai"), path(reference), emit: bam
    path "${meta.id}.ivar_trim.log",                                                                      emit: log
    path "versions.yml",                                                                                  emit: versions

    script:
    def include_flag = asFlag(params.ivar_include_no_primer) ? '-e' : ''
    """
    ivar trim \\
        -b ${primer_bed} \\
        -p ${meta.id}.ivar \\
        -i ${bam} \\
        -q ${params.ivar_min_quality} \\
        -m ${params.ivar_min_length} \\
        ${include_flag} \\
        > ${meta.id}.ivar_trim.log 2>&1

    samtools sort -@ ${task.cpus} -o ${meta.id}.trimmed.bam ${meta.id}.ivar.bam
    samtools index ${meta.id}.trimmed.bam

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        ivar: \$(ivar version | head -n 1 | sed 's/iVar version //')
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}.trimmed.bam ${meta.id}.trimmed.bam.bai ${meta.id}.ivar_trim.log
    printf '"%s":\\n    ivar: stub\\n' "${task.process}" > versions.yml
    """
}
