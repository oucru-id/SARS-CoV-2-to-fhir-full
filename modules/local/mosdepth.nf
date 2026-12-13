process MOSDEPTH {
    tag "${meta.id}"
    label 'process_low'
    conda "bioconda::mosdepth=0.3.6"
    container "quay.io/biocontainers/mosdepth:0.3.6--hd299d5a_0"

    input:
    tuple val(meta), path(bam), path(bai), path(reference)

    output:
    tuple val(meta), path("${meta.id}.per-base.bed.gz"), path("${meta.id}.mosdepth.summary.txt"), path(reference), emit: coverage
    tuple val(meta), path("${meta.id}.mosdepth.summary.txt"),                                                      emit: mqc
    path "versions.yml",                                                                                           emit: versions

    script:
    """
    mosdepth \\
        --by 200 \\
        --fast-mode \\
        --threads ${task.cpus} \\
        ${meta.id} \\
        ${bam}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        mosdepth: \$(mosdepth --version 2>&1 | sed 's/mosdepth //')
    END_VERSIONS
    """

    stub:
    """
    printf '%s\\t0\\t29903\\t50\\n' "${params.contig}" | gzip > ${meta.id}.per-base.bed.gz
    printf 'chrom\\tlength\\tbases\\tmean\\tmin\\tmax\\n%s\\t29903\\t1495150\\t50.0\\t50\\t50\\n' "${params.contig}" > ${meta.id}.mosdepth.summary.txt
    printf '"%s":\\n    mosdepth: stub\\n' "${task.process}" > versions.yml
    """
}
