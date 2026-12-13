include { NEXTCLADE_DATASET_GET } from '../../modules/local/nextclade_dataset_get'
include { NEXTCLADE_RUN         } from '../../modules/local/nextclade_run'
include { PARSE_NEXTCLADE       } from '../../modules/local/parse_nextclade'

workflow LINEAGE {
    take:
    consensus_and_cov // [meta, consensus_fasta | NO_FILE, coverage_json]
    who_table
    pangolin_csv
    no_file

    main:
    ch_versions = channel.empty()

    ch_runnable = consensus_and_cov
        .filter { _meta, fasta, _cov -> fasta.name != 'NO_FILE' }
        .map { meta, fasta, _cov -> [meta, fasta] }

    if (params.nextclade_dir) {
        ch_dataset = channel.value(file(params.nextclade_dir, checkIfExists: true))
    } else {
        NEXTCLADE_DATASET_GET('nextstrain/sars-cov-2')
        ch_dataset = NEXTCLADE_DATASET_GET.out.dataset
        ch_versions = ch_versions.mix(NEXTCLADE_DATASET_GET.out.versions)
    }

    NEXTCLADE_RUN(ch_runnable, ch_dataset)
    ch_versions = ch_versions.mix(NEXTCLADE_RUN.out.versions)

    ch_parse_in = consensus_and_cov
        .map { meta, fasta, cov -> [meta.id, meta, fasta, cov] }
        .join(NEXTCLADE_RUN.out.csv.map { meta, csv -> [meta.id, csv] }, remainder: true)
        .map { _id, meta, fasta, cov, csv -> [meta, fasta, cov, csv ?: no_file] }

    PARSE_NEXTCLADE(ch_parse_in, ch_dataset, who_table, pangolin_csv)
    ch_versions = ch_versions.mix(PARSE_NEXTCLADE.out.versions)

    emit:
    lineage  = PARSE_NEXTCLADE.out.json
    csv      = NEXTCLADE_RUN.out.csv
    versions = ch_versions
}
