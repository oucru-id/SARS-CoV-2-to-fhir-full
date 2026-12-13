include { SAMTOOLS_FAIDX } from '../../modules/local/samtools_faidx'
include { BOWTIE2_BUILD  } from '../../modules/local/bowtie2_build'
include { SNPEFF_BUILD   } from '../../modules/local/snpeff_build'
include { asFlag         } from './utils_params'

workflow PREPARE_REFERENCE {
    take:
    reference
    gff
    need_bowtie2
    need_snpeff
    no_file

    main:
    ch_versions = channel.empty()

    SAMTOOLS_FAIDX(reference)
    ch_versions = ch_versions.mix(SAMTOOLS_FAIDX.out.versions)

    if (need_bowtie2) {
        BOWTIE2_BUILD(reference)
        ch_bowtie2_index = BOWTIE2_BUILD.out.index
        ch_versions = ch_versions.mix(BOWTIE2_BUILD.out.versions)
    } else {
        ch_bowtie2_index = channel.value(no_file)
    }

    if (need_snpeff && !asFlag(params.skip_snpeff)) {
        if (params.snpeff_db) {
            ch_snpeff_db = channel.value(file(params.snpeff_db, checkIfExists: true))
        } else {
            SNPEFF_BUILD(reference, gff)
            ch_snpeff_db = SNPEFF_BUILD.out.db
            ch_versions = ch_versions.mix(SNPEFF_BUILD.out.versions)
        }
    } else {
        ch_snpeff_db = channel.value(no_file)
    }

    emit:
    fai           = SAMTOOLS_FAIDX.out.fai
    bowtie2_index = ch_bowtie2_index
    snpeff_db     = ch_snpeff_db
    versions      = ch_versions
}
