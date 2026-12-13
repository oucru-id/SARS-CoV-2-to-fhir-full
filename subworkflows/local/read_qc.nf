include { FASTQC        } from '../../modules/local/fastqc'
include { FASTP         } from '../../modules/local/fastp'
include { NANOPLOT      } from '../../modules/local/nanoplot'
include { CHOPPER       } from '../../modules/local/chopper'
include { HOSTILE_CLEAN } from '../../modules/local/hostile_clean'
include { asFlag        } from './utils_params'

workflow READ_QC {
    take:
    illumina_reads
    ont_reads
    hostile_index

    main:
    ch_versions = channel.empty()

    FASTQC(illumina_reads)
    FASTP(illumina_reads)
    NANOPLOT(ont_reads)
    CHOPPER(ont_reads)

    ch_versions = ch_versions.mix(
        FASTQC.out.versions,
        FASTP.out.versions,
        NANOPLOT.out.versions,
        CHOPPER.out.versions
    )

    ch_qc = FASTQC.out.zip
        .mix(FASTP.out.json, NANOPLOT.out.stats)

    if (!asFlag(params.skip_host_removal)) {
        HOSTILE_CLEAN(FASTP.out.reads.mix(CHOPPER.out.reads), hostile_index)
        ch_ill_clean = HOSTILE_CLEAN.out.reads.filter { meta, _r -> meta.platform == 'illumina' }
        ch_ont_clean = HOSTILE_CLEAN.out.reads.filter { meta, _r -> meta.platform == 'ont' }
        ch_qc        = ch_qc.mix(HOSTILE_CLEAN.out.log.map { log_f -> [[:], log_f] })
        ch_versions  = ch_versions.mix(HOSTILE_CLEAN.out.versions)
    } else {
        ch_ill_clean = FASTP.out.reads
        ch_ont_clean = CHOPPER.out.reads
    }

    emit:
    illumina_reads = ch_ill_clean
    ont_reads      = ch_ont_clean
    qc             = ch_qc
    versions       = ch_versions
}
