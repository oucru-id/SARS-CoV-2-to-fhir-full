include { MINIMAP2_ALIGN     } from '../../modules/local/minimap2_align'
include { AMPLICONCLIP       } from '../../modules/local/ampliconclip'
include { MOSDEPTH           } from '../../modules/local/mosdepth'
include { SUMMARIZE_COVERAGE } from '../../modules/local/summarize_coverage'
include { MEDAKA_VARIANT     } from '../../modules/local/medaka_variant'
include { BUILD_CONSENSUS    } from '../../modules/local/build_consensus'

workflow CONSENSUS_NANOPORE {
    take:
    reads     // [meta, fastq]
    reference

    main:
    ch_versions = channel.empty()

    MINIMAP2_ALIGN(reads.map { meta, r -> [meta, r, reference] })
    ch_versions = ch_versions.mix(MINIMAP2_ALIGN.out.versions)

    MINIMAP2_ALIGN.out.bam
        .branch { meta, _bam, _bai, _ref ->
            clip: meta.primer_bed != null
            keep: true
        }
        .set { by_scheme }

    AMPLICONCLIP(by_scheme.clip.map { meta, bam, bai, ref -> [meta, bam, bai, ref, file(meta.primer_bed)] })
    ch_bam = AMPLICONCLIP.out.bam.mix(by_scheme.keep)
    ch_versions = ch_versions.mix(AMPLICONCLIP.out.versions)

    MOSDEPTH(ch_bam)
    SUMMARIZE_COVERAGE(MOSDEPTH.out.coverage)
    MEDAKA_VARIANT(ch_bam)

    ch_cons_in = MEDAKA_VARIANT.out.vcf
        .map { meta, vcf, tbi, ref -> [meta.id, meta, vcf, tbi, ref] }
        .join(SUMMARIZE_COVERAGE.out.mask.map { meta, mask -> [meta.id, mask] },
              failOnMismatch: true, failOnDuplicate: true)
        .map { _id, meta, vcf, tbi, ref, mask -> [meta, vcf, tbi, ref, mask] }

    BUILD_CONSENSUS(ch_cons_in)

    ch_versions = ch_versions.mix(
        MOSDEPTH.out.versions,
        SUMMARIZE_COVERAGE.out.versions,
        MEDAKA_VARIANT.out.versions,
        BUILD_CONSENSUS.out.versions
    )

    ch_mqc = MOSDEPTH.out.mqc
        .mix(MINIMAP2_ALIGN.out.stats.map { s -> [[:], s] })
        .mix(MINIMAP2_ALIGN.out.flagstat.map { f -> [[:], f] })

    emit:
    consensus = BUILD_CONSENSUS.out.consensus
    vcf       = MEDAKA_VARIANT.out.vcf
    coverage  = SUMMARIZE_COVERAGE.out.json
    mqc       = ch_mqc
    versions  = ch_versions
}
