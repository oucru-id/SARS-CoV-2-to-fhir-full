include { BOWTIE2_ALIGN          } from '../../modules/local/bowtie2_align'
include { SAMTOOLS_SORT          } from '../../modules/local/samtools_sort'
include { IVAR_TRIM              } from '../../modules/local/ivar_trim'
include { MARK_DUPLICATES        } from '../../modules/local/mark_duplicates'
include { MOSDEPTH               } from '../../modules/local/mosdepth'
include { SUMMARIZE_COVERAGE     } from '../../modules/local/summarize_coverage'
include { CALL_VARIANTS_ILLUMINA } from '../../modules/local/call_variants_illumina'
include { IVAR_VARIANTS          } from '../../modules/local/ivar_variants'
include { IVAR_TSV_TO_VCF        } from '../../modules/local/ivar_tsv_to_vcf'
include { BGZIP_TABIX_VCF        } from '../../modules/local/bgzip_tabix_vcf'
include { BUILD_CONSENSUS        } from '../../modules/local/build_consensus'
include { asFlag                 } from './utils_params'

workflow CONSENSUS_ILLUMINA {
    take:
    reads         // [meta, [r1, r2]]
    reference
    bowtie2_index

    main:
    ch_versions = channel.empty()

    BOWTIE2_ALIGN(reads.map { meta, r -> [meta, r, reference] }, bowtie2_index)
    SAMTOOLS_SORT(BOWTIE2_ALIGN.out.sam)
    ch_versions = ch_versions.mix(BOWTIE2_ALIGN.out.versions, SAMTOOLS_SORT.out.versions)

    SAMTOOLS_SORT.out.bam
        .branch { meta, _bam, _bai, _ref ->
            clip: meta.primer_bed != null
            keep: true
        }
        .set { by_scheme }

    IVAR_TRIM(by_scheme.clip.map { meta, bam, bai, ref -> [meta, bam, bai, ref, file(meta.primer_bed)] })
    ch_trimmed = IVAR_TRIM.out.bam.mix(by_scheme.keep)
    ch_versions = ch_versions.mix(IVAR_TRIM.out.versions)

    if (!asFlag(params.skip_markduplicates)) {
        MARK_DUPLICATES(ch_trimmed)
        ch_bam = MARK_DUPLICATES.out.bam
        ch_dup_mqc = MARK_DUPLICATES.out.metrics.map { m -> [[:], m] }
        ch_versions = ch_versions.mix(MARK_DUPLICATES.out.versions)
    } else {
        ch_bam = ch_trimmed
        ch_dup_mqc = channel.empty()
    }

    MOSDEPTH(ch_bam)
    SUMMARIZE_COVERAGE(MOSDEPTH.out.coverage)
    ch_versions = ch_versions.mix(MOSDEPTH.out.versions, SUMMARIZE_COVERAGE.out.versions)

    if (params.variant_caller == 'ivar') {
        IVAR_VARIANTS(ch_bam)
        IVAR_TSV_TO_VCF(IVAR_VARIANTS.out.tsv)
        ch_bgz_in = IVAR_TSV_TO_VCF.out.raw_vcf
            .map { meta, vcf, ref -> [meta.id, meta, vcf, ref] }
            .join(IVAR_TSV_TO_VCF.out.raw_consensus_vcf.map { meta, cvcf, _ref -> [meta.id, cvcf] },
                  failOnMismatch: true, failOnDuplicate: true)
            .map { _id, meta, vcf, ref, cvcf -> [meta, vcf, cvcf, ref] }
        BGZIP_TABIX_VCF(ch_bgz_in)
        ch_vcf           = BGZIP_TABIX_VCF.out.vcf
        ch_consensus_vcf = BGZIP_TABIX_VCF.out.consensus_vcf
        ch_versions = ch_versions.mix(IVAR_VARIANTS.out.versions, IVAR_TSV_TO_VCF.out.versions, BGZIP_TABIX_VCF.out.versions)
    } else {
        CALL_VARIANTS_ILLUMINA(ch_bam)
        ch_vcf           = CALL_VARIANTS_ILLUMINA.out.vcf
        ch_consensus_vcf = CALL_VARIANTS_ILLUMINA.out.consensus_vcf
        ch_versions = ch_versions.mix(CALL_VARIANTS_ILLUMINA.out.versions)
    }

    ch_cons_in = ch_consensus_vcf
        .map { meta, vcf, tbi, ref -> [meta.id, meta, vcf, tbi, ref] }
        .join(SUMMARIZE_COVERAGE.out.mask.map { meta, mask -> [meta.id, mask] },
              failOnMismatch: true, failOnDuplicate: true)
        .map { _id, meta, vcf, tbi, ref, mask -> [meta, vcf, tbi, ref, mask] }

    BUILD_CONSENSUS(ch_cons_in)
    ch_versions = ch_versions.mix(BUILD_CONSENSUS.out.versions)

    ch_mqc = MOSDEPTH.out.mqc
        .mix(BOWTIE2_ALIGN.out.log.map { l -> [[:], l] })
        .mix(SAMTOOLS_SORT.out.stats.map { s -> [[:], s] })
        .mix(SAMTOOLS_SORT.out.flagstat.map { f -> [[:], f] })
        .mix(ch_dup_mqc)

    emit:
    consensus = BUILD_CONSENSUS.out.consensus
    vcf       = ch_vcf
    coverage  = SUMMARIZE_COVERAGE.out.json
    mqc       = ch_mqc
    versions  = ch_versions
}
