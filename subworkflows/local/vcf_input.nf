include { VCF_NORMALIZE     } from '../../modules/local/vcf_normalize'
include { VCF_COVERAGE_META } from '../../modules/local/vcf_coverage_meta'

workflow VCF_INPUT {
    take:
    vcfs      // [meta, vcf]
    reference
    fai

    main:
    VCF_NORMALIZE(vcfs, reference, fai)
    VCF_COVERAGE_META(VCF_NORMALIZE.out.vcf)

    emit:
    vcf      = VCF_NORMALIZE.out.vcf
    coverage = VCF_COVERAGE_META.out.coverage
    versions = VCF_NORMALIZE.out.versions.mix(VCF_COVERAGE_META.out.versions)
}
