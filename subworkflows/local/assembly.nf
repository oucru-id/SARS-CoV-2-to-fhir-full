include { CUTADAPT      } from '../../modules/local/cutadapt'
include { MEGAHIT       } from '../../modules/local/megahit'
include { BLAST_CONTIGS } from '../../modules/local/blast_contigs'
include { ABACAS        } from '../../modules/local/abacas'
include { QUAST         } from '../../modules/local/quast'
include { asFlag        } from './utils_params'

workflow ASSEMBLY {
    take:
    illumina_reads // [meta, [r1, r2]]
    consensus      // [meta, fasta]
    reference
    gff

    main:
    ch_versions = channel.empty()

    illumina_reads
        .branch { meta, _r ->
            trim: meta.primer_fasta != null
            keep: true
        }
        .set { by_scheme }

    CUTADAPT(by_scheme.trim.map { meta, r -> [meta, r, file(meta.primer_fasta)] })
    ch_prepped = CUTADAPT.out.reads.mix(by_scheme.keep)
    ch_versions = ch_versions.mix(CUTADAPT.out.versions)

    MEGAHIT(ch_prepped)
    BLAST_CONTIGS(MEGAHIT.out.contigs, reference)
    ch_versions = ch_versions.mix(MEGAHIT.out.versions, BLAST_CONTIGS.out.versions)

    if (!asFlag(params.skip_abacas)) {
        ABACAS(MEGAHIT.out.contigs, reference)
        ch_versions = ch_versions.mix(ABACAS.out.versions)
    }

    if (!asFlag(params.skip_quast)) {
        ch_to_assess = MEGAHIT.out.contigs.map { _meta, f -> f }
            .mix(consensus.filter { _meta, f -> f.name != 'NO_FILE' }.map { _meta, f -> f })
            .collect()
        QUAST(ch_to_assess, reference, gff)
        ch_versions = ch_versions.mix(QUAST.out.versions)
    }

    emit:
    contigs  = MEGAHIT.out.contigs
    blast    = BLAST_CONTIGS.out.hits
    versions = ch_versions
}
