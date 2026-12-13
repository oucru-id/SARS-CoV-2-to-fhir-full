include { samplesheetToList   } from 'plugin/nf-schema'
include { PREPARE_REFERENCE   } from '../subworkflows/local/prepare_reference'
include { READ_QC             } from '../subworkflows/local/read_qc'
include { CONSENSUS_ILLUMINA  } from '../subworkflows/local/consensus_illumina'
include { CONSENSUS_NANOPORE  } from '../subworkflows/local/consensus_nanopore'
include { VCF_INPUT           } from '../subworkflows/local/vcf_input'
include { LINEAGE             } from '../subworkflows/local/lineage'
include { ASSEMBLY            } from '../subworkflows/local/assembly'
include { FHIR                } from '../subworkflows/local/fhir'
include { PREPARE_CONSENSUS   } from '../modules/local/prepare_consensus'
include { SNPEFF_ANNOTATE     } from '../modules/local/snpeff_annotate'
include { MULTIQC             } from '../modules/local/multiqc'
include { SAMPLE_REPORT       } from '../modules/local/sample_report'
include { asFlag              } from '../subworkflows/local/utils_params'

def fhirId(String id) {
    return id.replaceAll(/[^A-Za-z0-9\-]/, '-').replaceAll(/-+/, '-').replaceAll(/^-+|-+$/, '')
}

def present(value) {
    return value != null && value != [] && value.toString() != ''
}

def schemeReadLengths() {
    return [
        artic_v3    : [300, 700],
        artic_v4_1  : [300, 700],
        artic_v5_3_2: [300, 700],
        neb_vss2    : [300, 700],
        neb_vsl1    : [1400, 2300],
        none        : [params.nanopore_min_l as Integer, params.nanopore_max_l as Integer]
    ]
}

def resolvePrimerBed(String scheme, String sample) {
    if (params.primer_bed) {
        return file(params.primer_bed, checkIfExists: true).toString()
    }
    if (!scheme || scheme.toLowerCase() == 'none') {
        return null
    }
    def bed = file("${params.primer_scheme_dir}/${scheme}/primer.bed")
    if (!bed.exists()) {
        error "Sample '${sample}': primer scheme '${scheme}' has no primer.bed at ${bed}. Set primer_scheme to 'none' or provide --primer_bed."
    }
    return bed.toString()
}

def resolvePrimerFasta(String scheme) {
    if (!scheme || scheme.toLowerCase() == 'none') {
        return null
    }
    def fa = file("${params.primer_scheme_dir}/${scheme}/primers.fasta")
    return fa.exists() ? fa.toString() : null
}

def buildSampleMeta(String id, String rawPlatform, rawProtocol, rawScheme,
                    rawMedaka, rawMinLen, rawMaxLen) {
    def platform = rawPlatform == 'nanopore' ? 'ont' : rawPlatform
    def protocol = (present(rawProtocol) ? rawProtocol.toString() : params.protocol).toLowerCase()
    def scheme = present(rawScheme) ? rawScheme.toString() : params.primer_scheme
    if (protocol == 'metagenomic') {
        scheme = 'none'
    }
    if (platform == 'fasta') {
        protocol = 'assembled'
        scheme = 'none'
    }
    if (platform == 'vcf') {
        protocol = 'vcf'
        scheme = 'none'
    }

    def lengthsMap = schemeReadLengths()
    def lengths = lengthsMap[scheme] ?: lengthsMap['none']
    def min_len = present(rawMinLen) ? (rawMinLen as Integer) : lengths[0]
    def max_len = present(rawMaxLen) ? (rawMaxLen as Integer) : lengths[1]

    def primer_bed = (platform in ['illumina', 'ont'] && protocol == 'amplicon')
        ? resolvePrimerBed(scheme, id)
        : null
    def primer_fasta = (platform == 'illumina' && protocol == 'amplicon')
        ? resolvePrimerFasta(scheme)
        : null

    return [
        id           : id,
        platform     : platform,
        protocol     : protocol,
        primer_scheme: scheme,
        primer_bed   : primer_bed,
        primer_fasta : primer_fasta,
        medaka_model : present(rawMedaka) ? rawMedaka.toString() : params.medaka_model,
        min_len      : min_len,
        max_len      : max_len
    ]
}

def samplesFromSheet(String sheet) {
    def samples = []
    def rows = samplesheetToList(sheet, "${projectDir}/assets/schema_input.json")
    rows.eachWithIndex { row, index ->
        def raw = row[0]
        def fastq_1 = row[1]
        def fastq_2 = row[2]
        def fasta = row[3]
        def vcf = row[4]
        def line = index + 2
        def meta = buildSampleMeta(
            raw.id,
            raw.platform,
            raw.protocol,
            raw.primer_scheme,
            raw.medaka_model,
            raw.min_len,
            raw.max_len
        )
        if (meta.platform == 'illumina') {
            if (!present(fastq_1) || !present(fastq_2)) {
                error "samplesheet line ${line} (${meta.id}): illumina needs fastq_1 and fastq_2"
            }
            samples << [meta: meta, files: [fastq_1, fastq_2]]
        } else if (meta.platform == 'ont') {
            if (!present(fastq_1)) {
                error "samplesheet line ${line} (${meta.id}): ont needs fastq_1"
            }
            samples << [meta: meta, files: fastq_1]
        } else if (meta.platform == 'fasta') {
            if (!present(fasta)) {
                error "samplesheet line ${line} (${meta.id}): fasta needs a fasta column"
            }
            samples << [meta: meta, files: fasta]
        } else {
            if (!present(vcf)) {
                error "samplesheet line ${line} (${meta.id}): vcf needs a vcf column"
            }
            samples << [meta: meta, files: vcf]
        }
    }
    return samples
}

def samplesFromDirectories() {
    def samples = []
    if (params.reads_dir) {
        def pairs = [:]
        files("${params.reads_dir}/*_{1,2}_illumina.fastq.gz").each { f ->
            def id = f.name.replaceFirst(/_[12]_illumina\.fastq\.gz$/, '')
            pairs.computeIfAbsent(id) { [] } << f
        }
        pairs.keySet().sort().each { id ->
            def reads = pairs[id].sort { f -> f.name }
            if (reads.size() != 2) {
                error "Illumina sample ${id}: expected _1_illumina and _2_illumina files, found ${reads*.name}"
            }
            def meta = buildSampleMeta(id, 'illumina', null, null, null, null, null)
            samples << [meta: meta, files: reads]
        }
        files("${params.reads_dir}/*_ont.fastq.gz").sort { f -> f.name }.each { f ->
            def id = f.name.replaceFirst(/_ont\.fastq\.gz$/, '')
            def meta = buildSampleMeta(id, 'ont', null, null, null, null, null)
            samples << [meta: meta, files: f]
        }
    }
    if (params.fasta_dir) {
        def fastas = files("${params.fasta_dir}/*.fasta") + files("${params.fasta_dir}/*.fa") + files("${params.fasta_dir}/*.fna") + files("${params.fasta_dir}/*.fas")
        fastas.sort { f -> f.name }.each { f ->
            def id = f.name.replaceFirst(/\.(fasta|fa|fna|fas)$/, '')
            def meta = buildSampleMeta(id, 'fasta', 'assembled', 'none', null, null, null)
            samples << [meta: meta, files: f]
        }
    }
    if (params.vcf_dir) {
        def vcfs = files("${params.vcf_dir}/*.vcf") + files("${params.vcf_dir}/*.vcf.gz")
        vcfs.sort { f -> f.name }.each { f ->
            def id = f.name.replaceFirst(/\.vcf(\.gz)?$/, '')
            def meta = buildSampleMeta(id, 'vcf', 'vcf', 'none', null, null, null)
            samples << [meta: meta, files: f]
        }
    }
    return samples
}

def validateSamples(samples) {
    if (!samples) {
        error "No samples found. Give --input samplesheet.csv, or --reads_dir / --vcf_dir / --fasta_dir."
    }
    def seen = [:]
    def seenFhir = [:]
    samples.each { s ->
        def id = s.meta.id
        if (!(id ==~ /^[A-Za-z0-9][A-Za-z0-9._-]{0,39}$/)) {
            error "Sample id '${id}': use 1-40 letters, digits, '.', '_' or '-', starting with a letter or digit"
        }
        if (seen.containsKey(id)) {
            error "Sample id '${id}' appears more than once"
        }
        def fid = fhirId(id)
        if (seenFhir.containsKey(fid)) {
            error "Sample ids '${seenFhir[fid]}' and '${id}' become the same FHIR id '${fid}'; rename one"
        }
        if (id ==~ /^\d{16}$/) {
            log.warn "Sample id '${id}' looks like a 16-digit national ID (NIK). Sample ids appear in " +
                     "the PHI-free genomic output; use a laboratory accession instead."
        }
        if (s.meta.platform == 'ont' && !s.meta.medaka_model) {
            error "ONT sample '${id}' needs medaka_model in samplesheet or --medaka_model (e.g. r941_prom_sup_variant_g507)."
        }
        seen[id] = true
        seenFhir[fid] = id
    }
    if (params.fhir_server_url && !params.patient_metadata) {
        error "--fhir_server_url uploads linked bundles, which need --patient_metadata"
    }
}

workflow COVFHIR {
    main:
    def samples = params.input ? samplesFromSheet(params.input) : samplesFromDirectories()
    validateSamples(samples)
    def counts = samples.countBy { s -> s.meta.platform }
    log.info "Samples: ${samples.size()} (illumina: ${counts.illumina ?: 0}, ont: ${counts.ont ?: 0}, fasta: ${counts.fasta ?: 0}, vcf: ${counts.vcf ?: 0})"

    def no_file = file("${projectDir}/assets/NO_FILE", checkIfExists: true)
    def reference = file(params.reference, checkIfExists: true)
    def gff = file(params.gff, checkIfExists: true)
    def who_table = file(params.who_variant_table, checkIfExists: true)
    def pangolin_csv = params.pangolin_csv ? file(params.pangolin_csv, checkIfExists: true) : no_file
    def hostile_index = params.hostile_index ? file(params.hostile_index, checkIfExists: true) : no_file

    def has_illumina = (counts.illumina ?: 0) > 0
    def need_snpeff = ((counts.illumina ?: 0) + (counts.ont ?: 0) + (counts.vcf ?: 0)) > 0

    ch_samples  = channel.fromList(samples).map { s -> [s.meta, s.files] }
    ch_illumina = ch_samples.filter { meta, _f -> meta.platform == 'illumina' }
    ch_ont      = ch_samples.filter { meta, _f -> meta.platform == 'ont' }
    ch_fasta    = ch_samples.filter { meta, _f -> meta.platform == 'fasta' }
    ch_vcf      = ch_samples.filter { meta, _f -> meta.platform == 'vcf' }
    ch_versions = channel.empty()

    PREPARE_REFERENCE(reference, gff, has_illumina, need_snpeff, no_file)
    ch_versions = ch_versions.mix(PREPARE_REFERENCE.out.versions)

    READ_QC(ch_illumina, ch_ont, hostile_index)
    CONSENSUS_ILLUMINA(READ_QC.out.illumina_reads, reference, PREPARE_REFERENCE.out.bowtie2_index)
    CONSENSUS_NANOPORE(READ_QC.out.ont_reads, reference)
    PREPARE_CONSENSUS(ch_fasta)
    VCF_INPUT(ch_vcf, reference, PREPARE_REFERENCE.out.fai)

    ch_versions = ch_versions.mix(
        READ_QC.out.versions,
        CONSENSUS_ILLUMINA.out.versions,
        CONSENSUS_NANOPORE.out.versions,
        PREPARE_CONSENSUS.out.versions,
        VCF_INPUT.out.versions
    )

    ch_raw_vcf = CONSENSUS_ILLUMINA.out.vcf
        .mix(CONSENSUS_NANOPORE.out.vcf, VCF_INPUT.out.vcf)

    if (!asFlag(params.skip_snpeff)) {
        SNPEFF_ANNOTATE(ch_raw_vcf, PREPARE_REFERENCE.out.snpeff_db)
        ch_annotated_vcf = SNPEFF_ANNOTATE.out.vcf
        ch_snpeff_mqc    = SNPEFF_ANNOTATE.out.csv.map { c -> [[:], c] }
        ch_versions      = ch_versions.mix(SNPEFF_ANNOTATE.out.versions)
    } else {
        ch_annotated_vcf = ch_raw_vcf.map { meta, vcf, _tbi, _ref -> [meta, vcf] }
        ch_snpeff_mqc    = channel.empty()
    }

    ch_all_consensus = CONSENSUS_ILLUMINA.out.consensus
        .mix(CONSENSUS_NANOPORE.out.consensus, PREPARE_CONSENSUS.out.consensus)

    ch_all_coverage = CONSENSUS_ILLUMINA.out.coverage
        .mix(CONSENSUS_NANOPORE.out.coverage, PREPARE_CONSENSUS.out.coverage, VCF_INPUT.out.coverage)

    ch_lineage_in = ch_all_coverage
        .map { meta, cov -> [meta.id, meta, cov] }
        .join(ch_all_consensus.map { meta, fasta -> [meta.id, fasta] }, remainder: true)
        .map { _id, meta, cov, fasta -> [meta, fasta ?: no_file, cov] }

    LINEAGE(ch_lineage_in, who_table, pangolin_csv, no_file)
    ch_versions = ch_versions.mix(LINEAGE.out.versions)

    if (!asFlag(params.skip_assembly)) {
        ASSEMBLY(READ_QC.out.illumina_reads, ch_all_consensus, reference, gff)
        ch_versions = ch_versions.mix(ASSEMBLY.out.versions)
    }

    ch_qc = READ_QC.out.qc
        .mix(CONSENSUS_ILLUMINA.out.mqc, CONSENSUS_NANOPORE.out.mqc, ch_snpeff_mqc)
        .flatMap { _meta, qc_files -> [qc_files].flatten() }
    MULTIQC(ch_qc.collect().filter { list -> !list.isEmpty() })
    ch_versions = ch_versions.mix(MULTIQC.out.versions)

    ch_report_in = ch_all_coverage
        .map { meta, cov -> [meta.id, meta, cov] }
        .join(ch_annotated_vcf.map { meta, vcf -> [meta.id, vcf] }, remainder: true)
        .join(LINEAGE.out.lineage.map { meta, lin -> [meta.id, lin] }, failOnMismatch: true, failOnDuplicate: true)
        .map { _id, meta, cov, vcf, lin -> [meta, vcf ?: no_file, lin, cov] }

    SAMPLE_REPORT(ch_report_in)
    ch_versions = ch_versions.mix(SAMPLE_REPORT.out.versions)

    ch_fhir_in = ch_all_coverage
        .map { meta, cov -> [meta.id, meta, cov] }
        .join(ch_all_consensus.map { meta, fasta -> [meta.id, fasta] }, remainder: true)
        .join(ch_annotated_vcf.map { meta, vcf -> [meta.id, vcf] }, remainder: true)
        .join(LINEAGE.out.lineage.map { meta, lin -> [meta.id, lin] }, failOnMismatch: true, failOnDuplicate: true)
        .map { _id, meta, cov, fasta, vcf, lin -> [meta, fasta ?: no_file, vcf ?: no_file, lin, cov] }

    FHIR(ch_fhir_in, gff, no_file)
    ch_versions = ch_versions.mix(FHIR.out.versions)

    def versions_header = ("\"Workflow\":\n    COVtoFHIR: ${workflow.manifest.version}\n" +
                           "    Nextflow: ${nextflow.version}\n" +
                           "    fhir_profile: ${params.fhir_profile}\n" +
                           "    variant_caller: ${params.variant_caller}\n" +
                           "    skip_host_removal: ${asFlag(params.skip_host_removal)}\n" +
                           "    skip_assembly: ${asFlag(params.skip_assembly)}\n" +
                           "    reference: ${reference.name}\n").toString()
    ch_versions
        .unique()
        .collectFile(name: 'versions_collected.yml', sort: true, newLine: true)
        .map { collected -> versions_header + collected.text }
        .collectFile(name: 'software_versions.yml', storeDir: "${params.outdir}/pipeline_info")

    emit:
    consensus = ch_all_consensus
    genomic   = FHIR.out.genomic
    bundles   = FHIR.out.bundles
}
