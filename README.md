# SARS-CoV-2 Genomic Surveillance to FHIR Pipeline (COVtoFHIR)

A Nextflow pipeline (`>= 25.04.0`) for SARS-CoV-2 WGS and amplicon sequencing analysis from Illumina paired-end reads, Oxford Nanopore (ONT) reads, pre-called VCFs, or assembled consensus FASTAs. It performs read QC, optional human host depletion, amplicon primer trimming, depth-masked haploid consensus reconstruction, snpEff variant annotation, Nextclade lineage/clade/WHO-tier classification with QC gating, optional de novo assembly, and exports results as HL7 FHIR R4 Genomics Reporting (`3.0.0`) resources.

## Key features

- **Multi-platform input**: Illumina paired-end reads (`bowtie2` + `ivar trim` + `bcftools` or `ivar`), Oxford Nanopore reads (`minimap2` + `samtools ampliconclip` + `medaka`), pre-called VCFs, and consensus FASTAs via `--input samplesheet.csv` (or legacy `--reads_dir` / `--vcf_dir` / `--fasta_dir`).
- **Haploid consensus with low-depth masking**: Separates variant reporting (`--variant_min_af 0.25`) from haploid consensus calling (`--consensus_min_af 0.50`), and masks positions below `--consensus_min_depth` (default `10`, including 0x gaps) with `N` via `mosdepth`.
- **Nextclade lineage & WHO tier with QC gating**: Downloads `nextstrain/sars-cov-2` once per run (or uses `--nextclade_dir`). Samples below `--min_completeness` (default `0.80`) or with Nextclade QC `bad` are reported as `Indeterminate` with explicit `qc_reasons`. WHO labels (`VOC`, `VOI`, `VUM`, de-escalated) are mapped via `data/who_variant_classification.csv`.
- **Opt-in de novo assembly**: Pass `--skip_assembly false` to run `cutadapt` -> `MEGAHIT` -> `BLAST` -> `ABACAS` -> `QUAST`.
- **Three-layer FHIR R4 output**:
  - `fhir/genomic/<id>.genomic.fhir.json`: PHI-free `collection` Bundle (`DiagnosticReport`, Classification/Lineage Panel, `region-studied`, optional embedded Consensus Sequence, `variant` Observations, `Device`, `Provenance`).
  - `fhir/clinical/` (with `--patient_metadata`): `Patient`, `Specimen`, `Encounter`, `ServiceRequest`, `Organization`, `Practitioner`, `PractitionerRole`.
  - `fhir/bundle/<id>.bundle.fhir.json` (with `--patient_metadata`): self-contained FHIR `transaction` Bundle per sample.
  - Supports `--fhir_profile generic` (default, HL7 Genomics Reporting IG 3.0.0) and `--fhir_profile satusehat` (Indonesian Kemkes extensions/identifiers).
  - Batched HL7 FHIR validation (`--skip_fhir_validation false` default) and gated upload (`--fhir_server_url`) using Nextflow secrets (`COVFHIR_CLIENT_ID`, `COVFHIR_CLIENT_SECRET`, optional `COVFHIR_API_KEY`).

## Quick start

```bash
nextflow run . -profile test_stub -stub-run

nextflow run . -profile test_fasta,docker

nextflow run . -profile test_vcf,docker

nextflow run . -profile docker \
  --input samplesheet.csv \
  --outdir results \
  --skip_host_removal true
```

## Samplesheet format

```csv
sample,platform,protocol,primer_scheme,medaka_model,fastq_1,fastq_2,fasta,vcf,min_len,max_len
S1,illumina,amplicon,artic_v3,,data/NGS/S1_1.fastq.gz,data/NGS/S1_2.fastq.gz,,,,
S2,ont,amplicon,artic_v3,r941_prom_sup_variant_g507,data/NGS/S2.fastq.gz,,,,300,700
S3,fasta,assembled,none,,,,data/fasta/S3.fasta,,,
S4,vcf,vcf,none,,,,,data/VCF/S4.vcf,,
```

## Clinical metadata & secrets

See [docs/clinical_metadata.md](docs/clinical_metadata.md) for clinical metadata CSV/XLSX schemas.

Upload credentials are provided via Nextflow secrets:

```bash
nextflow secrets set COVFHIR_CLIENT_ID     '<client id>'
nextflow secrets set COVFHIR_CLIENT_SECRET '<client secret>'
nextflow run . -profile docker --input samplesheet.csv --patient_metadata site/patients.csv \
  --fhir_profile satusehat \
  --fhir_server_url https://<server>/fhir --fhir_auth_url https://<sso>/realms/<realm>
```

## Output structure

```
results/
├── pipeline_info/          execution report, timeline, trace, DAG, software_versions.yml
├── qc/
│   ├── fastqc/             FastQC reports (Illumina)
│   ├── fastp/              fastp JSON/HTML (Illumina)
│   ├── nanoplot/           NanoStats & NanoPlot HTML (ONT)
│   ├── chopper/            chopper logs (ONT)
│   ├── host_removal/       Hostile logs (when enabled)
│   ├── coverage/           <id>.coverage.json, <id>.mask.bed, mosdepth outputs
│   └── multiqc/            multiqc_report.html
├── alignment/              sorted/trimmed BAMs and samtools stats
├── variants/               <id>.filtered.vcf.gz(.tbi), <id>.annotated.vcf.gz, <id>.snpeff.csv
├── consensus/              <id>.consensus.fasta
├── lineage/                <id>.nextclade.csv, <id>.nextclade.json, <id>.lineage.json
├── assembly/               opt-in cutadapt, megahit, blast, abacas, quast outputs
├── reports/                <id>.summary_report.txt
└── fhir/
    ├── genomic/            <id>.genomic.fhir.json           (PHI-free)
    ├── clinical/           clinical resources, clinical_summary.tsv   (personal data)
    ├── bundle/             <id>.bundle.fhir.json, link_summary.tsv    (personal data)
    ├── validation/         validation_summary.tsv, validation_<n>.json
    └── upload/             <id>.bundle.upload.json
```

## Support

[GitHub Issues](https://github.com/oucru-id/SARS-CoV-2-to-fhir-full/issues)
