# Changelog

## [2.0.0]

- **Modular DSL2 architecture & containers**: Reorganised into `workflows/covfhir.nf`, `subworkflows/local/`, `modules/local/`, `conf/`, and `bin/` with pinned BioContainers and Conda packages (`docker`, `podman`, `singularity`, `apptainer`, `conda`, `mamba`, `slurm` profiles).
- **Schema validation**: Added `nextflow_schema.json` (`nf-schema@2.5.1`) and `assets/schema_input.json`; renamed `--results_dir` to `--outdir`.
- **Dynamic reference preparation**: `PREPARE_REFERENCE` builds `samtools faidx`, `bowtie2` index, and `snpEff` database automatically per run (no manual `prepare_references.sh` setup needed).
- **Variant & consensus improvements**:
  - Illumina variant calling defaults to uncapped haploid `bcftools` (`--variant_caller bcftools|ivar`) and separates minor-allele variant reporting (`--variant_min_af 0.25`) from haploid consensus calling (`--consensus_min_af 0.50`).
  - `mosdepth` + `summarize_coverage.py` computes exact per-base coverage breadth, weighted median depth, and low-depth mask BED (including 0x gaps).
  - ONT QC switched to `NanoPlot` + `chopper` + `minimap2` + `samtools ampliconclip` + `medaka`.
  - Pre-built FASTA inputs use `Nextclade` directly without invoking `medaka`; pre-called VCF inputs emit explicit unassessed coverage metadata.
  - De novo assembly (`cutadapt`, `MEGAHIT`, `BLAST`, `ABACAS`, `QUAST`) retained as opt-in (`--skip_assembly false`).
- **Nextclade QC gating**: Low-completeness (`< --min_completeness`, default `0.80`) or Nextclade `qc.overallStatus == bad` samples are gated to `Indeterminate` with explicit `qc_reasons`, while preserving raw calls and WHO variant tier mapping.
- **Three-layer HL7 FHIR R4 IG 3.0.0 output**:
  - `fhir/genomic/<id>.genomic.fhir.json` (PHI-free `collection` Bundle with `DiagnosticReport`, Classification/Lineage Panel, `region-studied`, optional embedded consensus sequence, `variant` Observations with fixed LOINC `48013-7` RefSeq coding and UCUM `1`, `Device`, and `Provenance`).
  - `fhir/clinical/` and `fhir/bundle/<id>.bundle.fhir.json` (optional linked `transaction` Bundle when `--patient_metadata` is supplied).
  - Supports `--fhir_profile generic` (default) and `--fhir_profile satusehat`, bundled `assets/fhir/CodeSystem-*.json`, batched HL7 validation, and Nextflow secret-based upload (`COVFHIR_CLIENT_ID`, `COVFHIR_CLIENT_SECRET`, `COVFHIR_API_KEY`).
- **Tests & PHI governance**: Added `pytest` unit suite, `test_stub` / `test_fasta` / `test_vcf` profiles, `tools/dev/check_no_phi.py`, `.gitleaks.toml`, and GitHub Actions CI.

## [0.0.1]

Initial SARS-CoV-2 mutation analysis and FHIR reporting pipeline.
