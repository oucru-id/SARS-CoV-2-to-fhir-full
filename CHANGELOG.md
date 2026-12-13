# Changelog

## [2.0.0]

- **Dynamic reference preparation**: `PREPARE_REFERENCE` builds `samtools faidx`, `bowtie2` index, and `snpEff` database automatically per run.
- **Variant & consensus improvements**:
  - Illumina variant calling defaults to uncapped haploid `bcftools` (`--variant_caller bcftools|ivar`) and separates minor-allele variant reporting (`--variant_min_af 0.25`) from haploid consensus calling (`--consensus_min_af 0.50`).
  - `mosdepth` + `summarize_coverage.py` computes exact per-base coverage breadth, weighted median depth, and low-depth mask BED (including 0x gaps).
  - ONT QC switched to `NanoPlot` + `chopper` + `minimap2` + `samtools ampliconclip` + `medaka`.
  - Pre-built FASTA inputs use `Nextclade` directly without invoking `medaka`; pre-called VCF inputs emit explicit unassessed coverage metadata.
  - De novo assembly retained as opt-in (`--skip_assembly false`).
- **Nextclade QC gating**: Low-completeness (`< --min_completeness`, default `0.80`) or Nextclade `qc.overallStatus == bad` samples are gated to `Indeterminate` with explicit `qc_reasons`, while preserving raw calls and WHO variant tier mapping.
  - `fhir/clinical/` and `fhir/bundle/<id>.bundle.fhir.json` (optional linked `transaction` Bundle when `--patient_metadata` is supplied).

## [0.0.1]

Initial SARS-CoV-2 mutation analysis and FHIR reporting pipeline.
