LOINC = "http://loinc.org"
SNOMED = "http://snomed.info/sct"
UCUM = "http://unitsofmeasure.org"
HGVS = "http://varnomen.hgvs.org"
SEQUENCE_ONTOLOGY = "http://www.sequenceontology.org"
NCBI_GENE = "https://www.ncbi.nlm.nih.gov/gene"
NCBI_REFSEQ = "http://www.ncbi.nlm.nih.gov/refseq"

CANONICAL_BASE = "http://terminology.spheres.id"
CS_OBSERVATION_CODE = f"{CANONICAL_BASE}/CodeSystem/covfhir-observation-code"
CS_WHO_VARIANT_CLASS = f"{CANONICAL_BASE}/CodeSystem/who-variant-classification"
CS_PANGO_LINEAGE = f"{CANONICAL_BASE}/CodeSystem/sars-cov-2-pango-lineage"
CS_NEXTSTRAIN_CLADE = f"{CANONICAL_BASE}/CodeSystem/sars-cov-2-nextstrain-clade"
CS_PIPELINE_PROPERTY = f"{CANONICAL_BASE}/CodeSystem/pipeline-property"

NCBI_GENE_IDS = {
    "orf1ab": "43740578",
    "orf1a": "43740578",
    "s": "43740568",
    "orf3a": "43740569",
    "e": "43740570",
    "m": "43740571",
    "orf6": "43740572",
    "orf7a": "43740573",
    "orf7b": "43740574",
    "n": "43740575",
    "orf10": "43740576",
    "orf8": "43740577",
}

GENE_DISPLAY = {
    "orf1ab": "ORF1ab polyprotein",
    "orf1a": "ORF1a polyprotein",
    "s": "Surface glycoprotein (spike)",
    "orf3a": "ORF3a protein",
    "e": "Envelope protein",
    "m": "Membrane glycoprotein",
    "orf6": "ORF6 protein",
    "orf7a": "ORF7a protein",
    "orf7b": "ORF7b protein",
    "orf8": "ORF8 protein",
    "n": "Nucleocapsid phosphoprotein",
    "orf10": "ORF10 protein",
}

SO_TERMS = {
    "missense_variant": "SO:0001583",
    "synonymous_variant": "SO:0001819",
    "stop_gained": "SO:0001587",
    "stop_lost": "SO:0001578",
    "start_lost": "SO:0002012",
    "frameshift_variant": "SO:0001589",
    "inframe_insertion": "SO:0001821",
    "inframe_deletion": "SO:0001822",
    "conservative_inframe_insertion": "SO:0001823",
    "disruptive_inframe_insertion": "SO:0001824",
    "conservative_inframe_deletion": "SO:0001825",
    "disruptive_inframe_deletion": "SO:0001826",
    "initiator_codon_variant": "SO:0001582",
    "stop_retained_variant": "SO:0001567",
    "splice_region_variant": "SO:0001630",
    "splice_site_variant": "SO:0001629",
    "upstream_gene_variant": "SO:0001631",
    "downstream_gene_variant": "SO:0001632",
    "intergenic_variant": "SO:0001628",
    "intergenic_region": "SO:0000605",
    "intron_variant": "SO:0001627",
    "5_prime_utr_variant": "SO:0001623",
    "3_prime_utr_variant": "SO:0001624",
    "protein_altering_variant": "SO:0001818",
    "coding_sequence_variant": "SO:0001580",
    "non_coding_transcript_variant": "SO:0001619",
    "regulatory_region_variant": "SO:0001566",
}

VARIANT_TYPE_SO = {
    "substitution": {"code": "SO:0001583", "display": "missense_variant"},
    "deletion": {"code": "SO:0001822", "display": "inframe_deletion"},
    "insertion": {"code": "SO:0001821", "display": "inframe_insertion"},
}

WHO_CLASS_DISPLAY = {
    "VOC": "Variant of concern",
    "VOI": "Variant of interest",
    "VUM": "Variant under monitoring",
    "previous_VOC": "Previously designated variant of concern (de-escalated)",
    "previous_VOI": "Previously designated variant of interest (de-escalated)",
    "not_designated": "Not a WHO-designated variant",
    "unknown": "Designated variant, tier unknown",
}

IMPACT_DISPLAY = {
    "HIGH": "High functional impact predicted",
    "MODERATE": "Moderate functional impact predicted",
    "LOW": "Low functional impact predicted",
    "MODIFIER": "Non-coding or modifier variant",
}

OBSERVATION_CODE_DISPLAYS = {
    "sarscov2-classification": "SARS-CoV-2 genomic classification",
    "who-variant-classification": "WHO variant classification tier",
    "classification-confidence": "Classification confidence",
    "sequencing-qc": "Sequencing and consensus QC status",
    "viral-consensus-sequence": "Viral consensus genome sequence",
    "sequence-length": "Consensus sequence length",
    "sequence-completeness": "Consensus sequence completeness (non-N bases)",
    "ambiguous-bases": "Ambiguous bases (N content)",
    "gc-content": "GC content",
    "coverage-breadth": "Fraction of reference bases at or above minimum depth",
    "variant-quality": "Variant call quality (QUAL)",
    "lineage-source": "Lineage assignment source tool",
    "nextclade-qc-score": "Nextclade overall QC score",
}
