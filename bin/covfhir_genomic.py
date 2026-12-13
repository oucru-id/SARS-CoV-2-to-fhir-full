#!/usr/bin/env python3
"""Build a PHI-free HL7 FHIR R4 genomic collection Bundle for a SARS-CoV-2 sample."""

import argparse
import base64
import json
import os
import sys

from covfhir_common import (SOURCE_REPOSITORY, bundle_id, fhir_id, full_url, now_iso,
                             point_references_at_entries, today_compact, xhtml_text)
from covfhir_profiles import get_profile
from covfhir_terminology import (CS_PIPELINE_PROPERTY, HGVS, IMPACT_DISPLAY, LOINC, NCBI_REFSEQ,
                                   SEQUENCE_ONTOLOGY, SNOMED, SO_TERMS, UCUM, VARIANT_TYPE_SO)
from covfhir_vcf import format_ghgvs, load_protein_accessions, parse_vcf
from summarize_coverage import read_first_fasta, sequence_stats

LAB_CATEGORY = [{
    "coding": [{
        "system": "http://terminology.hl7.org/CodeSystem/observation-category",
        "code": "laboratory",
        "display": "Laboratory",
    }]
}]

GE_CATEGORY = [{
    "coding": [{
        "system": "http://terminology.hl7.org/CodeSystem/v2-0074",
        "code": "GE",
        "display": "Genetics",
    }]
}]


class Context:
    def __init__(self, sample_id, fid, profile, timestamp, performer_org_id=None, performer_org_name=None):
        self.sample_id = sample_id
        self.fid = fid
        self.profile = profile
        self.timestamp = timestamp
        self.performer_org_id = performer_org_id
        self.performer_org_name = performer_org_name

    @property
    def performer(self):
        if not self.performer_org_id:
            return None
        ref = {"reference": f"Organization/{self.performer_org_id}"}
        if self.performer_org_name:
            ref["display"] = self.performer_org_name
        return [ref]


def _attach_common_obs(obs, ctx, kind):
    meta = ctx.profile.meta(kind)
    if meta:
        obs["meta"] = meta
    obs["status"] = "final"
    obs["category"] = LAB_CATEGORY + GE_CATEGORY
    obs["subject"] = {"reference": f"Patient/{ctx.fid}-patient"}
    obs["specimen"] = {"reference": f"Specimen/{ctx.fid}-specimen"}
    obs["effectiveDateTime"] = ctx.timestamp
    if ctx.performer:
        obs["performer"] = ctx.performer
    return obs


def _refseq_component(accession):
    return {
        "code": {"coding": [{"system": LOINC, "code": "48013-7",
                             "display": "Genomic reference sequence [ID]"}]},
        "valueCodeableConcept": {
            "coding": [{"system": NCBI_REFSEQ, "code": accession, "display": accession}],
            "text": accession,
        },
    }


def build_classification_observation(ctx, lineage_info, spike_changes):
    lineage = lineage_info.get("lineage") or "Indeterminate"
    clade = lineage_info.get("clade") or "Indeterminate"
    who_label = lineage_info.get("who_label")
    who_class = lineage_info.get("who_classification") or "not_designated"
    confidence = lineage_info.get("confidence") or "none"
    qc_status = lineage_info.get("qc_status") or "FAIL"
    provenance = lineage_info.get("provenance") or {}
    source = provenance.get("lineage_source", "nextclade")
    tool_ver = provenance.get("lineage_tool_version", "unknown")
    db_ver = provenance.get("lineage_database_version", "unknown")
    method_text = f"{source} {tool_ver} (database {db_ver})"

    if qc_status == "PASS":
        summary_text = f"SARS-CoV-2 lineage {lineage} (clade {clade})"
        if who_label:
            summary_text += f", WHO {who_label}"
    else:
        summary_text = "SARS-CoV-2 lineage Indeterminate"

    components = [
        {
            "code": {"coding": [{"system": LOINC, "code": "96741-4",
                                 "display": "SARS-CoV-2 (COVID-19) variant [Type] in Specimen by Sequencing"}]},
            "valueCodeableConcept": {
                "coding": [{"system": SNOMED, "code": "840533007",
                            "display": "Severe acute respiratory syndrome coronavirus 2"}],
                "text": who_label or "No WHO-designated variant",
            },
        },
        {
            "code": {"coding": [{"system": LOINC, "code": "96895-8",
                                 "display": "SARS-CoV-2 (COVID-19) lineage [Identifier] in Specimen by Molecular genetics method"}]},
            "valueCodeableConcept": ctx.profile.lineage_concept(lineage),
        },
        {
            "code": {"coding": [{"system": LOINC, "code": "96896-6",
                                 "display": "SARS-CoV-2 (COVID-19) clade [Type] in Specimen by Molecular genetics method"}]},
            "valueCodeableConcept": ctx.profile.clade_concept(clade),
        },
        {
            "code": ctx.profile.component_code("who-variant-classification"),
            "valueCodeableConcept": ctx.profile.who_class_concept(who_class),
        },
        {
            "code": ctx.profile.component_code("classification-confidence"),
            "valueCodeableConcept": {"text": confidence},
        },
        {
            "code": ctx.profile.component_code("sequencing-qc"),
            "valueCodeableConcept": {"text": qc_status},
        },
    ]

    if spike_changes:
        components.append({
            "code": {"coding": [{"system": LOINC, "code": "96751-3",
                                 "display": "SARS-CoV-2 (COVID-19) S gene mutation detected [Identifier] in Specimen by Molecular genetics method"}]},
            "valueCodeableConcept": {"text": ", ".join(spike_changes)},
        })

    notes = []
    if provenance.get("note"):
        notes.append({"text": provenance["note"]})
    if lineage_info.get("who_status_as_of"):
        notes.append({"text": f"WHO variant classification current as of {lineage_info['who_status_as_of']}."})
    if lineage_info.get("qc_reasons"):
        notes.append({"text": "QC flags: " + "; ".join(lineage_info["qc_reasons"])})

    obs = {
        "resourceType": "Observation",
        "id": fhir_id(ctx.fid, "classification"),
        "code": ctx.profile.observation_code(
            "sarscov2-classification",
            extra_codings=[{
                "system": LOINC,
                "code": "96894-1",
                "display": "SARS-CoV-2 (COVID-19) sequencing and identification panel - Specimen by Molecular genetics method",
            }],
            text="SARS-CoV-2 Genomic Classification",
        ),
        "valueCodeableConcept": ctx.profile.lineage_concept(lineage) if qc_status == "PASS" else {"text": summary_text},
        "method": {"text": method_text},
        "component": components,
    }
    if notes:
        obs["note"] = notes
    return _attach_common_obs(obs, ctx, "classification")


def build_region_studied_observation(ctx, seq_stats, coverage_data, lineage_info, ref_acc):
    components = [_refseq_component(ref_acc)]
    if seq_stats and seq_stats.get("length", 0) > 0:
        components.extend([
            {
                "code": ctx.profile.component_code("sequence-length"),
                "valueQuantity": {
                    "value": seq_stats["length"],
                    "unit": "bp",
                    "system": UCUM,
                    "code": "{bp}",
                },
            },
            {
                "code": ctx.profile.component_code("sequence-completeness"),
                "valueQuantity": {
                    "value": round(seq_stats["completeness"] * 100.0, 2),
                    "unit": "%",
                    "system": UCUM,
                    "code": "%",
                },
            },
            {
                "code": ctx.profile.component_code("ambiguous-bases"),
                "valueQuantity": {
                    "value": round(seq_stats["n_percentage"], 2),
                    "unit": "%",
                    "system": UCUM,
                    "code": "%",
                },
            },
            {
                "code": ctx.profile.component_code("gc-content"),
                "valueQuantity": {
                    "value": round(seq_stats["gc_percentage"], 2),
                    "unit": "%",
                    "system": UCUM,
                    "code": "%",
                },
            },
        ])

    components.append({
        "code": ctx.profile.component_code("sequencing-qc"),
        "valueCodeableConcept": {"text": lineage_info.get("qc_status", "FAIL")},
    })

    if coverage_data.get("assessed"):
        min_dp = coverage_data.get("min_depth_threshold", 10)
        components.extend([
            {
                "code": ctx.profile.component_code("coverage-breadth"),
                "valueQuantity": {
                    "value": round((coverage_data.get("breadth_min_depth") or 0.0) * 100.0, 2),
                    "unit": "%",
                    "system": UCUM,
                    "code": "%",
                },
            },
            {
                "code": {"coding": [{"system": LOINC, "code": "82121-5", "display": "Allelic read depth"}],
                         "text": "Mean sequencing depth"},
                "valueQuantity": {
                    "value": round(float(coverage_data.get("mean_depth") or 0.0), 2),
                    "unit": "x",
                    "system": UCUM,
                    "code": "{fold}",
                },
            },
        ])
        note_text = (
            f"Reference {ref_acc}: breadth >=1x {(coverage_data.get('breadth_1x') or 0)*100:.2f}%, "
            f"breadth >={min_dp}x {(coverage_data.get('breadth_min_depth') or 0)*100:.2f}%, "
            f"mean depth {coverage_data.get('mean_depth', 0):.1f}x, "
            f"median depth {coverage_data.get('median_depth', 0):.1f}x, "
            f"masked bases {coverage_data.get('masked_bases', 0)}."
        )
    else:
        note_text = f"Read coverage status: {coverage_data.get('status', 'not_assessed')}."

    if lineage_info.get("qc_reasons"):
        note_text += " QC flags: " + "; ".join(lineage_info["qc_reasons"])

    obs = {
        "resourceType": "Observation",
        "id": fhir_id(ctx.fid, "region-studied"),
        "code": {
            "coding": [{"system": LOINC, "code": "53041-0",
                        "display": "DNA region of interest panel"}],
            "text": "SARS-CoV-2 Genome Coverage and Consensus QC",
        },
        "component": components,
        "note": [{"text": note_text}],
    }
    return _attach_common_obs(obs, ctx, "region_studied")


def build_consensus_observation(ctx, seq, seq_stats):
    if not seq:
        return None
    obs = {
        "resourceType": "Observation",
        "id": fhir_id(ctx.fid, "consensus-sequence"),
        "code": ctx.profile.observation_code(
            "viral-consensus-sequence",
            extra_codings=[{
                "system": LOINC,
                "code": "86206-0",
                "display": "Whole genome sequence analysis in Blood or Tissue by Molecular genetics method",
            }],
            text="Viral Consensus Genome Sequence",
        ),
        "valueString": seq,
        "component": [
            {
                "code": ctx.profile.component_code("sequence-length"),
                "valueQuantity": {"value": seq_stats["length"], "unit": "bp", "system": UCUM, "code": "{bp}"},
            },
            {
                "code": ctx.profile.component_code("sequence-completeness"),
                "valueQuantity": {"value": round(seq_stats["completeness"] * 100.0, 2), "unit": "%",
                                  "system": UCUM, "code": "%"},
            },
            {
                "code": ctx.profile.component_code("ambiguous-bases"),
                "valueQuantity": {"value": round(seq_stats["n_percentage"], 2), "unit": "%",
                                  "system": UCUM, "code": "%"},
            },
            {
                "code": ctx.profile.component_code("gc-content"),
                "valueQuantity": {"value": round(seq_stats["gc_percentage"], 2), "unit": "%",
                                  "system": UCUM, "code": "%"},
            },
        ],
    }
    return _attach_common_obs(obs, ctx, "consensus")


def build_vcf_variant_observations(ctx, variants, accession, protein_accessions):
    observations = []
    for idx, record in enumerate(variants, start=1):
        pos = record["pos"]
        ref = record["ref"]
        alt = record["alt"]
        ann = record["ann"]
        gene = ann.get("gene")
        gene_key = gene.lower() if gene else None
        effect = ann.get("effect")
        hgvs_p = ann.get("hgvs_p")
        impact = ann.get("impact")

        g_hgvs = format_ghgvs(accession, pos, ref, alt)
        components = [
            {
                "code": {"coding": [{"system": LOINC, "code": "81290-9",
                                     "display": "Genomic DNA change (gHGVS)"}]},
                "valueCodeableConcept": {
                    "coding": [{"system": HGVS, "code": g_hgvs, "display": g_hgvs}],
                    "text": g_hgvs,
                },
            },
            _refseq_component(accession),
        ]

        if record.get("dp") is not None:
            components.append({
                "code": {"coding": [{"system": LOINC, "code": "82121-5", "display": "Allelic read depth"}]},
                "valueQuantity": {"value": int(record["dp"]), "unit": "reads per base pair",
                                  "system": UCUM, "code": "1"},
            })

        if record.get("af") is not None:
            components.append({
                "code": {"coding": [{"system": LOINC, "code": "81258-6",
                                     "display": "Sample variant allelic frequency"}]},
                "valueQuantity": {"value": round(float(record["af"]), 4),
                                  "system": UCUM, "code": "1"},
            })

        if record.get("qual") is not None:
            components.append({
                "code": ctx.profile.component_code("variant-quality"),
                "valueQuantity": {"value": round(float(record["qual"]), 2),
                                  "system": UCUM, "code": "1"},
            })

        if gene:
            components.append({
                "code": {"coding": [{"system": LOINC, "code": "48018-6", "display": "Gene studied [ID]"}]},
                "valueCodeableConcept": ctx.profile.gene_concept(gene),
            })

        if effect:
            so_code = SO_TERMS.get(effect.lower())
            val = {"text": effect}
            if so_code:
                val["coding"] = [{"system": SEQUENCE_ONTOLOGY, "code": so_code, "display": effect}]
            components.append({
                "code": {"coding": [{"system": LOINC, "code": "48019-4", "display": "DNA change type"}]},
                "valueCodeableConcept": val,
            })

        if hgvs_p:
            protein_acc = protein_accessions.get(gene_key) if gene_key else None
            if protein_acc:
                qualified_p = f"{protein_acc}:{hgvs_p}"
                val = {"coding": [{"system": HGVS, "code": qualified_p, "display": qualified_p}],
                       "text": qualified_p}
            else:
                val = {"text": hgvs_p}
            components.append({
                "code": {"coding": [{"system": LOINC, "code": "48005-3",
                                     "display": "Amino acid change (pHGVS)"}]},
                "valueCodeableConcept": val,
            })

        if impact and impact.upper() in IMPACT_DISPLAY:
            components.append({
                "code": {"coding": [{"system": LOINC, "code": "53037-8",
                                     "display": "Genetic variation clinical significance [Imp]"}]},
                "valueCodeableConcept": {"text": IMPACT_DISPLAY[impact.upper()]},
            })

        components.append({
            "code": {"coding": [{"system": LOINC, "code": "81254-5", "display": "Variant exact start-end"}]},
            "valueRange": {"low": {"value": pos}, "high": {"value": pos + max(len(ref), 1) - 1}},
        })

        obs = {
            "resourceType": "Observation",
            "id": fhir_id(ctx.fid, "var", str(idx)),
            "code": {"coding": [{"system": LOINC, "code": "69548-6",
                                 "display": "Genetic variant assessment"}]},
            "valueCodeableConcept": {"coding": [{"system": LOINC, "code": "LA9633-4", "display": "Present"}]},
            "component": components,
        }
        observations.append(_attach_common_obs(obs, ctx, "variant"))
    return observations


def build_nextclade_variant_observations(ctx, lineage_info, accession, protein_accessions):
    all_mutations = (
        list(lineage_info.get("aa_substitutions", []))
        + list(lineage_info.get("aa_deletions", []))
        + list(lineage_info.get("aa_insertions", []))
    )
    observations = []
    for idx, mut in enumerate(all_mutations, 1):
        gene = mut.get("gene", "Unknown")
        gene_key = gene.lower()
        hgvs_p = mut.get("hgvs_p") or f"p.{mut.get('raw', '')}"
        mtype = mut.get("type", "substitution")
        so = VARIANT_TYPE_SO.get(mtype)
        protein_acc = protein_accessions.get(gene_key)
        p_code = f"{protein_acc}:{hgvs_p}" if protein_acc else hgvs_p

        components = [
            {
                "code": {"coding": [{"system": LOINC, "code": "48018-6", "display": "Gene studied [ID]"}]},
                "valueCodeableConcept": ctx.profile.gene_concept(gene),
            },
            {
                "code": {"coding": [{"system": LOINC, "code": "48005-3",
                                     "display": "Amino acid change (pHGVS)"}]},
                "valueCodeableConcept": {
                    "coding": [{"system": HGVS, "code": p_code, "display": p_code}],
                    "text": f"{accession}:{gene}:{hgvs_p}",
                },
            },
            _refseq_component(accession),
        ]
        if so:
            components.append({
                "code": {"coding": [{"system": LOINC, "code": "48019-4", "display": "DNA change type"}]},
                "valueCodeableConcept": {
                    "coding": [{"system": SEQUENCE_ONTOLOGY, "code": so["code"], "display": so["display"]}],
                    "text": mtype,
                },
            })

        obs = {
            "resourceType": "Observation",
            "id": fhir_id(ctx.fid, "var", str(idx)),
            "code": {"coding": [{"system": LOINC, "code": "69548-6",
                                 "display": "Genetic variant assessment"}]},
            "valueCodeableConcept": {"coding": [{"system": LOINC, "code": "LA9633-4", "display": "Present"}]},
            "component": components,
        }
        observations.append(_attach_common_obs(obs, ctx, "variant"))
    return observations


def build_diagnostic_report(ctx, observations, lineage_info, seq_stats, ref_acc):
    lineage = lineage_info.get("lineage") or "Indeterminate"
    clade = lineage_info.get("clade") or "Indeterminate"
    who_label = lineage_info.get("who_label")
    who_class = lineage_info.get("who_classification") or "not_designated"
    qc_status = lineage_info.get("qc_status") or "FAIL"
    confidence = lineage_info.get("confidence") or "none"

    if qc_status == "PASS":
        conclusion = (
            f"SARS-CoV-2 detected. Pango lineage: {lineage}. "
            f"Nextstrain clade: {clade}. "
            f"WHO classification: {who_label or 'not designated'} ({who_class}). "
            f"Confidence: {confidence.upper()}. Reference: {ref_acc}."
        )
    else:
        reasons = "; ".join(lineage_info.get("qc_reasons", []))
        conclusion = (
            f"SARS-CoV-2 lineage is Indeterminate (QC FAIL: {reasons}). Reference: {ref_acc}."
        )

    comp_pct = f"{seq_stats['completeness'] * 100:.2f}%" if seq_stats and seq_stats.get("length", 0) > 0 else "N/A"
    html = (
        '<div xmlns="http://www.w3.org/1999/xhtml">'
        "<h1>SARS-CoV-2 Genomic Surveillance Report</h1>"
        f"<p><strong>Sample ID:</strong> {xhtml_text(ctx.sample_id)}</p>"
        f"<p><strong>Report Date:</strong> {xhtml_text(ctx.timestamp)}</p>"
        f"<p><strong>Pango Lineage:</strong> {xhtml_text(lineage)}</p>"
        f"<p><strong>Nextstrain Clade:</strong> {xhtml_text(clade)}</p>"
        f"<p><strong>WHO Label:</strong> {xhtml_text(who_label or 'none')} ({xhtml_text(who_class)})</p>"
        f"<p><strong>QC Status:</strong> {xhtml_text(qc_status)}</p>"
        f"<p><strong>Completeness:</strong> {xhtml_text(comp_pct)}</p>"
        f"<p><strong>Conclusion:</strong> {xhtml_text(conclusion)}</p>"
        "</div>"
    )

    conclusion_codes = [{
        "coding": [{"system": SNOMED, "code": "840533007",
                    "display": "Severe acute respiratory syndrome coronavirus 2"}],
        "text": "Severe acute respiratory syndrome coronavirus 2",
    }]
    if qc_status == "PASS" and lineage not in ("unknown", "unassigned", "Indeterminate"):
        conclusion_codes.append(ctx.profile.lineage_concept(lineage))

    report = {
        "resourceType": "DiagnosticReport",
        "id": fhir_id(ctx.fid, "genomic-report"),
        "status": "final",
        "category": GE_CATEGORY,
        "code": ctx.profile.report_code(),
        "subject": {"reference": f"Patient/{ctx.fid}-patient"},
        "effectiveDateTime": ctx.timestamp,
        "issued": ctx.timestamp,
        "specimen": [{"reference": f"Specimen/{ctx.fid}-specimen"}],
        "result": [{"reference": f"Observation/{obs['id']}"} for obs in observations],
        "conclusion": conclusion,
        "conclusionCode": conclusion_codes,
        "presentedForm": [{
            "contentType": "text/html",
            "language": "en-US",
            "title": "SARS-CoV-2 Genomic Surveillance Report",
            "data": base64.b64encode(html.encode("utf-8")).decode("ascii"),
        }],
    }
    meta = ctx.profile.meta("report")
    if meta:
        report["meta"] = meta
    if ctx.performer:
        report["performer"] = ctx.performer
    identifier = ctx.profile.identifier(
        "diagnostic-report", f"COV-GEN-{ctx.fid}-{today_compact()}", ctx.performer_org_id
    )
    if identifier:
        report["identifier"] = [identifier]
    return report


def build_device(profile, config):
    def prop(code, display, value):
        return {
            "type": {"coding": [{"system": CS_PIPELINE_PROPERTY, "code": code, "display": display}]},
            "valueCode": [{"text": str(value)}],
        }

    device = {
        "resourceType": "Device",
        "id": "covfhir-pipeline",
        "status": "active",
        "deviceName": [{"name": "COVtoFHIR", "type": "user-friendly-name"}],
        "version": [{"value": str(config["pipeline_version"])}],
        "property": [
            prop("source-repository", "Source repository", config["source_repository"]),
            prop("variant-caller", "Illumina variant caller", config["variant_caller"]),
            prop("consensus-min-depth", "Minimum depth for consensus masking", config["consensus_min_depth"]),
            prop("consensus-min-af", "Minimum allele fraction for haploid consensus calling", config["consensus_min_af"]),
            prop("variant-min-af", "Minimum allele fraction for variant reporting", config["variant_min_af"]),
            prop("variant-min-quality", "Minimum variant quality (QUAL)", config["variant_min_quality"]),
            prop("min-completeness", "Minimum consensus completeness for lineage reporting", config["min_completeness"]),
            prop("host-removal", "Human host read removal applied", config["host_removal"]),
        ],
    }
    meta = profile.meta("device")
    if meta:
        device["meta"] = meta
    return device


def build_provenance(ctx, targets, device_id, description):
    agents = [{
        "type": {"coding": [{
            "system": "http://terminology.hl7.org/CodeSystem/provenance-participant-type",
            "code": "assembler",
            "display": "Assembler",
        }]},
        "who": {"reference": f"Device/{device_id}", "display": "COVtoFHIR"},
    }]
    if ctx.performer:
        agents.append({
            "type": {"coding": [{
                "system": "http://terminology.hl7.org/CodeSystem/provenance-participant-type",
                "code": "performer",
                "display": "Performer",
            }]},
            "who": dict(ctx.performer[0]),
        })
    prov = {
        "resourceType": "Provenance",
        "id": fhir_id(ctx.fid, "provenance"),
        "target": targets,
        "recorded": ctx.timestamp,
        "activity": {
            "coding": [{"system": "http://terminology.hl7.org/CodeSystem/v3-DataOperation",
                        "code": "CREATE", "display": "create"}],
            "text": description,
        },
        "agent": agents,
    }
    meta = ctx.profile.meta("provenance")
    if meta:
        prov["meta"] = meta
    return prov


def build_genomic_bundle(sample_id, consensus_path, vcf_path, lineage_info, coverage_data,
                         profile, config, ref_acc="NC_045512.2", gff_path=None,
                         include_sequence=True, performer_org_id=None, performer_org_name=None):
    fid = fhir_id(sample_id)
    timestamp = now_iso()
    ctx = Context(sample_id, fid, profile, timestamp, performer_org_id, performer_org_name)

    has_cons = bool(consensus_path and os.path.exists(consensus_path) and os.path.getsize(consensus_path) > 0)
    _hdr, seq = read_first_fasta(consensus_path) if has_cons else ("", "")
    seq_stats = lineage_info.get("sequence_stats") or (sequence_stats(seq) if seq else None)

    protein_accessions = load_protein_accessions(gff_path)
    variants = parse_vcf(vcf_path) if vcf_path and os.path.exists(vcf_path) else []

    observed_spike = []
    for rec in variants:
        ann = rec.get("ann") or {}
        if (ann.get("gene") or "").lower() == "s" and ann.get("hgvs_p"):
            observed_spike.append(f"S:{ann['hgvs_p'].replace('p.', '')}")
    spike_changes = lineage_info.get("spike_changes") or observed_spike

    classification_obs = build_classification_observation(ctx, lineage_info, spike_changes)
    region_obs = build_region_studied_observation(ctx, seq_stats, coverage_data, lineage_info, ref_acc)
    observations = [classification_obs, region_obs]

    if include_sequence and seq:
        cons_obs = build_consensus_observation(ctx, seq, seq_stats)
        if cons_obs:
            observations.append(cons_obs)

    if variants:
        observations.extend(build_vcf_variant_observations(ctx, variants, ref_acc, protein_accessions))
    elif lineage_info:
        observations.extend(build_nextclade_variant_observations(ctx, lineage_info, ref_acc, protein_accessions))

    report = build_diagnostic_report(ctx, observations, lineage_info, seq_stats, ref_acc)
    device = build_device(profile, config)
    targets = [{"reference": f"DiagnosticReport/{report['id']}"}] + [
        {"reference": f"Observation/{obs['id']}"} for obs in observations
    ]
    provenance = build_provenance(
        ctx, targets, device["id"],
        f"SARS-CoV-2 genomic analysis for {fid}"
    )

    resources = point_references_at_entries([report] + observations + [device, provenance])
    return {
        "resourceType": "Bundle",
        "id": bundle_id("genomic", fid),
        "type": "collection",
        "timestamp": timestamp,
        "entry": [{"fullUrl": full_url(r["resourceType"], r["id"]), "resource": r} for r in resources],
    }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sample_id", required=True)
    parser.add_argument("--coverage_json", required=True)
    parser.add_argument("--consensus", default=None)
    parser.add_argument("--vcf", default=None)
    parser.add_argument("--lineage_json", default=None)
    parser.add_argument("--gff", default=None)
    parser.add_argument("--reference_accession", default="NC_045512.2")
    parser.add_argument("--output", required=True)
    parser.add_argument("--fhir_profile", default="generic", choices=["generic", "satusehat"])
    parser.add_argument("--include_sequence", action="store_true")
    parser.add_argument("--performer_org_id", default=None)
    parser.add_argument("--performer_org_name", default=None)
    parser.add_argument("--identifier_system_base", default=None)
    parser.add_argument("--pipeline_version", default="2.0.0")
    parser.add_argument("--source_repository", default=SOURCE_REPOSITORY)
    parser.add_argument("--variant_caller", default="bcftools")
    parser.add_argument("--consensus_min_depth", type=int, default=10)
    parser.add_argument("--consensus_min_af", type=float, default=0.5)
    parser.add_argument("--variant_min_af", type=float, default=0.25)
    parser.add_argument("--variant_min_quality", type=float, default=20.0)
    parser.add_argument("--min_completeness", type=float, default=0.80)
    parser.add_argument("--host_removal", default="human-t2t-hla")
    args = parser.parse_args(argv)

    with open(args.coverage_json, encoding="utf-8") as handle:
        coverage_data = json.load(handle)
    lineage_info = {}
    if args.lineage_json and os.path.exists(args.lineage_json):
        with open(args.lineage_json, encoding="utf-8") as handle:
            raw_lin = json.load(handle)
        if args.sample_id in raw_lin and isinstance(raw_lin[args.sample_id], dict):
            lineage_info = raw_lin[args.sample_id]
        else:
            lineage_info = raw_lin

    profile = get_profile(args.fhir_profile, args.identifier_system_base)
    config = {
        "pipeline_version": args.pipeline_version,
        "source_repository": args.source_repository,
        "variant_caller": args.variant_caller,
        "consensus_min_depth": args.consensus_min_depth,
        "consensus_min_af": args.consensus_min_af,
        "variant_min_af": args.variant_min_af,
        "variant_min_quality": args.variant_min_quality,
        "min_completeness": args.min_completeness,
        "host_removal": args.host_removal,
    }

    bundle = build_genomic_bundle(
        sample_id=args.sample_id,
        consensus_path=args.consensus,
        vcf_path=args.vcf,
        lineage_info=lineage_info,
        coverage_data=coverage_data,
        profile=profile,
        config=config,
        ref_acc=args.reference_accession,
        gff_path=args.gff,
        include_sequence=args.include_sequence,
        performer_org_id=args.performer_org_id,
        performer_org_name=args.performer_org_name,
    )

    with open(args.output, "w", encoding="utf-8") as out:
        json.dump(bundle, out, indent=2, ensure_ascii=False)

    sys.stderr.write(
        f"[{args.sample_id}] genomic FHIR bundle written ({len(bundle['entry'])} entries, "
        f"profile={profile.name}, sequence_embedded={args.include_sequence})\n"
    )


if __name__ == "__main__":
    main()
