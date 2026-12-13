import json
from pathlib import Path

import clinical_to_fhir
import covfhir_genomic
import generate_sample_report
import link_fhir_bundle
import summarize_validation

ROOT = Path(__file__).resolve().parent.parent
META_DIR = ROOT / "tests" / "fixtures" / "metadata"


def _sample_lineage(qc="PASS"):
    return {
        "sample_id": "S_01",
        "lineage": "JN.1" if qc == "PASS" else "Indeterminate",
        "clade": "24A" if qc == "PASS" else "Indeterminate",
        "who_label": "Omicron" if qc == "PASS" else None,
        "who_classification": "VOC" if qc == "PASS" else "not_designated",
        "who_status_as_of": "2023-03-16",
        "confidence": "high" if qc == "PASS" else "low",
        "qc_status": qc,
        "qc_reasons": [] if qc == "PASS" else ["consensus_completeness_50.00%_below_80%"],
        "aa_substitutions": [
            {"gene": "S", "ref_aa": "D", "codon": 614, "alt_aa": "G",
             "raw": "S:D614G", "hgvs_p": "p.D614G", "type": "substitution"},
        ],
        "aa_deletions": [],
        "aa_insertions": [],
        "spike_changes": ["S:D614G"],
        "provenance": {
            "lineage_source": "nextclade",
            "lineage_tool_version": "3.29.1",
            "lineage_database_version": "2026-01-01",
            "note": "Pango lineage assigned by Nextclade tree placement.",
        },
    }


def test_genomic_bundle_phi_free_and_valid_components(tmp_path):
    cons = tmp_path / "S_01.consensus.fasta"
    cons.write_text(">S_01\n" + ("ACGT" * 50) + "\n", encoding="utf-8")
    vcf = tmp_path / "S_01.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS_01\n"
        "MN908947.3\t23403\t.\tA\tG\t100\tPASS\tDP=150;AF=0.99;ANN=G|missense_variant|MODERATE|S|GU280_gp02|transcript|GU280_gp02|protein_coding|1/1|c.1841A>G|p.Asp614Gly|1841/3822|1841/3822|614/1273||\tGT:DP:AD\t1:150:1,149\n",
        encoding="utf-8",
    )
    cov_json = tmp_path / "S_01.coverage.json"
    cov_json.write_text(json.dumps({
        "sample_id": "S_01", "assessed": True, "status": "assessed",
        "min_depth_threshold": 10, "mean_depth": 120.5, "median_depth": 115.0,
        "breadth_1x": 0.995, "breadth_min_depth": 0.985, "masked_bases": 150,
    }), encoding="utf-8")
    lin_json = tmp_path / "S_01.lineage.json"
    lin_json.write_text(json.dumps(_sample_lineage()), encoding="utf-8")
    out = tmp_path / "S_01.genomic.fhir.json"

    covfhir_genomic.main([
        "--sample_id", "S_01",
        "--consensus", str(cons),
        "--vcf", str(vcf),
        "--lineage_json", str(lin_json),
        "--coverage_json", str(cov_json),
        "--gff", str(ROOT / "data" / "MN908947.3.gff"),
        "--output", str(out),
        "--fhir_profile", "generic",
        "--include_sequence",
    ])
    bundle = json.loads(out.read_text(encoding="utf-8"))
    assert bundle["type"] == "collection"
    text = out.read_text(encoding="utf-8")
    assert "9900000000" not in text
    assert "Synthetic" not in text

    types = [e["resource"]["resourceType"] for e in bundle["entry"]]
    assert "DiagnosticReport" in types
    assert "Device" in types
    assert "Provenance" in types
    assert types.count("Observation") == 4

    var_obs = [
        e["resource"] for e in bundle["entry"]
        if e["resource"]["resourceType"] == "Observation"
        and e["resource"]["id"].endswith("-var-1")
    ][0]
    codes = {c["code"]["coding"][0]["code"]: c for c in var_obs["component"] if c["code"].get("coding")}
    assert "48013-7" in codes
    assert "valueCodeableConcept" in codes["48013-7"]
    assert codes["82121-5"]["valueQuantity"]["code"] == "1"


def test_clinical_and_link_end_to_end(tmp_path):
    cons = tmp_path / "STUBFA.consensus.fasta"
    cons.write_text(">STUBFA\n" + ("ACGT" * 50) + "\n", encoding="utf-8")
    cov_json = tmp_path / "STUBFA.coverage.json"
    cov_json.write_text(json.dumps({"sample_id": "STUBFA", "assessed": False, "status": "submitted_consensus"}), encoding="utf-8")
    lin_json = tmp_path / "STUBFA.lineage.json"
    lin_json.write_text(json.dumps(_sample_lineage()), encoding="utf-8")
    gen_out = tmp_path / "STUBFA.genomic.fhir.json"

    covfhir_genomic.main([
        "--sample_id", "STUBFA",
        "--consensus", str(cons),
        "--lineage_json", str(lin_json),
        "--coverage_json", str(cov_json),
        "--gff", str(ROOT / "data" / "MN908947.3.gff"),
        "--output", str(gen_out),
        "--fhir_profile", "satusehat",
        "--performer_org_id", "99000001",
    ])

    sids = tmp_path / "sample_ids.txt"
    sids.write_text("STUBFA\n", encoding="utf-8")
    clin_dir = tmp_path / "clinical"
    clinical_to_fhir.main([
        "--patient_metadata", str(META_DIR / "patient_clinical_metadata.csv"),
        "--organization_metadata", str(META_DIR / "organization_metadata.csv"),
        "--practitioner_metadata", str(META_DIR / "practitioner_metadata.csv"),
        "--sample_ids", str(sids),
        "--fhir_profile", "satusehat",
        "--outdir", str(clin_dir),
    ])

    bundle_dir = tmp_path / "bundle"
    link_fhir_bundle.main([
        "--genomic", str(gen_out),
        "--clinical_dir", str(clin_dir),
        "--fhir_profile", "satusehat",
        "--bundle_request_method", "POST",
        "--outdir", str(bundle_dir),
    ])
    linked = json.loads((bundle_dir / "STUBFA.bundle.fhir.json").read_text(encoding="utf-8"))
    assert linked["type"] == "transaction"
    rtypes = {e["resource"]["resourceType"] for e in linked["entry"]}
    assert {"Patient", "Specimen", "Encounter", "ServiceRequest", "DiagnosticReport", "Device", "Provenance"} <= rtypes


def test_sample_report_and_validation_summary(tmp_path):
    cov_json = tmp_path / "cov.json"
    cov_json.write_text(json.dumps({"sample_id": "S1", "assessed": False, "status": "submitted_vcf"}), encoding="utf-8")
    lin_json = tmp_path / "lin.json"
    lin_json.write_text(json.dumps(_sample_lineage("FAIL")), encoding="utf-8")
    generate_sample_report.main([
        "--sample_id", "S1",
        "--coverage_json", str(cov_json),
        "--lineage_json", str(lin_json),
        "--output_dir", str(tmp_path),
    ])
    rep = (tmp_path / "S1.summary_report.txt").read_text(encoding="utf-8")
    assert "SARS-CoV-2 GENOMIC SURVEILLANCE REPORT - S1" in rep
    assert "VERDICT: CAUTION" in rep

    val_json = tmp_path / "validation.json"
    val_json.write_text(json.dumps({
        "resourceType": "Bundle",
        "entry": [{
            "resource": {
                "resourceType": "OperationOutcome",
                "extension": [{"url": "http://hl7.org/fhir/StructureDefinition/operationoutcome-file", "valueString": "a.json"}],
                "issue": [{"severity": "error", "details": {"text": "No server available to check code"}}],
            }
        }],
    }), encoding="utf-8")
    a_json = tmp_path / "a.json"
    a_json.write_text("{}", encoding="utf-8")
    import os
    cwd = os.getcwd()
    try:
        os.chdir(tmp_path)
        summarize_validation.main(["--validation", str(val_json), "--files", str(a_json), "--offline", "--fail_on_error"])
    finally:
        os.chdir(cwd)
    assert (tmp_path / "passed.txt").read_text(encoding="utf-8").strip() == "a.json"
