import json
from pathlib import Path

import parse_nextclade

ROOT = Path(__file__).resolve().parent.parent
WHO_TABLE = ROOT / "data" / "who_variant_classification.csv"


def _write_consensus(tmp_path, n_fraction=0.0):
    total = 1000
    n_count = int(total * n_fraction)
    seq = ("A" * (total - n_count)) + ("N" * n_count)
    fa = tmp_path / "cons.fasta"
    fa.write_text(f">S1\n{seq}\n", encoding="utf-8")
    return fa


def _write_nextclade_csv(tmp_path, clade="24A", pango="JN.1", who="Omicron", qc="good", score="5.0"):
    csv_path = tmp_path / "nc.csv"
    csv_path.write_text(
        "index;seqName;clade;Nextclade_pango;clade_who;qc.overallScore;qc.overallStatus;"
        "coverage;aaSubstitutions;aaDeletions;aaInsertions;substitutions;deletions;insertions;"
        "frameShifts;totalMissing;totalNonACGTNs;errors;warnings\n"
        f"0;S1;{clade};{pango};{who};{score};{qc};0.98;S:D614G,S:N501Y,N:R203K;S:H69-;;A23403G;;;;10;0;;\n",
        encoding="utf-8",
    )
    return csv_path


def test_parse_nextclade_pass(tmp_path):
    fa = _write_consensus(tmp_path, 0.02)
    nc = _write_nextclade_csv(tmp_path)
    ds = tmp_path / "dataset"
    ds.mkdir()
    (ds / "pathogen.json").write_text(json.dumps({"version": {"tag": "2026-01-01"}}), encoding="utf-8")

    rec = parse_nextclade.build_lineage_record(
        sample_id="S1",
        coverage_data={"assessed": True, "status": "assessed"},
        consensus_path=str(fa),
        nextclade_csv_path=str(nc),
        dataset_dir=str(ds),
        who_table_path=str(WHO_TABLE),
        nextclade_version="3.29.1",
        min_completeness=0.80,
    )
    assert rec["qc_status"] == "PASS"
    assert rec["lineage"] == "JN.1"
    assert rec["clade"] == "24A"
    assert rec["who_label"] == "Omicron"
    assert rec["who_classification"] == "VOC"
    assert rec["confidence"] == "high"
    assert "S:D614G" in rec["spike_changes"]
    assert "S:H69-" in rec["spike_changes"]
    assert rec["provenance"]["lineage_database_version"] == "2026-01-01"


def test_parse_nextclade_gates_low_completeness(tmp_path):
    fa = _write_consensus(tmp_path, 0.40)
    nc = _write_nextclade_csv(tmp_path)
    rec = parse_nextclade.build_lineage_record(
        sample_id="S1",
        coverage_data={"assessed": True, "status": "assessed"},
        consensus_path=str(fa),
        nextclade_csv_path=str(nc),
        who_table_path=str(WHO_TABLE),
        min_completeness=0.80,
    )
    assert rec["qc_status"] == "FAIL"
    assert rec["lineage"] == "Indeterminate"
    assert rec["clade"] == "Indeterminate"
    assert rec["raw_lineage"] == "JN.1"
    assert rec["who_classification"] == "not_designated"


def test_parse_nextclade_gates_qc_bad(tmp_path):
    fa = _write_consensus(tmp_path, 0.01)
    nc = _write_nextclade_csv(tmp_path, qc="bad", score="150.0")
    rec = parse_nextclade.build_lineage_record(
        sample_id="S1",
        coverage_data={"assessed": True, "status": "assessed"},
        consensus_path=str(fa),
        nextclade_csv_path=str(nc),
        who_table_path=str(WHO_TABLE),
        min_completeness=0.80,
    )
    assert rec["qc_status"] == "FAIL"
    assert any("nextclade_qc_bad" in r for r in rec["qc_reasons"])


def test_parse_nextclade_pangolin_override(tmp_path):
    fa = _write_consensus(tmp_path, 0.01)
    nc = _write_nextclade_csv(tmp_path)
    pang = tmp_path / "pangolin.csv"
    pang.write_text("taxon,lineage,pangolin_version,pangolin_data_version\nS1,JN.1.4,4.3,v1.30\n", encoding="utf-8")
    rec = parse_nextclade.build_lineage_record(
        sample_id="S1",
        coverage_data={"assessed": True, "status": "assessed"},
        consensus_path=str(fa),
        nextclade_csv_path=str(nc),
        who_table_path=str(WHO_TABLE),
        pangolin_csv_path=str(pang),
    )
    assert rec["lineage"] == "JN.1.4"
    assert rec["provenance"]["lineage_source"] == "pangolin"
    assert rec["provenance"]["lineage_tool_version"] == "4.3"
