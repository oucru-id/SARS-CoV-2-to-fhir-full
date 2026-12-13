#!/usr/bin/env python3
"""Parse Nextclade CSV/TSV output, apply completeness/QC gating, map WHO tier, and emit lineage JSON."""

import argparse
import csv
import json
import os
import re
import sys
from datetime import datetime, timezone

from summarize_coverage import read_first_fasta, sequence_stats

AA_SUB_RE = re.compile(r"^([^:]+):([A-Za-z*])(\d+)([A-Za-z*])$")
AA_DEL_RE = re.compile(r"^([^:]+):([A-Za-z*])(\d+)-$")
AA_INS_RE = re.compile(r"^([^:]+):(\d+):([A-Za-z*]+)$")


def load_who_table(path):
    table = {}
    if not path or not os.path.exists(path):
        return table
    with open(path, newline="", encoding="utf-8") as handle:
        rows = (line for line in handle if not line.startswith("#"))
        for row in csv.DictReader(rows):
            label = (row.get("who_label") or "").strip()
            if label:
                table[label.lower()] = {
                    "classification": (row.get("classification") or "").strip(),
                    "status_as_of": (row.get("status_as_of") or "").strip(),
                    "notes": (row.get("notes") or "").strip(),
                }
    return table


def read_dataset_version(dataset_dir):
    if not dataset_dir:
        return "unknown"
    path = os.path.join(dataset_dir, "pathogen.json")
    if not os.path.exists(path):
        return "unknown"
    try:
        with open(path, encoding="utf-8") as handle:
            data = json.load(handle)
        version = data.get("version") or {}
        return version.get("tag") or data.get("tag") or "unknown"
    except (OSError, ValueError):
        return "unknown"


def read_nextclade_row(table_path, sample):
    if not table_path or not os.path.exists(table_path) or os.path.getsize(table_path) == 0:
        return None
    with open(table_path, newline="", encoding="utf-8") as handle:
        first_line = handle.readline()
        handle.seek(0)
        delim = ";" if ";" in first_line and "\t" not in first_line else "\t"
        rows = list(csv.DictReader(handle, delimiter=delim))
    if not rows:
        return None
    for row in rows:
        if (row.get("seqName") or "").strip() == sample:
            return row
    return rows[0]


def read_pangolin_csv(path, sample):
    if not path or not os.path.exists(path):
        return {}
    with open(path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            taxon = (row.get("taxon") or row.get("Sequence name") or "").strip()
            if taxon == sample or not taxon:
                return row
    return {}


def split_list(value):
    if not value:
        return []
    return [item.strip() for item in value.split(",") if item.strip()]


def parse_aa_mutations(row):
    substitutions = []
    for item in split_list(row.get("aaSubstitutions", "")):
        m = AA_SUB_RE.match(item)
        if m:
            substitutions.append({
                "gene": m.group(1),
                "ref_aa": m.group(2),
                "codon": int(m.group(3)),
                "alt_aa": m.group(4),
                "raw": item,
                "hgvs_p": f"p.{m.group(2)}{m.group(3)}{m.group(4)}",
                "type": "substitution",
            })
        elif ":" in item:
            gene, change = item.split(":", 1)
            substitutions.append({
                "gene": gene, "ref_aa": "", "codon": None, "alt_aa": "",
                "raw": item, "hgvs_p": f"p.{change}", "type": "substitution",
            })

    deletions = []
    for item in split_list(row.get("aaDeletions", "")):
        m = AA_DEL_RE.match(item)
        if m:
            deletions.append({
                "gene": m.group(1),
                "ref_aa": m.group(2),
                "codon": int(m.group(3)),
                "alt_aa": "-",
                "raw": item,
                "hgvs_p": f"p.{m.group(2)}{m.group(3)}del",
                "type": "deletion",
            })
        elif ":" in item:
            gene, change = item.split(":", 1)
            deletions.append({
                "gene": gene, "ref_aa": "", "codon": None, "alt_aa": "-",
                "raw": item, "hgvs_p": f"p.{change}", "type": "deletion",
            })

    insertions = []
    for item in split_list(row.get("aaInsertions", "")):
        m = AA_INS_RE.match(item)
        if m:
            insertions.append({
                "gene": m.group(1),
                "codon": int(m.group(2)),
                "inserted_aa": m.group(3),
                "raw": item,
                "hgvs_p": f"p.{m.group(2)}ins{m.group(3)}",
                "type": "insertion",
            })
        elif ":" in item:
            parts = item.split(":")
            insertions.append({
                "gene": parts[0], "codon": None, "inserted_aa": ":".join(parts[1:]),
                "raw": item, "hgvs_p": f"p.{':'.join(parts[1:])}", "type": "insertion",
            })

    return substitutions, deletions, insertions


def _to_float(val, default=None):
    try:
        return float(val) if val not in (None, "") else default
    except ValueError:
        return default


def _to_int(val, default=0):
    try:
        return int(float(val)) if val not in (None, "") else default
    except ValueError:
        return default


def derive_confidence(nc_qc_status, completeness):
    if nc_qc_status == "good" and completeness >= 0.90:
        return "high"
    if nc_qc_status in ("good", "mediocre") and completeness >= 0.80:
        return "medium"
    if completeness > 0:
        return "low"
    return "none"


def build_lineage_record(sample_id, coverage_data, consensus_path=None, nextclade_csv_path=None,
                         dataset_dir=None, who_table_path=None, nextclade_version="unknown",
                         pangolin_csv_path=None, min_completeness=0.80):
    has_consensus = bool(consensus_path and os.path.exists(consensus_path))
    _hdr, seq = read_first_fasta(consensus_path) if has_consensus else ("", "")
    seq_stats = sequence_stats(seq) if has_consensus else (coverage_data.get("sequence_stats") or sequence_stats(""))

    who_table = load_who_table(who_table_path)
    dataset_tag = read_dataset_version(dataset_dir)
    nc_row = read_nextclade_row(nextclade_csv_path, sample_id)

    qc_reasons = []
    if not has_consensus:
        qc_reasons.append(coverage_data.get("status") or "no_consensus")
    elif seq_stats["length"] == 0:
        qc_reasons.append("empty_consensus")
    elif seq_stats["completeness"] < min_completeness:
        qc_reasons.append(
            f"consensus_completeness_{seq_stats['completeness']:.2%}_below_{min_completeness:.0%}"
        )

    raw_clade = "unassigned"
    raw_lineage = "unassigned"
    who_label = None
    nc_qc_status = "not_run"
    nc_qc_score = None
    nc_coverage = None
    aa_subs, aa_dels, aa_ins = [], [], []
    nuc_subs, nuc_dels, nuc_ins, frameshifts = [], [], [], []
    nc_errors, nc_warnings = [], []
    total_missing = seq_stats["n_bases"]
    total_non_acgtn = seq_stats["non_acgtn_bases"]

    lineage_source = "nextclade"
    lineage_tool_version = nextclade_version
    lineage_db_version = dataset_tag

    if nc_row is not None:
        raw_clade = (nc_row.get("clade") or "unassigned").strip() or "unassigned"
        raw_lineage = (nc_row.get("Nextclade_pango") or "unassigned").strip() or "unassigned"
        who_label = (nc_row.get("clade_who") or "").strip() or None
        nc_qc_status = (nc_row.get("qc.overallStatus") or "unknown").strip().lower()
        nc_qc_score = _to_float(nc_row.get("qc.overallScore"))
        nc_coverage = _to_float(nc_row.get("coverage"))
        aa_subs, aa_dels, aa_ins = parse_aa_mutations(nc_row)
        nuc_subs = split_list(nc_row.get("substitutions", ""))
        nuc_dels = split_list(nc_row.get("deletions", ""))
        nuc_ins = split_list(nc_row.get("insertions", ""))
        frameshifts = split_list(nc_row.get("frameShifts", ""))
        nc_errors = split_list(nc_row.get("errors", ""))
        nc_warnings = split_list(nc_row.get("warnings", ""))
        total_missing = _to_int(nc_row.get("totalMissing"), total_missing)
        total_non_acgtn = _to_int(nc_row.get("totalNonACGTNs"), total_non_acgtn)

        if nc_qc_status == "bad":
            qc_reasons.append(f"nextclade_qc_bad (score={nc_qc_score})")
        if nc_errors:
            qc_reasons.append(f"nextclade_errors: {'; '.join(nc_errors)}")
    elif has_consensus:
        qc_reasons.append("nextclade_no_result")

    pangolin_row = read_pangolin_csv(pangolin_csv_path, sample_id)
    if pangolin_row:
        pango_lineage = (pangolin_row.get("lineage") or "").strip()
        if pango_lineage:
            raw_lineage = pango_lineage
            lineage_source = "pangolin"
            lineage_tool_version = (pangolin_row.get("pangolin_version") or "unknown").strip()
            lineage_db_version = (
                pangolin_row.get("version") or pangolin_row.get("pangolin_data_version") or "unknown"
            ).strip()

    qc_status = "PASS" if not qc_reasons else "FAIL"

    if qc_status == "PASS":
        lineage = raw_lineage
        clade = raw_clade
        confidence = derive_confidence(nc_qc_status, seq_stats["completeness"])
    else:
        lineage = "Indeterminate"
        clade = "Indeterminate"
        confidence = "none" if (not has_consensus or seq_stats["length"] == 0) else "low"

    who_info = who_table.get((who_label or "").lower(), {})
    who_classification = (
        who_info.get("classification")
        or ("not_designated" if not who_label else "unknown")
    )
    if qc_status != "PASS":
        who_classification = "not_designated"

    all_aa = aa_subs + aa_dels + aa_ins
    spike_changes = [m["raw"] for m in all_aa if m["gene"].upper() == "S"]

    return {
        "sample_id": sample_id,
        "lineage": lineage,
        "clade": clade,
        "raw_lineage": raw_lineage,
        "raw_clade": raw_clade,
        "who_label": who_label if qc_status == "PASS" else None,
        "who_classification": who_classification,
        "who_status_as_of": who_info.get("status_as_of") or None,
        "who_notes": who_info.get("notes") or None,
        "confidence": confidence,
        "qc_status": qc_status,
        "qc_reasons": qc_reasons,
        "min_completeness_threshold": min_completeness,
        "sequence_stats": seq_stats if has_consensus else None,
        "nextclade": {
            "qc_status": nc_qc_status,
            "qc_score": nc_qc_score,
            "coverage": nc_coverage,
            "total_missing": total_missing,
            "total_non_acgtn": total_non_acgtn,
            "frameshifts": frameshifts,
            "warnings": nc_warnings,
            "errors": nc_errors,
            "total_nuc_substitutions": len(nuc_subs),
            "total_nuc_deletions": len(nuc_dels),
            "total_nuc_insertions": len(nuc_ins),
        },
        "aa_substitutions": aa_subs,
        "aa_deletions": aa_dels,
        "aa_insertions": aa_ins,
        "spike_changes": spike_changes,
        "provenance": {
            "lineage_source": lineage_source,
            "lineage_tool_version": lineage_tool_version,
            "lineage_database_version": lineage_db_version,
            "clade_source": "nextclade",
            "clade_tool_version": nextclade_version,
            "clade_database_version": dataset_tag,
            "generated_at": datetime.now(timezone.utc).isoformat(),
            "note": (
                "Pango lineage assigned by Nextclade tree placement (Nextclade_pango), not by pangolin/UShER."
                if lineage_source == "nextclade"
                else "Pango lineage assigned by pangolin."
            ),
        },
    }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sample_id", required=True)
    parser.add_argument("--coverage_json", required=True)
    parser.add_argument("--consensus", default=None)
    parser.add_argument("--nextclade_csv", default=None)
    parser.add_argument("--dataset", default=None)
    parser.add_argument("--who_table", default=None)
    parser.add_argument("--nextclade_version", default="unknown")
    parser.add_argument("--pangolin_csv", default=None)
    parser.add_argument("--min_completeness", type=float, default=0.80)
    parser.add_argument("--output", required=True)
    args = parser.parse_args(argv)

    with open(args.coverage_json, encoding="utf-8") as handle:
        coverage_data = json.load(handle)

    record = build_lineage_record(
        sample_id=args.sample_id,
        coverage_data=coverage_data,
        consensus_path=args.consensus,
        nextclade_csv_path=args.nextclade_csv,
        dataset_dir=args.dataset,
        who_table_path=args.who_table,
        nextclade_version=args.nextclade_version,
        pangolin_csv_path=args.pangolin_csv,
        min_completeness=args.min_completeness,
    )

    with open(args.output, "w", encoding="utf-8") as out:
        json.dump(record, out, indent=2)

    sys.stderr.write(
        f"[{args.sample_id}] lineage={record['lineage']} clade={record['clade']} "
        f"qc={record['qc_status']} who={record['who_label'] or 'none'} "
        f"confidence={record['confidence']}\n"
    )


if __name__ == "__main__":
    main()
