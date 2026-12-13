#!/usr/bin/env python3
"""Generate a per-sample plain-text SARS-CoV-2 genomic surveillance report."""

import argparse
import json
import os
import sys
from collections import OrderedDict

from covfhir_vcf import parse_vcf

WIDTH = 78
GENE_ORDER = ["S", "ORF1ab", "orf1ab", "N", "M", "E", "ORF3a", "ORF6",
              "ORF7a", "ORF7b", "ORF8", "ORF10"]

NOTABLE_EFFECTS = {
    "missense_variant", "stop_gained", "stop_lost", "start_lost",
    "frameshift_variant", "disruptive_inframe_deletion",
    "conservative_inframe_deletion", "disruptive_inframe_insertion",
    "conservative_inframe_insertion",
}


def rule(char="="):
    return char * WIDTH


def _wrap(text, width):
    words = text.split()
    lines, current = [], ""
    for word in words:
        if len(current) + len(word) + 1 > width:
            lines.append(current)
            current = word
        else:
            current = f"{current} {word}".strip()
    if current:
        lines.append(current)
    return lines


def load_json(path):
    if not path or not os.path.exists(path):
        return {}
    try:
        with open(path, encoding="utf-8") as handle:
            return json.load(handle)
    except (OSError, ValueError):
        return {}


def quality_verdict(lineage, coverage):
    qc = (lineage.get("qc_status") or "").upper()
    reasons = lineage.get("qc_reasons") or []
    if qc == "FAIL":
        return ("CAUTION", f"QC status FAIL ({'; '.join(reasons) or 'unspecified'}).")
    seq_stats = lineage.get("sequence_stats") or {}
    n_pct = seq_stats.get("n_percentage")
    if n_pct is not None and n_pct > 10:
        return ("CAUTION", f"Substantial genome loss ({n_pct:.1f}% N).")
    if not coverage.get("assessed"):
        return ("ACCEPTABLE", f"Coverage not assessed ({coverage.get('status', 'submitted')}); sequence QC passed.")
    return ("ACCEPTABLE", "Genome recovery is sufficient to support the lineage assignment.")


def write_report(out, sample_id, args, variants, lineage, coverage):
    out.write(rule() + "\n")
    out.write(f"SARS-CoV-2 GENOMIC SURVEILLANCE REPORT - {sample_id}\n")
    out.write(rule() + "\n\n")

    out.write(f"Platform      : {args.platform}\n")
    out.write(f"Protocol      : {args.protocol}\n")
    out.write(f"Primer scheme : {args.primer_scheme if args.primer_scheme != 'none' else 'none (primer clipping not applied)'}\n")
    out.write(f"Reference     : {args.reference}\n\n")

    out.write(rule("-") + "\n")
    out.write("1. CONSENSUS GENOME & COVERAGE QUALITY\n")
    out.write(rule("-") + "\n\n")

    seq_stats = lineage.get("sequence_stats") or coverage.get("sequence_stats") or {}
    if seq_stats:
        out.write(f"  Consensus length        : {seq_stats.get('length', 'n/a')} bp\n")
        out.write(f"  Completeness (non-N)    : {seq_stats.get('completeness', 0) * 100:.2f}%\n")
        out.write(f"  Masked (N) bases        : {seq_stats.get('n_bases', 'n/a')} ({seq_stats.get('n_percentage', 'n/a')}%)\n")
        out.write(f"  GC content              : {seq_stats.get('gc_percentage', 'n/a')}%\n")

    if coverage.get("assessed"):
        min_dp = coverage.get("min_depth_threshold", 10)
        out.write(f"  Mean depth              : {coverage.get('mean_depth', 'n/a')}x\n")
        out.write(f"  Median depth            : {coverage.get('median_depth', 'n/a')}x\n")
        out.write(f"  Genome covered >= {min_dp}x   : {(coverage.get('breadth_min_depth') or 0) * 100:.2f}%\n")
    else:
        out.write(f"  Read coverage           : not assessed ({coverage.get('status', 'n/a')})\n")

    nc_qc = (lineage.get("nextclade") or {}).get("qc_status")
    if nc_qc:
        out.write(f"  Nextclade QC            : {nc_qc}\n")

    verdict, explanation = quality_verdict(lineage, coverage)
    out.write(f"\n  VERDICT: {verdict}\n")
    for line in _wrap(explanation, WIDTH - 4):
        out.write(f"  {line}\n")
    out.write("\n")

    out.write(rule("-") + "\n")
    out.write("2. LINEAGE AND CLADE\n")
    out.write(rule("-") + "\n\n")

    if lineage:
        out.write(f"  Pango lineage     : {lineage.get('lineage', 'Indeterminate')}\n")
        out.write(f"  Nextstrain clade  : {lineage.get('clade', 'Indeterminate')}\n")
        out.write(f"  WHO label         : {lineage.get('who_label') or 'none'}\n")
        out.write(f"  WHO classification: {lineage.get('who_classification') or 'not_designated'}\n")
        if lineage.get("who_status_as_of"):
            out.write(f"  WHO status as of  : {lineage['who_status_as_of']}\n")
        out.write(f"  Call confidence   : {lineage.get('confidence', 'none')}\n")

        prov = lineage.get("provenance") or {}
        out.write(f"\n  Assigned by       : {prov.get('lineage_source', 'unknown')} "
                  f"{prov.get('lineage_tool_version', '?')} (database {prov.get('lineage_database_version', '?')})\n")
        if prov.get("note"):
            for line in _wrap(prov["note"], WIDTH - 4):
                out.write(f"  {line}\n")
    else:
        out.write("  No lineage assignment available.\n")
    out.write("\n")

    out.write(rule("-") + "\n")
    out.write("3. SPIKE (S) PROTEIN CHANGES\n")
    out.write(rule("-") + "\n\n")

    spike = lineage.get("spike_changes") or []
    if spike:
        out.write(f"  {len(spike)} amino-acid change(s) in spike:\n\n")
        for i in range(0, len(spike), 4):
            out.write("    " + "  ".join(spike[i:i + 4]) + "\n")
    else:
        spike_vars = [v for v in variants if (v.get("ann") or {}).get("gene", "").lower() == "s" and (v.get("ann") or {}).get("hgvs_p")]
        if spike_vars:
            out.write(f"  {len(spike_vars)} spike change(s) from the annotated VCF:\n\n")
            for v in spike_vars:
                ann = v["ann"]
                out.write(f"    {v['pos']:<8} {ann['hgvs_p']:<24} {ann.get('effect') or ''}\n")
        else:
            out.write("  No spike protein changes detected.\n")
    out.write("\n")

    out.write(rule("-") + "\n")
    out.write("4. VARIANTS BY GENE\n")
    out.write(rule("-") + "\n\n")

    if not variants:
        out.write("  No VCF variants provided (or none called).\n\n")
    else:
        by_gene = OrderedDict()
        for v in variants:
            gene = (v.get("ann") or {}).get("gene") or "intergenic"
            by_gene.setdefault(gene, []).append(v)

        def gene_sort_key(name):
            try:
                return (0, GENE_ORDER.index(name))
            except ValueError:
                return (1, name)

        for gene in sorted(by_gene, key=gene_sort_key):
            gene_vars = by_gene[gene]
            notable = sum(1 for v in gene_vars if (v.get("ann") or {}).get("effect") in NOTABLE_EFFECTS)
            suffix = "" if len(gene_vars) == 1 else "s"
            out.write(f"  {gene} ({len(gene_vars)} variant{suffix}, {notable} protein-altering)\n")
            out.write("  " + "-" * (WIDTH - 4) + "\n")
            out.write(f"  {'POS':<8} {'CHANGE':<12} {'PROTEIN':<22} {'EFFECT':<26} {'DEPTH':>6}\n")
            for v in sorted(gene_vars, key=lambda x: x["pos"]):
                ann = v.get("ann") or {}
                change = f"{v['ref']}>{v['alt']}"
                if len(change) > 11:
                    change = change[:8] + "..."
                depth = str(v["dp"]) if v.get("dp") is not None else "-"
                out.write(f"  {v['pos']:<8} {change:<12} {(ann.get('hgvs_p') or '-'):<22} "
                          f"{(ann.get('effect') or 'unknown')[:26]:<26} {depth:>6}\n")
            out.write("\n")

    out.write(rule("-") + "\n")
    out.write("5. SUMMARY\n")
    out.write(rule("-") + "\n\n")

    protein_altering = sum(1 for v in variants if (v.get("ann") or {}).get("effect") in NOTABLE_EFFECTS)
    out.write(f"  Total VCF variants      : {len(variants)}\n")
    out.write(f"  Protein-altering        : {protein_altering}\n")
    out.write(f"  Spike changes           : {len(spike)}\n")
    out.write(f"  Lineage                 : {lineage.get('lineage', 'Indeterminate')}\n")
    out.write(f"  Genome quality          : {verdict}\n")
    out.write("\n" + rule() + "\n")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sample_id", required=True)
    parser.add_argument("--coverage_json", required=True)
    parser.add_argument("--annotated_vcf", default=None)
    parser.add_argument("--lineage_json", default=None)
    parser.add_argument("--platform", default="unknown")
    parser.add_argument("--protocol", default="unknown")
    parser.add_argument("--primer_scheme", default="none")
    parser.add_argument("--reference", default="MN908947.3 (NC_045512.2)")
    parser.add_argument("--output_dir", default=".")
    args = parser.parse_args(argv)

    variants = parse_vcf(args.annotated_vcf) if args.annotated_vcf else []
    lineage = load_json(args.lineage_json)
    coverage = load_json(args.coverage_json)

    os.makedirs(args.output_dir, exist_ok=True)
    out_path = os.path.join(args.output_dir, f"{args.sample_id}.summary_report.txt")
    with open(out_path, "w", encoding="utf-8") as out:
        write_report(out, args.sample_id, args, variants, lineage, coverage)

    sys.stderr.write(f"Wrote {out_path} ({len(variants)} variants)\n")


if __name__ == "__main__":
    main()
