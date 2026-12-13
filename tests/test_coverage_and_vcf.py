import gzip
import json

import ivar_variants_to_vcf
import summarize_coverage
from covfhir_vcf import format_ghgvs, parse_vcf, write_variants_tsv


def test_format_ghgvs_variants():
    acc = "NC_045512.2"
    assert format_ghgvs(acc, 23403, "A", "G") == "NC_045512.2:g.23403A>G"
    assert format_ghgvs(acc, 21765, "TACATG", "T") == "NC_045512.2:g.21766_21770del"
    assert format_ghgvs(acc, 100, "AC", "A") == "NC_045512.2:g.101del"
    assert format_ghgvs(acc, 28262, "A", "AACA") == "NC_045512.2:g.28262_28263insACA"
    assert format_ghgvs(acc, 28881, "GGG", "AAC") == "NC_045512.2:g.28881_28883delinsAAC"


def test_summarize_coverage_mosdepth_masks_zero_gaps(tmp_path):
    ref = tmp_path / "ref.fasta"
    ref.write_text(">MN908947.3\n" + ("ACGT" * 25) + "\n", encoding="utf-8")

    bed = tmp_path / "sample.per-base.bed.gz"
    with gzip.open(bed, "wt", encoding="utf-8") as handle:
        handle.write("MN908947.3\t0\t50\t20\n")
        handle.write("MN908947.3\t50\t70\t5\n")
        # 70..100 absent -> 0x

    mask = tmp_path / "mask.bed"
    summary = summarize_coverage.summarize_mosdepth("S1", str(bed), str(ref), 10, str(mask))
    assert summary["assessed"] is True
    assert summary["reference_length"] == 100
    assert summary["bases_ge_min_depth"] == 50
    assert summary["breadth_min_depth"] == 0.5
    assert summary["masked_bases"] == 50
    assert summary["mean_depth"] == 11.0
    assert summary["median_depth"] == 12.5 or summary["median_depth"] == 5.0
    assert mask.read_text(encoding="utf-8").strip() == "MN908947.3\t50\t100"


def test_summarize_coverage_fasta_mode(tmp_path):
    fa = tmp_path / "in.fasta"
    fa.write_text(">orig_header\nACGTACGTNN\n", encoding="utf-8")
    out_fa = tmp_path / "out.fasta"
    out_json = tmp_path / "cov.json"
    summarize_coverage.main([
        "--mode", "fasta",
        "--sample_id", "FA1",
        "--input_fasta", str(fa),
        "--output_fasta", str(out_fa),
        "--output_json", str(out_json),
    ])
    data = json.loads(out_json.read_text(encoding="utf-8"))
    assert data["assessed"] is False
    assert data["status"] == "submitted_consensus"
    assert data["sequence_stats"]["completeness"] == 0.8
    assert out_fa.read_text(encoding="utf-8").splitlines()[0] == ">FA1"


def test_ivar_variants_splits_consensus_and_minor_af(tmp_path):
    tsv = tmp_path / "ivar.tsv"
    tsv.write_text(
        "REGION\tPOS\tREF\tALT\tREF_DP\tREF_RV\tREF_QUAL\tALT_DP\tALT_RV\tALT_QUAL\tALT_FREQ\tTOTAL_DP\tPVAL\tPASS\n"
        "MN908947.3\t241\tC\tT\t2\t1\t35\t98\t48\t36\t0.98\t100\t1e-10\tTRUE\n"
        "MN908947.3\t3037\tC\tT\t70\t35\t35\t30\t15\t35\t0.30\t100\t1e-5\tTRUE\n"
        "MN908947.3\t14408\tC\tT\t40\t20\t35\t60\t30\t35\t0.60\t100\t0.2\tFALSE\n",
        encoding="utf-8",
    )
    all_vcf = tmp_path / "all.vcf"
    cons_vcf = tmp_path / "cons.vcf"
    ivar_variants_to_vcf.main([
        "--input", str(tsv),
        "--output", str(all_vcf),
        "--consensus_output", str(cons_vcf),
        "--consensus_min_af", "0.5",
        "--contig", "MN908947.3",
        "--sample", "S1",
    ])
    all_vars = parse_vcf(str(all_vcf))
    cons_vars = parse_vcf(str(cons_vcf))
    assert [v["pos"] for v in all_vars] == [241, 3037, 14408]
    assert [v["pos"] for v in cons_vars] == [241]

    out_tsv = tmp_path / "variants.tsv"
    write_variants_tsv(all_vars, str(out_tsv))
    assert "241\tC\tT\tPASS" in out_tsv.read_text(encoding="utf-8")
