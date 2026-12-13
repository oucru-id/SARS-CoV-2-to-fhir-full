import gzip
import os
import sys


def open_vcf(path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8")
    return open(path, "r", encoding="utf-8")


def parse_info(info_str):
    info = {}
    if not info_str or info_str == ".":
        return info
    for item in info_str.split(";"):
        if "=" in item:
            key, value = item.split("=", 1)
            info[key] = value
        else:
            info[item] = True
    return info


def parse_ann(info):
    raw = info.get("ANN")
    if not raw or raw is True:
        return {}
    first = raw.split(",")[0]
    fields = first.split("|")

    def at(idx):
        return fields[idx].strip() if len(fields) > idx and fields[idx].strip() else None

    return {
        "effect": at(1),
        "impact": at(2),
        "gene": at(3),
        "gene_id": at(4),
        "hgvs_c": at(9),
        "hgvs_p": at(10),
    }


def _extract_format_dp_af(fields, info):
    dp = None
    af = None
    if "DP" in info and info["DP"] is not True:
        try:
            dp = int(float(info["DP"]))
        except ValueError:
            dp = None
    if "AF" in info and info["AF"] is not True:
        try:
            af = float(str(info["AF"]).split(",")[0])
        except ValueError:
            af = None

    if len(fields) >= 10:
        fmt_keys = fields[8].split(":")
        sample_vals = fields[9].split(":")
        fmt_map = dict(zip(fmt_keys, sample_vals))
        if dp is None and fmt_map.get("DP") not in (None, ".", ""):
            try:
                dp = int(float(fmt_map["DP"]))
            except ValueError:
                pass
        if af is None and fmt_map.get("AF") not in (None, ".", ""):
            try:
                af = float(fmt_map["AF"].split(",")[0])
            except ValueError:
                pass
        if af is None and fmt_map.get("AD") not in (None, ".", ""):
            try:
                ad_parts = [int(x) for x in fmt_map["AD"].split(",") if x not in (".", "")]
                total = sum(ad_parts)
                if len(ad_parts) >= 2 and total > 0:
                    af = ad_parts[1] / float(total)
            except ValueError:
                pass
    return dp, af


def parse_vcf(path):
    if not path or not os.path.exists(path):
        return []
    variants = []
    with open_vcf(path) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 8:
                continue
            info = parse_info(fields[7])
            dp, af = _extract_format_dp_af(fields, info)
            qual = None
            if fields[5] not in (".", ""):
                try:
                    qual = float(fields[5])
                except ValueError:
                    qual = None
            variants.append({
                "chrom": fields[0],
                "pos": int(fields[1]),
                "ref": fields[3],
                "alt": fields[4].split(",")[0],
                "qual": qual,
                "filter": fields[6],
                "dp": dp,
                "af": af,
                "info": info,
                "ann": parse_ann(info),
            })
    return variants


def load_protein_accessions(gff_path):
    accessions = {}
    if not gff_path or not os.path.exists(gff_path):
        return accessions
    try:
        with open(gff_path, encoding="utf-8") as handle:
            for line in handle:
                if line.startswith("#"):
                    continue
                fields = line.rstrip("\n").split("\t")
                if len(fields) < 9 or fields[2] != "CDS":
                    continue
                gene = protein = None
                for attr in fields[8].split(";"):
                    if attr.startswith("gene="):
                        gene = attr[5:]
                    elif attr.startswith("protein_id="):
                        protein = attr[11:]
                if gene and protein:
                    accessions.setdefault(gene.lower(), protein)
    except OSError as exc:
        sys.stderr.write(f"warning: could not read GFF {gff_path}: {exc}\n")
    return accessions


def format_ghgvs(accession, pos, ref, alt):
    if len(ref) == 1 and len(alt) == 1:
        return f"{accession}:g.{pos}{ref}>{alt}"
    if len(ref) > len(alt) and ref.startswith(alt):
        start = pos + len(alt)
        end = pos + len(ref) - 1
        if start == end:
            return f"{accession}:g.{start}del"
        return f"{accession}:g.{start}_{end}del"
    if len(alt) > len(ref) and alt.startswith(ref):
        inserted = alt[len(ref):]
        return f"{accession}:g.{pos}_{pos + 1}ins{inserted}"
    end = pos + len(ref) - 1
    if pos == end:
        return f"{accession}:g.{pos}delins{alt}"
    return f"{accession}:g.{pos}_{end}delins{alt}"


def write_variants_tsv(variants, out_path):
    cols = ["CHROM", "POS", "REF", "ALT", "FILTER", "QUAL", "DP", "AF", "GENE", "EFFECT", "IMPACT", "HGVS_C", "HGVS_P"]
    with open(out_path, "w", encoding="utf-8") as out:
        out.write("\t".join(cols) + "\n")
        for v in variants:
            ann = v.get("ann") or {}
            out.write("\t".join([
                str(v.get("chrom", ".")),
                str(v.get("pos", ".")),
                str(v.get("ref", ".")),
                str(v.get("alt", ".")),
                str(v.get("filter", ".")),
                f"{v['qual']:.1f}" if v.get("qual") is not None else ".",
                str(v["dp"]) if v.get("dp") is not None else ".",
                f"{v['af']:.4f}" if v.get("af") is not None else ".",
                ann.get("gene") or ".",
                ann.get("effect") or ".",
                ann.get("impact") or ".",
                ann.get("hgvs_c") or ".",
                ann.get("hgvs_p") or ".",
            ]) + "\n")
