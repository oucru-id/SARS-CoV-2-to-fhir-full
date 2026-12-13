#!/usr/bin/env python3

import csv
import os

from covfhir_common import lookup_sample, sanitize_id

PATIENT_COLUMNS = [
    "sample_id", "family_name", "given_name", "gender", "birth_date", "age", "nik",
    "diagnosis_date", "treatment_history", "contact_number", "address", "city", "state",
    "province_code", "city_code", "district_code", "village_code", "latitude", "longitude",
    "citizenship_status", "specimen_type_code", "specimen_type_display",
    "specimen_collection_method_code", "specimen_collection_method_display",
    "specimen_collection_method_text", "specimen_quantity_value", "specimen_quantity_unit",
    "specimen_collected_date", "specimen_received_date",
]

PATIENT_OPTIONAL_COLUMNS = ["encounter_id", "location_id", "country"]

ORGANIZATION_COLUMNS = [
    "org_id", "name", "alias", "type_code", "type_display", "type_text", "phone", "email",
    "address_line", "city", "state", "country", "province_code", "city_code", "district_code",
    "latitude", "longitude",
]
PRACTITIONER_COLUMNS = [
    "practitioner_id", "nik", "name", "phone", "gender", "birth_date", "str_kki_number",
    "qualification_period_start", "role_id", "role_code", "role_display", "role_text",
]

_SAMPLE_ID_ALIASES = ("sample_id", "sampleid")


class MetadataError(Exception):
    pass


def _normalise_header(name):
    return str(name or "").strip().lower().replace(" ", "_")


def _clean(value):
    if value is None:
        return None
    text = str(value).strip()
    return text or None


def _read_csv(path):
    with open(path, newline="", encoding="utf-8-sig") as handle:
        lines = list(handle)
    while lines and (lines[0].lstrip().startswith("#") or not lines[0].strip()):
        lines.pop(0)
    if not lines:
        return [], []
    reader = csv.DictReader(lines)
    header = [_normalise_header(h) for h in (reader.fieldnames or [])]
    rows = []
    for raw in reader:
        row = {_normalise_header(k): _clean(v) for k, v in raw.items() if k is not None}
        if any(v for v in row.values()):
            rows.append(row)
    return header, rows


def _read_xlsx(path):
    try:
        import openpyxl
    except ImportError as exc:
        raise MetadataError(
            f"{path}: reading .xlsx needs openpyxl, which the container image does not "
            f"include; save the table as CSV, or run with -profile conda"
        ) from exc
    workbook = openpyxl.load_workbook(path, read_only=True, data_only=True)
    sheet = workbook.worksheets[0]
    header = None
    rows = []
    for values in sheet.iter_rows(values_only=True):
        if header is None:
            first = values[0] if values else None
            if first is None or str(first).lstrip().startswith("#"):
                continue
            header = [_normalise_header(v) for v in values]
            continue
        row = {h: _clean(v) for h, v in zip(header, values) if h}
        if any(v for v in row.values()):
            rows.append(row)
    workbook.close()
    return header or [], rows


def _read_table(path):
    if not os.path.exists(path):
        raise MetadataError(f"Metadata file not found: {path}")
    ext = os.path.splitext(path)[1].lower()
    if ext in (".xlsx", ".xls"):
        return _read_xlsx(path)
    return _read_csv(path)


def _check_columns(path, header, expected):
    missing = [c for c in expected if c not in header]
    if missing:
        raise MetadataError(f"{path}: missing required column(s): {', '.join(missing)}")


def load_clinical_metadata(path):
    header, rows = _read_table(path)
    if not header:
        raise MetadataError(f"{path}: empty metadata table")
    sample_col = next((a for a in _SAMPLE_ID_ALIASES if a in header), None)
    if sample_col is None:
        raise MetadataError(f"{path}: missing 'sample_id' column")
    required = [c for c in PATIENT_COLUMNS if c != "sample_id"]
    missing = [c for c in required if c not in header]
    if missing:
        raise MetadataError(f"{path}: missing required column(s): {', '.join(missing)}")

    records = {}
    for idx, row in enumerate(rows, 2):
        sid = row.get(sample_col)
        if not sid:
            raise MetadataError(f"{path} row {idx}: empty {sample_col}")
        row["sample_id"] = sid
        if sid in records:
            raise MetadataError(f"{path} row {idx}: duplicate sample_id {sid!r}")
        records[sid] = row
    return records


def load_organization_metadata(path):
    header, rows = _read_table(path)
    if not rows:
        raise MetadataError(f"{path}: organization metadata table has no data rows")
    _check_columns(path, header, ORGANIZATION_COLUMNS)
    row = rows[0]
    if not row.get("org_id"):
        raise MetadataError(f"{path}: 'org_id' is required")
    row["org_id"] = sanitize_id(row["org_id"])
    return row


def load_practitioner_metadata(path):
    header, rows = _read_table(path)
    if not rows:
        raise MetadataError(f"{path}: practitioner metadata table has no data rows")
    _check_columns(path, header, PRACTITIONER_COLUMNS)
    row = rows[0]
    if not row.get("practitioner_id"):
        raise MetadataError(f"{path}: 'practitioner_id' is required")
    row["practitioner_id"] = sanitize_id(row["practitioner_id"])
    if row.get("role_id"):
        row["role_id"] = sanitize_id(row["role_id"])
    return row


def get_clinical_value(row, field, default=None):
    val = row.get(field)
    return val if val not in (None, "") else default


def lookup_patient(records, sample_id):
    return lookup_sample(records, sample_id)
