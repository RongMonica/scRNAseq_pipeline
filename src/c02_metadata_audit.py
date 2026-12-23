#!/usr/bin/env python3
"""Audit published GSE235063 cell metadata and report patient coverage and annotations.

Run from the project root, or pass --data-dir and --out explicitly.
"""

import argparse
import re
from functools import partial
from pathlib import Path

import pandas as pd


GEO_ACCESSION = "GSE235063"
EXPECTED_SAMPLES = 75
EXPECTED_PATIENTS = 28
STAGES = ["DX", "REM", "REL"]
STAGE_MAP = {
    "dx": "DX", "diagnosis": "DX",
    "rem": "REM", "remission": "REM",
    "rel": "REL", "relapse": "REL",
}
ANNOTATIONS = ["Classified_Celltype", "Malignant"]
REQUIRED = [
    "Cell_Barcode", "Library_ID", "Patient_ID", "Patient_Sample", *ANNOTATIONS, "Biopsy_Origin",
]
CLINICAL_FIELDS = ["Expected_Driving_Aberration", "Subgroup", "Treatment_Outcome"]
OPTIONAL = ["GEO_ID", "Lambo_et_al_ID", "Clinical_Blast_Percent", *CLINICAL_FIELDS]
MISSING = {"", "na", "n/a", "nan", "none", "null"}


def stage_tokens(value):
    """Return the stage if complete tokens identify exactly one stage."""
    tokens = re.split(r"[^a-z0-9]+", value.casefold())
    stages = {STAGE_MAP[token] for token in tokens if token in STAGE_MAP}
    return next(iter(stages)) if len(stages) == 1 else ""


def resolve_stage(evidence, issue):
    stages = set(evidence.values()) - {""}
    if len(stages) > 1:
        issue("ERROR", "stage_conflict", str(evidence))
        return ""
    if not stages:
        issue("ERROR", "unresolved_stage", str(evidence))
        return ""
    if not evidence["stage_metadata"] or not evidence["stage_library"]:
        issue("WARNING", "incomplete_stage_evidence", str(evidence))
    return next(iter(stages))


def read_metadata(path, source, schemas, issue):
    try:
        cells = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
        cells.columns = cells.columns.str.strip()
    except Exception as error:
        issue("ERROR", "read_failure", str(error))
        return None

    schemas.append({"file": source, "columns": ";".join(cells.columns)})
    missing = sorted(set(REQUIRED) - set(cells.columns))
    if missing or cells.empty:
        issue("ERROR", "invalid_table", f"missing={missing}; rows={len(cells)}")
        return None
    for column in cells.columns.intersection(REQUIRED + OPTIONAL):
        cells[column] = cells[column].str.strip()
    return cells


def sample_value(cells, column, issue):
    """Read a sample-level field shared by all cells in one file."""
    if column not in cells:
        return ""
    values = sorted(set(cells[column]) - {""})
    if len(values) > 1:
        severity = "ERROR" if column in REQUIRED else "WARNING"
        issue(severity, "nonconstant_field", f"{column}: {values[:12]}")
        return ""
    if column in REQUIRED and cells[column].eq("").any():
        issue("ERROR", "missing_identifier", column)
        return ""
    return values[0] if values else ""


def check_duplicate(identifier, seen, code, source, issue):
    if identifier in seen:
        issue("ERROR", code, seen[identifier])
    elif identifier:
        seen[identifier] = source


def blast_percent(raw, issue):
    """Keep the reported units when converting a value to a number."""
    if raw.casefold() in MISSING:
        return None
    try:
        value = float(raw.rstrip("%").strip())
    except ValueError:
        value = None
    if value is not None and 0 <= value <= 100:
        return value
    issue("WARNING", "non_numeric_or_invalid_blast", raw)
    return None


def summarize_sample(cells, source, seen_accessions, seen_libraries, issue):
    filename = Path(source).name
    match = re.search(r"\bGSM\d+|(?<=_)GSM\d+", filename)
    accession = match.group() if match else ""
    if not accession:
        issue("WARNING", "missing_gsm_filename")
    check_duplicate(accession, seen_accessions, "duplicate_gsm", source, issue)

    field = partial(sample_value, cells, issue=issue)
    library = field("Library_ID")
    patient = field("Patient_ID")
    origin = field("Biopsy_Origin")
    sample = field("Patient_Sample")
    geo_id = field("GEO_ID")
    lambo_id = field("Lambo_et_al_ID")
    check_duplicate(library, seen_libraries, "duplicate_library", source, issue)

    barcodes = cells["Cell_Barcode"]
    empty = barcodes.eq("").sum()
    duplicated = barcodes.duplicated().sum()
    if empty or duplicated:
        issue("ERROR", "invalid_cell_barcodes", f"empty={empty}, duplicated={duplicated}")

    evidence = {
        "stage_metadata": stage_tokens(sample),
        "stage_library": stage_tokens(library),
        "stage_filename": stage_tokens(filename),
        "stage_geo_id": stage_tokens(geo_id),
    }
    stage = resolve_stage(evidence, issue)
    for column in ANNOTATIONS:
        missing = cells[column].str.casefold().isin(MISSING).sum()
        if missing:
            issue("WARNING", "missing_cell_annotation", f"{column}: {missing} cells")

    blast_raw = field("Clinical_Blast_Percent")
    return {
        "file": source,
        "gsm": accession,
        "library_id": library,
        "patient_id": patient,
        "lambo_id": lambo_id,
        "geo_id": geo_id,
        "patient_sample_raw": sample,
        "biopsy_origin": origin,
        **evidence,
        "stage": stage,
        "n_cells": len(cells),
        "clinical_blast_raw": blast_raw,
        "clinical_blast_reported_numeric": blast_percent(blast_raw, issue),
        **{column: field(column) for column in CLINICAL_FIELDS},
    }


def audit_files(files, data_dir, issue):
    samples, annotation_counts, schemas = [], [], []
    seen_accessions, seen_libraries = {}, {}
    for number, path in enumerate(files, 1):
        source = str(path.relative_to(data_dir))
        print(f"[{number}/{len(files)}] {source}")
        file_issue = partial(issue, file=source)
        cells = read_metadata(path, source, schemas, file_issue)
        if cells is None:
            continue
        sample = summarize_sample(cells, source, seen_accessions, seen_libraries, file_issue)
        samples.append(sample)

        counts = cells.groupby(ANNOTATIONS, dropna=False).size().reset_index(name="n_cells")
        for column in ["file", "gsm", "library_id", "patient_id", "biopsy_origin", "stage"]:
            counts[column] = sample[column]
        annotation_counts.append(counts)

    counts = (
        pd.concat(annotation_counts, ignore_index=True) if annotation_counts else pd.DataFrame()
    )
    return pd.DataFrame(samples), counts, pd.DataFrame(schemas)


def report_coverage(samples, out, issue):
    valid = samples.loc[
        samples.stage.isin(STAGES) & samples.patient_id.ne("") & samples.biopsy_origin.ne("")
    ]
    coverage = (
        valid.groupby(["patient_id", "biopsy_origin", "stage"]).size()
        .unstack(fill_value=0)
        .reindex(columns=STAGES, fill_value=0)
        .reset_index()
    )
    present = coverage[STAGES].gt(0)
    coverage["all_three"] = present.all(axis=1)
    pair_columns = ["all_three"]
    for first, second in [("DX", "REM"), ("REM", "REL"), ("DX", "REL")]:
        column = f"paired_{first}_{second}"
        coverage[column] = present[first] & present[second]
        pair_columns.append(column)
    coverage.to_csv(out / "patient_stage_coverage.csv", index=False)
    pair_summary = coverage.groupby("biopsy_origin")[pair_columns].sum().reset_index()
    pair_summary.to_csv(out / "paired_coverage_summary.csv", index=False)

    repeated = coverage.loc[coverage[STAGES].gt(1).any(axis=1)]
    for _, row in repeated.iterrows():
        issue("WARNING", "repeated_patient_stage_origin", str(row.to_dict()))

    id_pairs = samples.loc[
        samples.patient_id.ne("") & samples.lambo_id.ne(""), ["patient_id", "lambo_id"]
    ].drop_duplicates()
    for key, other in [("patient_id", "lambo_id"), ("lambo_id", "patient_id")]:
        for identifier, group in id_pairs.groupby(key):
            if len(group) > 1:
                detail = f"{key}={identifier}: {group[other].tolist()}"
                issue("ERROR", "patient_id_mapping_conflict", detail)

    print("\nPatient pairing by biopsy origin (unresolved stages excluded):")
    print(pair_summary.to_string(index=False))
    print("\nSample counts by origin and stage:")
    stages = samples.stage.replace("", "UNRESOLVED")
    print(samples.groupby(["biopsy_origin", stages]).size().to_string())


def report_annotations(counts, total_cells, out, issue):
    inventory = counts.groupby(ANNOTATIONS, as_index=False, dropna=False).agg(
        n_cells=("n_cells", "sum"),
        n_files=("file", "nunique"),
    )
    inventory.to_csv(out / "annotation_inventory.csv", index=False)
    print("\nPublished annotation inventory (raw labels):")
    print(inventory.to_string(index=False))
    print("\nMalignancy label totals:")
    print(counts.groupby("Malignant").n_cells.sum().to_string())
    if counts.n_cells.sum() != total_cells:
        issue("ERROR", "count_reconciliation_failure")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=Path("data/metadata") / GEO_ACCESSION)
    parser.add_argument("--out", type=Path, default=Path("results/dc_full_cohort/tables"))
    args = parser.parse_args()
    suffixes = ("processed_metadata.tsv", "processed_metadata.tsv.gz")
    files = sorted(
        path for path in args.data_dir.rglob("*processed_metadata.tsv*")
        if path.is_file() and path.name.endswith(suffixes)
    )
    if not files:
        parser.error(f"No metadata files under {args.data_dir.resolve()}")
    args.out.mkdir(parents=True, exist_ok=True)
    issues = []

    def issue(severity, code, detail="", *, file=""):
        issues.append({"severity": severity, "code": code, "file": file, "detail": detail})

    samples, counts, schemas = audit_files(files, args.data_dir, issue)
    if len(files) != EXPECTED_SAMPLES:
        issue("ERROR", "unexpected_file_count", f"{len(files)} != {EXPECTED_SAMPLES}")
    if len(samples) != EXPECTED_SAMPLES:
        issue("ERROR", "unexpected_readable_sample_count", str(len(samples)))
    n_patients = samples.patient_id.replace("", pd.NA).nunique() if not samples.empty else 0
    if n_patients != EXPECTED_PATIENTS:
        issue("ERROR", "unexpected_patient_count", f"{n_patients} != {EXPECTED_PATIENTS}")

    samples.to_csv(args.out / "metadata_audit.csv", index=False)
    counts.to_csv(args.out / "sample_annotation_counts.csv", index=False)
    schemas.to_csv(args.out / "metadata_schema.csv", index=False)
    total_cells = int(samples.n_cells.sum()) if not samples.empty else 0
    if not samples.empty:
        report_coverage(samples, args.out, issue)
        report_annotations(counts, total_cells, args.out, issue)

    log = pd.DataFrame(issues, columns=["severity", "code", "file", "detail"])
    log.to_csv(args.out / "audit_issues.csv", index=False)
    errors = log.severity.eq("ERROR").sum()
    warnings = log.severity.eq("WARNING").sum()
    print(
        f"\nFiles found: {len(files)} | Readable samples: {len(samples)}"
        f" | Patients: {n_patients} | Cells: {total_cells:,}"
    )
    print(f"Errors: {errors} | Warnings: {warnings}")
    print(f"Reports: {args.out.resolve()}")
    if errors:
        print("REVIEW REQUIRED — do not proceed to inferential statistics yet.")
        return 2
    print("PASS (review warnings before analysis)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
