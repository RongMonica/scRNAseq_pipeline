#!/usr/bin/env python3
"""Summarize GSE235063 metadata without loading expression matrices."""

import re
from pathlib import Path

import pandas as pd

scRNAseq_ROOT = Path(__file__).resolve().parents[1]
GEO_ACCESSION = "GSE235063"
DATA_DIR = scRNAseq_ROOT / "data" / "metadata" / GEO_ACCESSION
EXPECTED_SAMPLES = 75
EXPECTED_PATIENTS = 28

STAGE_MAP = {
    "diagnosis": "DX",
    "dx": "DX",
    "remission": "REM",
    "rem": "REM",
    "relapse": "REL",
    "rel": "REL",
}

ANNOTATIONS = ["Classified_Celltype", "Malignant"]
SAMPLE_FIELDS = ["Library_ID", "Patient_ID", "Patient_Sample", "Biopsy_Origin"]
REPORT_DIR = scRNAseq_ROOT / "reports" / "dc_full_cohort"
OUT_DIR = REPORT_DIR / "tables"



def run_analysis(data_dir: Path = DATA_DIR, out: Path = OUT_DIR):
    """Run the metadata audit and return the three summary tables."""
    data_dir, out = Path(data_dir), Path(out)
    files = sorted(
        p
        for p in data_dir.rglob("*processed_metadata.tsv*")
        if p.is_file() and p.name.endswith((".tsv", ".tsv.gz"))
    )
    if not files:
        raise SystemExit(f"No metadata files found in {data_dir}")

    out.mkdir(parents=True, exist_ok=True)
    samples, counts = [], []

    for path in files:
        cells = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
        required = SAMPLE_FIELDS + ANNOTATIONS
        if cells.empty or not set(required).issubset(cells.columns):
            raise ValueError(
                f"{path.name}: empty table or missing columns: "
                f"{set(required) - set(cells.columns)}"
            )

        fields = cells[SAMPLE_FIELDS].apply(lambda col: col.str.strip())
        if fields.eq("").any().any() or fields.nunique().ne(1).any():
            raise ValueError(f"{path.name}: missing or inconsistent sample identity")
        row = fields.iloc[0]

        stage = STAGE_MAP.get(row.Patient_Sample.lower(), "")
        library_stage = STAGE_MAP.get(row.Library_ID.split("_")[-1].lower(), "")
        if not stage or (library_stage and stage != library_stage):
            print(f"WARNING: review stage for {row.Library_ID}: {row.Patient_Sample}")
            stage = ""  # Do not silently assign conflicting stages.

        blast = cells.get("Clinical_Blast_Percent", pd.Series([""])).iloc[0].strip()
        gsm = re.search(r"GSM\d+", path.name)
        sample = {
            "file": str(path.relative_to(data_dir)),
            "gsm": gsm.group() if gsm else "",
            "library_id": row.Library_ID,
            "patient_id": row.Patient_ID,
            "patient_sample_raw": row.Patient_Sample,
            "biopsy_origin": row.Biopsy_Origin,
            "stage": stage,
            "n_cells": len(cells),
            "clinical_blast_raw": blast,
            "clinical_blast_reported_numeric": pd.to_numeric(
                blast.rstrip("%"), errors="coerce"
            ),
        }
        samples.append(sample)

        grouped = (
            cells.groupby(ANNOTATIONS, dropna=False)
            .size()
            .reset_index(name="n_cells")
        )
        counts.append(
            grouped.assign(
                **{
                    k: sample[k]
                    for k in [
                        "file", "gsm", "library_id", "patient_id", "biopsy_origin", "stage"
                    ]
                }
            )
        )

    samples = pd.DataFrame(samples)
    counts = pd.concat(counts, ignore_index=True)
    inventory = counts.groupby(ANNOTATIONS, as_index=False).agg(
        n_cells=("n_cells", "sum"),
        n_files=("file", "nunique"),
    )

    if (
        samples.library_id.duplicated().any()
        or samples.loc[samples.gsm.ne(""), "gsm"].duplicated().any()
    ):
        raise ValueError("Duplicate sample IDs: check for repeated metadata files.")

    samples.to_csv(out / "metadata_audit.csv", index=False)
    counts.to_csv(out / "sample_annotation_counts.csv", index=False)
    inventory.to_csv(out / "annotation_inventory.csv", index=False)

    n_patients = samples.patient_id.nunique()
    print(
        f"Samples: {len(samples)}/{EXPECTED_SAMPLES} | Patients: {n_patients}/{EXPECTED_PATIENTS}"
        f" | Cells: {samples.n_cells.sum():,}"
    )
    if len(samples) != EXPECTED_SAMPLES or n_patients != EXPECTED_PATIENTS:
        print("WARNING: unexpected cohort size")

    print("\nPublished annotations:\n", inventory.to_string(index=False))
    print(
        "\nSamples by tissue and stage:\n",
        samples.groupby(["biopsy_origin", "stage"]).size(),
    )
    print(
        "\nPatient-stage coverage (unresolved stages excluded):\n",
        pd.crosstab([samples.patient_id, samples.biopsy_origin], samples.stage)
        .reindex(columns=["DX", "REM", "REL"], fill_value=0)
        .to_string(),
    )
    print(f"\nOutputs: {out}")

    return samples, counts, inventory


if __name__ == "__main__":
    run_analysis()
