"""Compare independent annotations against GSE235063 published metadata.

Read the annotated H5AD without changing it. Match by sample + original barcode,
not row position. Export comparison tables; review plots in the notebook.
"""
import argparse
import hashlib
import json
from pathlib import Path

import anndata as ad
import pandas as pd

from b01_audit import scRNAseq_ROOT, DATASET_ID, EXPECTED_SAMPLES

# 1. Configuration
DATA_DIR = scRNAseq_ROOT / "data" / "processed" / DATASET_ID
INPUT_PATH = DATA_DIR / "cell_annotation" / "cell_annotation.h5ad"
METADATA_DIR = scRNAseq_ROOT / "data" / "metadata" / DATASET_ID
OUTPUT_DIR = DATA_DIR / "annotation_comparison"
KEYS = ["sample_id", "original_barcode"]
OBS_COLUMNS = [*KEYS, "geo_id", "patient_id", "stage", "leiden", "cell_type",
               "cell_subtype", "annotation_confidence", "annotation_flag", "malignancy_status"]
PUBLISHED_COLUMNS = {
    "Cell_Barcode": "original_barcode",
    "Library_ID": "published_library_id",
    "Classified_Celltype": "published_celltype",
    "Malignant": "published_malignant",
    "Seurat_Cluster": "published_seurat_cluster",
    "GEO_ID": "published_geo_id",
}

# 2. Load independent annotations (metadata only)
def load_annotations(input_path):
    adata = ad.read_h5ad(input_path, backed="r")
    try:
        if adata.uns.get("dataset_id") != DATASET_ID:
            raise ValueError("Unexpected dataset ID")
        if adata.uns.get("processing_stage") != "cell_annotation":
            raise ValueError("Expected cell_annotation checkpoint")
        if not set(OBS_COLUMNS).issubset(adata.obs.columns):
            raise ValueError(f"Missing fields: {set(OBS_COLUMNS) - set(adata.obs.columns)}")
        if not adata.obs_names.is_unique:
            raise ValueError("Duplicate AnnData cell IDs")
        obs = adata.obs[OBS_COLUMNS].copy().astype("string")
        obs.insert(0, "cell_id", adata.obs_names.astype(str))
    finally:
        adata.file.close()
    obs = obs.reset_index(drop=True)
    if obs.isna().any().any() or obs.apply(lambda s: s.str.strip().eq("")).any().any():
        raise ValueError("Missing/blank independent annotation or identifier")
    for col in ["sample_id", "original_barcode", "geo_id"]:
        obs[col] = obs[col].str.strip()
    if obs.duplicated(KEYS).any():
        raise ValueError("Duplicate sample/barcode pairs in AnnData")
    if set(obs["sample_id"]) != set(EXPECTED_SAMPLES):
        raise ValueError("Unexpected sample IDs")
    print("Input:", input_path, f"({len(obs):,} cells)")
    return obs

# 3. Load published labels for the samples in the checkpoint
def load_published_metadata(obs, metadata_dir):
    frames, sources = [], []
    for sample, cells in obs.groupby("sample_id", sort=True):
        accessions = cells["geo_id"].unique()
        if len(accessions) != 1:
            raise ValueError(f"Expected one accession for {sample}")
        geo_id = str(accessions[0])
        path = metadata_dir / f"{geo_id}_{sample}_processed_metadata.tsv.gz"
        metadata = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
        metadata.columns = metadata.columns.str.strip()
        required = {"Cell_Barcode", "Library_ID", "Classified_Celltype", "Malignant"}
        if not required.issubset(metadata.columns):
            raise ValueError(f"{path.name}: missing {required - set(metadata.columns)}")
        if not metadata.columns.is_unique:
            raise ValueError(f"Duplicate column names in {path.name}")
        metadata = metadata[[c for c in PUBLISHED_COLUMNS if c in metadata]].rename(columns=PUBLISHED_COLUMNS)
        metadata = metadata.apply(lambda s: s.str.strip())
        if metadata.empty or not metadata["published_library_id"].eq(sample).all():
            raise ValueError(f"Incorrect Library_ID or empty metadata in {path.name}")
        if metadata["original_barcode"].eq("").any() or metadata["original_barcode"].duplicated().any():
            raise ValueError(f"Missing/duplicate published barcodes in {path.name}")
        # Published GEO_ID is a study-specific identifier, not necessarily a GSM.
        metadata.insert(0, "sample_id", sample)
        metadata["published_source_file"] = path.name
        frames.append(metadata)
        sources.append({"sample_id": sample, "path": str(path), "n_rows": len(metadata),
                        "sha256": hashlib.sha256(path.read_bytes()).hexdigest()})
        print(f"{sample}: {len(metadata):,} published rows")
    return pd.concat(frames, ignore_index=True), sources

# 4. Match by sample/barcode and audit coverage
def match_cells(obs, published):
    matched = obs.merge(published, on=KEYS, how="left", validate="one_to_one", indicator=True, sort=False)
    if not matched["cell_id"].equals(obs["cell_id"]):
        raise ValueError("Cell ordering changed unexpectedly")
    matched["metadata_matched"] = matched.pop("_merge").eq("both")
    # Preserve authors' labels verbatim; blanks do not become an assigned class.
    for col in ["published_celltype", "published_malignant"]:
        matched[col] = matched[col].fillna("")
    matched["published_label_available"] = matched["metadata_matched"] & matched["published_celltype"].ne("")
    extra = published.merge(obs[KEYS], on=KEYS, how="left", indicator=True, validate="one_to_one")
    extra = extra.loc[extra["_merge"].eq("left_only")].drop(columns="_merge")
    rows = []
    for sample, cells in matched.groupby("sample_id", sort=True):
        n = len(cells)
        found = int(cells["metadata_matched"].sum())
        rows.append({"sample_id": sample, "n_independent": n,
                     "n_published": int(published["sample_id"].eq(sample).sum()),
                     "n_matched": found, "n_unmatched": n-found,
                     "n_published_only": int(extra["sample_id"].eq(sample).sum()),
                     "n_matched_with_celltype": int(cells["published_label_available"].sum()),
                     "match_fraction": found/n})
    return matched, pd.DataFrame(rows), extra

# 5. Export the comparison, without modifying the source H5AD
def save_results(matched, audit, extra, sources, args):
    out = args.output_dir
    out.mkdir(parents=True, exist_ok=True)
    audit.to_csv(out / "barcode_match_summary.tsv", sep="\t", index=False)
    extra.to_csv(out / "published_only_cells.tsv.gz", sep="\t", index=False)
    matched.loc[~matched["metadata_matched"], ["cell_id", *KEYS]].to_csv(
        out / "unmatched_cells.tsv", sep="\t", index=False)
    print("\n========== BARCODE MATCH SUMMARY ==========\n", audit.to_string(index=False))
    if not args.allow_unmatched and not matched["metadata_matched"].all():
        raise ValueError("Unmatched input cells: inspect audit reports before proceeding. "
                         "Use --allow-unmatched only after review.")
    valid = matched.loc[matched["published_label_available"]]
    if valid.empty:
        raise ValueError("No matched cells with published cell-type labels")
    matched.to_csv(out / "cell_annotation_comparison.tsv.gz", sep="\t", index=False)
    for field, name in [("leiden", "cluster_vs_published"), ("cell_type", "cell_type_vs_published"),
                        ("cell_subtype", "cell_subtype_vs_published")]:
        counts = pd.crosstab(valid[field], valid["published_celltype"])
        if field == "leiden":
            counts = counts.sort_index(key=lambda s: s.astype(int))
        counts.to_csv(out / f"{name}_counts.tsv", sep="\t")
        counts.div(counts.sum(axis=1), axis=0).to_csv(out / f"{name}_row_fractions.tsv", sep="\t")
    provenance = {"source_annotation_file": str(args.input), "dataset_id": DATASET_ID,
                  "join_keys": KEYS, "n_cells": len(matched),
                  "n_matched": int(matched["metadata_matched"].sum()),
                  "published_sources": sources, "published_labels_are_ground_truth": False}
    (out / "comparison_provenance.json").write_text(json.dumps(provenance, indent=2)+"\n")
    print("\nPublished cell-type labels:\n", valid["published_celltype"].value_counts().to_string())
    print("\nPublished Malignant field (raw values):\n",
          matched.loc[matched["metadata_matched"], "published_malignant"].value_counts(dropna=False).to_string())
    print("Saved:", out)

# 6. Coordinate analysis
def run_analysis(args):
    print(f"\n{'=' * 60}\nPUBLISHED ANNOTATION COMPARISON\n{'=' * 60}")
    obs = load_annotations(args.input)
    published, sources = load_published_metadata(obs, args.metadata_dir)
    matched, audit, extra = match_cells(obs, published)
    save_results(matched, audit, extra, sources, args)
    return 0

# 7. Command-line arguments
def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=INPUT_PATH)
    parser.add_argument("--metadata-dir", type=Path, default=METADATA_DIR)
    parser.add_argument("--output-dir", type=Path, default=OUTPUT_DIR)
    parser.add_argument("--allow-unmatched", action="store_true", help="Keep unmatched cells flagged after audit")
    return parser.parse_args()


def main():
    return run_analysis(parse_args())


if __name__ == "__main__":
    raise SystemExit(main())
