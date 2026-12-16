"""Apply reviewed, provisional lineage annotations from a TSV configuration."""

import argparse
import hashlib
from pathlib import Path

import anndata as ad
import pandas as pd

from b01_audit import scRNAseq_ROOT, DATASET_ID, EXPECTED_SAMPLES


# 1. Configuration
DATA_DIR = scRNAseq_ROOT / "data" / "processed" / DATASET_ID
INPUT_DIR = DATA_DIR / "marker_genes"
OUTPUT_DIR = DATA_DIR / "cell_annotation"

GROUPBY = "leiden"
ANNOTATION_VERSION = "manual_v1"
ANNOTATION_PATH = (
    scRNAseq_ROOT / "config" / DATASET_ID / "manual_cell_annotations_v1.tsv"
)

# Fingerprint of the reviewed 52,887-cell clustering (cell ID + cluster).
# Prevent applying these numeric cluster labels to a different clustering run.
REVIEWED_FINGERPRINT = "1dec95a669aa37e7f2469d055998c337da14831de425eed937691f364fc6b05a"


# 2. Load manual annotation configuration
# Confidence refers to transcriptional phenotype, not malignancy.
ANNOTATION_COLUMNS = [
    "cell_type",
    "cell_subtype",
    "annotation_confidence",
    "annotation_markers",
    "annotation_flag",
]


def load_annotations(annotation_path):
    annotations = (
        pd.read_csv(
            annotation_path,
            sep="\t",
            dtype=str,
            keep_default_na=False,
        )
        .rename(
            columns={
                "confidence": "annotation_confidence",
                "markers": "annotation_markers",
                "flag": "annotation_flag",
            }
        )
    )

    required = ["cluster", *ANNOTATION_COLUMNS]
    if not set(required).issubset(annotations.columns):
        raise ValueError("Missing required annotation columns")

    if not annotations.columns.is_unique:
        raise ValueError("Duplicate annotation columns after renaming")

    annotations = annotations[required].apply(lambda col: col.str.strip())

    if annotations.empty or annotations.eq("").any().any():
        raise ValueError("Empty annotation table or blank annotation fields")

    if annotations["cluster"].duplicated().any():
        raise ValueError("Duplicate cluster IDs in annotation table")

    if not annotations["annotation_confidence"].isin(["high", "medium", "low"]).all():
        raise ValueError("Annotation confidence must be high, medium or low")

    print("Annotations:", annotation_path)
    return annotations.set_index("cluster")


# 3. Load and validate the marker checkpoint
def clustering_fingerprint(adata):
    digest = hashlib.sha256()
    pairs = zip(
        adata.obs_names.astype(str),
        adata.obs[GROUPBY].astype(str),
    )

    for cell_id, cluster in sorted(pairs):
        digest.update(f"{cell_id}\t{cluster}\n".encode("utf-8"))

    return digest.hexdigest()


def load_markers(input_path):
    adata = ad.read_h5ad(input_path)

    if adata.uns.get("processing_stage") != "marker_genes":
        raise ValueError("Expected marker_genes AnnData checkpoint")

    if adata.uns.get("dataset_id") != DATASET_ID:
        raise ValueError("Unexpected dataset ID")

    if adata.uns.get("expression_scale") != "log1p_normalized_counts":
        raise ValueError("Expected log-normalized expression in .X")

    if adata.X is None or "counts" not in adata.layers:
        raise ValueError("Missing expression or preserved counts")

    if not adata.obs_names.is_unique or not adata.var_names.is_unique:
        raise ValueError("Duplicate cell or gene IDs")

    required = {GROUPBY, "sample_id", "patient_id", "stage"}
    if not required.issubset(adata.obs.columns):
        raise ValueError("Missing clustering or sample metadata")

    if adata.obs[list(required)].isna().any().any():
        raise ValueError("Missing cluster or sample labels")

    if set(adata.obs["sample_id"].unique()) != set(EXPECTED_SAMPLES):
        raise ValueError("Unexpected sample IDs")

    if not {"X_pca", "X_umap"}.issubset(adata.obsm):
        raise ValueError("Missing PCA or UMAP coordinates")

    if not {
        "marker_genes_run",
        "rank_genes_groups",
        "clustering_run",
    }.issubset(adata.uns):
        raise ValueError("Missing marker results or analysis provenance")

    if adata.uns["marker_genes_run"].get("groupby") != GROUPBY:
        raise ValueError("Marker results must be grouped by Leiden cluster")

    if clustering_fingerprint(adata) != REVIEWED_FINGERPRINT:
        raise ValueError(
            "Cluster membership differs from the reviewed baseline. "
            "Review markers and revise the map before annotating."
        )

    new_fields = set(ANNOTATION_COLUMNS) | {"malignancy_status"}
    if new_fields.intersection(adata.obs.columns):
        raise ValueError("Input already contains annotation fields")

    print("Input:", input_path)
    print(adata)
    return adata


# 4. Assign provisional annotations without changing the clustering
def annotate_cells(adata, annotations):
    labels = adata.obs[GROUPBY].astype(str)
    observed = set(labels)
    configured = set(annotations.index)

    if observed != configured:
        raise ValueError(
            f"Cluster IDs do not match annotation table: "
            f"missing={sorted(observed - configured)}, "
            f"extra={sorted(configured - observed)}"
        )

    for column in ANNOTATION_COLUMNS:
        values = labels.map(annotations[column])

        if values.isna().any():
            raise ValueError(f"Incomplete annotation in {column}")

        adata.obs[column] = pd.Categorical(values)

    # Neither normal lineage markers nor sample dominance establish malignancy.
    adata.obs["malignancy_status"] = pd.Categorical(["unassigned"] * adata.n_obs)


# 5. Summarize annotations with sample composition
def summarize_annotations(adata):
    rows = []

    for cluster, cells in adata.obs.groupby(GROUPBY, observed=True):
        cluster = str(cluster)
        sample_counts = cells["sample_id"].value_counts()

        row = {
            "cluster": cluster,
            "n_cells": len(cells),
            **{column: cells[column].iloc[0] for column in ANNOTATION_COLUMNS},
            "malignancy_status": "unassigned",
            "dominant_sample": str(sample_counts.idxmax()),
            "dominant_fraction": float(sample_counts.max() / len(cells)),
        }
        rows.append(row)

    summary = pd.DataFrame(rows).sort_values(
        "cluster",
        key=lambda s: s.astype(int),
    )

    if int(summary["n_cells"].sum()) != adata.n_obs:
        raise ValueError("Annotation summary does not account for all cells")

    return summary.reset_index(drop=True)


# 6. Determine output paths and save results
def get_output_path(args):
    output = args.output or OUTPUT_DIR / "cell_annotation.h5ad"

    if output.suffix != ".h5ad":
        raise ValueError("Output must have .h5ad extension")
    if output.resolve() == args.input.resolve():
        raise ValueError("Output must not overwrite the marker input")

    summary_path = output.with_name(f"{output.stem}_summary.tsv")
    if summary_path.resolve() == args.annotations.resolve():
        raise ValueError("Summary must not overwrite the annotation configuration")

    return output


def save_results(adata, summary, args, output_path):
    summary_path = output_path.with_name(f"{output_path.stem}_summary.tsv")

    adata.uns["processing_stage"] = "cell_annotation"
    adata.uns["cell_annotation_run"] = {
        "source_marker_file": str(args.input),
        "method": "manual_cluster_marker_review",
        "annotation_version": ANNOTATION_VERSION,
        "source_annotation_file": str(args.annotations),
        "annotation_file_sha256": hashlib.sha256(
            args.annotations.read_bytes()
        ).hexdigest(),
        "groupby": GROUPBY,
        "cluster_fingerprint": REVIEWED_FINGERPRINT,
        "n_clusters": int(summary.shape[0]),
        "n_cells": int(adata.n_obs),
        "published_labels_used": False,
        "malignancy_inferred": False,
        "confidence_definition": "qualitative confidence in provisional phenotype",
        "annotation_summary": summary_path.name,
    }

    output_path.parent.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(output_path, compression="gzip")
    summary.to_csv(summary_path, sep="\t", index=False)

    print("\n========== ANNOTATION SUMMARY ==========")
    print(
        summary[
            ["cluster", "n_cells", "cell_type", "cell_subtype", "annotation_flag"]
        ].to_string(index=False)
    )
    print("\nBroad cell types:")
    print(adata.obs["cell_type"].value_counts().to_string())

    print("Saved:", output_path)
    print("Saved:", summary_path)


# 7. Coordinate analysis
def run_analysis(args):
    print(f"\n{'=' * 60}\nCELL-TYPE ANNOTATION\n{'=' * 60}")

    output_path = get_output_path(args)
    annotations = load_annotations(args.annotations)
    adata = load_markers(args.input)

    annotate_cells(adata, annotations)
    summary = summarize_annotations(adata)

    save_results(adata, summary, args, output_path)
    return 0


# 8. Command-line arguments and entry point
def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)

    parser.add_argument(
        "--input",
        type=Path,
        default=INPUT_DIR / "marker_genes.h5ad",
    )
    parser.add_argument(
        "--annotations",
        type=Path,
        default=ANNOTATION_PATH,
        help="Manual annotation TSV",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=None,
    )

    return parser.parse_args()


def main():
    return run_analysis(parse_args())


if __name__ == "__main__":
    raise SystemExit(main())
