"""Audit gene alignment and combine QC-annotated AnnData objects."""

import argparse
import json

import anndata as ad
import numpy as np
import pandas as pd

from b01_audit import scRNAseq_ROOT, DATASET_ID, EXPECTED_SAMPLES


# 1. Configuration
DATA_DIR = scRNAseq_ROOT / "data" / "processed" / DATASET_ID
INPUT_DIR = DATA_DIR / "qc_metrics"
OUTPUT_DIR = DATA_DIR / "combined"
REPORT_DIR = scRNAseq_ROOT / "reports" / "combine" / DATASET_ID
MARKER_PATH = scRNAseq_ROOT / "config" / "marker_genes.json"

JOIN_METHOD = "inner"

REQUIRED_OBS_COLUMNS = [
    "original_barcode", "sample_id", "patient_id", "stage", "geo_id",
    "total_counts", "n_genes_by_counts", "pct_counts_mt",
    "pct_counts_ribo", "pct_counts_hb", "doublet_score",
    "predicted_doublet",
]


# 2. Load marker gene configuration

def load_marker_genes():
    with MARKER_PATH.open(encoding="utf-8") as f:
        markers = json.load(f)

    if not isinstance(markers, dict) or not markers:
        raise ValueError("Marker configuration must be a nonempty dictionary")

    for group, genes in markers.items():
        if not isinstance(genes, list) or not genes or not all(
            isinstance(gene, str) and gene.strip() for gene in genes
        ):
            raise ValueError(f"Invalid marker list: {group}")

    return markers


# 3. Load and validate QC-annotated samples
def load_samples():
    adatas = {}

    for sample_id in EXPECTED_SAMPLES:
        input_path = INPUT_DIR / f"{sample_id}_qc_metrics.h5ad"
        adata = ad.read_h5ad(input_path)

        if not adata.obs_names.is_unique:
            raise ValueError(f"Duplicate cell IDs: {sample_id}")
        
        if not adata.var_names.is_unique:
            raise ValueError(f"Duplicate gene IDs: {sample_id}")
        
        if adata.X is None or adata.n_obs == 0:
            raise ValueError(f"Missing expression data: {sample_id}")

        missing = set(REQUIRED_OBS_COLUMNS) - set(adata.obs.columns)
        if missing:
            raise ValueError(f"Missing metadata in {sample_id}: {sorted(missing)}")
        
        if not adata.obs["sample_id"].eq(sample_id).all():
            raise ValueError(f"Sample ID mismatch: {sample_id}")

        adatas[sample_id] = adata
        print(f"{sample_id}: {adata.shape}")

    return adatas


# 4. Audit gene alignment to evaluate how much gene expression information would be lost if we combined all nine samples using an inner join
def audit_gene_alignment(adatas):
    gene_sets = {
        sid: set(adata.var_names) 
        for sid, adata in adatas.items()
    }

    common_genes = set.intersection(*gene_sets.values())
    all_genes = set.union(*gene_sets.values())

    if not common_genes:
        raise ValueError("No common genes found")

    print("\n========== GENE ALIGNMENT ==========")
    print("Common genes:", len(common_genes))
    print("Union genes:", len(all_genes))

    results = []
    for sid, adata in adatas.items():
        genes = gene_sets[sid]
        mask = adata.var_names.isin(common_genes)

        X = adata.X
        if X is None:
            raise ValueError(f"Missing expression matrix: {sid}")

        original_counts = np.asarray(X.sum(axis=1)).ravel()
        aligned_counts = np.asarray(X[:, mask].sum(axis=1)).ravel()

        if np.any(original_counts <= 0):
            raise ValueError(f"Invalid cell counts: {sid}")

        pct_retained = aligned_counts / original_counts * 100

        results.append({
            "sample_id": sid,
            "n_cells": adata.n_obs,
            "n_original_genes": len(genes),
            "n_common_genes": len(common_genes),
            "n_genes_removed": len(genes - common_genes),
            "n_genes_missing": len(all_genes - genes),
            "pct_total_counts_retained": (
                aligned_counts.sum() / original_counts.sum() * 100
            ),
            "median_pct_cell_counts_retained": np.median(pct_retained),
            "p01_pct_cell_counts_retained": np.quantile(pct_retained, 0.01),
            "min_pct_cell_counts_retained": pct_retained.min(),
            "n_zero_count_cells": int((aligned_counts == 0).sum()),
        })

    summary = pd.DataFrame(results)
    summary.to_csv(
        REPORT_DIR / "gene_alignment_summary.tsv", 
        sep="\t", 
        index=False
    )
    print(summary.to_string(index=False))

    genes = sorted(all_genes)
    availability = pd.DataFrame({
            sid: [gene in features for gene in genes]
            for sid, features in gene_sets.items()
        }, 
        index=genes
    )
    availability.index.name = "gene"
    availability.to_csv(REPORT_DIR / "gene_availability.tsv", sep="\t")

    return summary, availability


# 5. Check biological marker availability
def check_markers(availability, marker_genes):
    genes = set()
    for group in marker_genes.values():
        for gene in group:
            genes.add(gene)

    genes = sorted(genes)

    markers = availability.reindex(genes, fill_value=False).copy()

    markers["retained_by_inner_join"] = markers.all(axis=1)
    markers.to_csv(REPORT_DIR / "marker_availability.tsv", sep="\t")

    missing = markers.loc[~markers["retained_by_inner_join"]]
    print("\n========== MARKER AVAILABILITY ==========")

    if missing.empty:
        print("All selected markers retained.")
    else:
        print("Markers not retained by inner join:")
        print(missing.to_string())

    return markers


# 6. Combine samples
def combine_samples(adatas):
    combined = ad.concat(
        adatas, 
        axis="obs", 
        join=JOIN_METHOD,
        merge="same", 
        index_unique=None,
    )

    expected_cells = sum(adata.n_obs for adata in adatas.values())

    if combined.n_obs != expected_cells:
        raise ValueError("Unexpected cell loss during concatenation")
    
    if not combined.obs_names.is_unique:
        raise ValueError("Cell IDs are not globally unique")
    
    if not combined.var_names.is_unique:
        raise ValueError("Duplicate gene IDs")

    missing = set(REQUIRED_OBS_COLUMNS) - set(combined.obs.columns)

    if missing:
        raise ValueError(f"Missing combined metadata: {sorted(missing)}")

    # Keep stable gene annotations rather than per-sample gene QC statistics.
    gene_columns = ["gene_file_col_0", "mt", "ribo", "hb"]

    combined.var = combined.var[
        [c for c in gene_columns if c in combined.var]
    ].copy()

    # Original QC metrics remain unchanged in .obs.
    if combined.X is None:
        raise ValueError("Missing combined expression matrix")
    
    combined.obs["aligned_total_counts"] = np.asarray(
        combined.X.sum(axis=1)
    ).ravel()

    if combined.obs["aligned_total_counts"].le(0).any():
        raise ValueError("Nonpositive-count cells after alignment")

    combined.uns["dataset_id"] = DATASET_ID
    combined.uns["processing_stage"] = "combined_counts"
    combined.uns["join_method"] = JOIN_METHOD
    combined.uns["source_qc_files"] = {
        sid: str(INPUT_DIR / f"{sid}_qc_metrics.h5ad") for sid in adatas
    }
    combined.uns["scrublet_thresholds"] = {
        sid: float(adata.uns["scrublet"]["threshold"])
        for sid, adata in adatas.items()
    }

    # Preserve the imported expression-scale label if consistent across inputs.
    scales = [adata.uns.get("expression_scale") for adata in adatas.values()]
    if isinstance(scales[0], str) and all(s == scales[0] for s in scales):
        combined.uns["expression_scale"] = scales[0]

    print("\n========== COMBINED ANNDATA ==========")
    print(combined)
    print("\nCells per sample:")
    print(combined.obs["sample_id"].value_counts())
    return combined


# 7. Coordinate analysis
def run_analysis(args):
    REPORT_DIR.mkdir(parents=True, exist_ok=True)
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    marker_genes = load_marker_genes()
    adatas = load_samples()
    summary, availability = audit_gene_alignment(adatas)
    check_markers(availability, marker_genes)

    if not args.combine:
        print("\nGene alignment audit completed.")
        print("Review reports before combining samples.")
        return 0

    if summary["n_zero_count_cells"].gt(0).any():
        raise ValueError("Inner join would create zero-count cells")

    combined = combine_samples(adatas)
    output_path = OUTPUT_DIR / "combined_counts.h5ad"

    combined.write_h5ad(output_path, compression="gzip")

    print("\nSaved:", output_path)
    print("Combined dimensions:", combined.shape)
    return 0


# 8. Command-line arguments and entry point
def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--combine", 
        action="store_true",
        help="Combine samples after gene alignment audit",
    )
    return parser.parse_args()


def main():
    args = parse_args()
    return run_analysis(args)


if __name__ == "__main__":
    raise SystemExit(main())
