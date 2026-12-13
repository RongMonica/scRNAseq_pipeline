"""Normalize combined count data and identify highly variable genes (no filtering)."""

import argparse

import anndata as ad
import numpy as np
import scanpy as sc
from scipy import sparse
from scipy.sparse import issparse

from b01_audit import scRNAseq_ROOT, DATASET_ID, EXPECTED_SAMPLES


# 1. Configuration
DATA_DIR = scRNAseq_ROOT / "data" / "processed" / DATASET_ID
INPUT_DIR = DATA_DIR / "combined"
OUTPUT_DIR = DATA_DIR / "normalized"

TARGET_SUM = 10_000
N_TOP_GENES = 2_000
HVG_FLAVOR = "seurat"
BATCH_KEY = "sample_id"


# 2. Load and validate combined AnnData
def load_combined():
    input_path = INPUT_DIR / "combined_counts.h5ad"
    adata = ad.read_h5ad(input_path)

    if adata.uns.get("processing_stage") != "combined_counts":
        raise ValueError("Expected combined count data")

    if adata.uns.get("expression_scale") != "unnormalized_counts":
        raise ValueError("Expected unnormalized counts in .X")

    if "log1p" in adata.uns or "normalization" in adata.uns:
        raise ValueError("Input already contains normalization metadata")

    if not adata.obs_names.is_unique or not adata.var_names.is_unique:
        raise ValueError("Duplicate cell or gene IDs")

    X = adata.X

    if X is None or adata.n_obs == 0 or adata.n_vars == 0:
        raise ValueError("Missing expression data")

    if not isinstance(
        X, (np.ndarray, sparse.csr_matrix, sparse.csc_matrix)
    ):
        raise TypeError("Unsupported expression matrix type")

    if BATCH_KEY not in adata.obs:
        raise ValueError("Missing sample IDs")

    samples = adata.obs[BATCH_KEY]
    if samples.isna().any() or set(samples.unique()) != set(EXPECTED_SAMPLES):
        raise ValueError("Combined sample IDs do not match expected samples")

    # Check stored values without converting the sparse matrix to dense.
    values = (
        X.data
        if isinstance(X, (sparse.csr_matrix, sparse.csc_matrix))
        else X
    )

    if not np.isfinite(values).all() or (values < 0).any():
        raise ValueError("Counts must be finite and nonnegative")

    if not np.equal(values, np.floor(values)).all():
        raise ValueError("Noninteger expression values found")

    totals = np.asarray(X.sum(axis=1)).ravel()
    if not np.isfinite(totals).all() or (totals <= 0).any():
        raise ValueError("Invalid cell counts after gene alignment")

    print("Input:", input_path)
    print(adata)
    print("\nCells per sample:")
    print(samples.value_counts())

    return adata


# 3. Preserve counts and normalize expression
def normalize_log1p(adata, target_sum):
    X = adata.X

    if X is None or adata.n_obs == 0 or adata.n_vars == 0:
        raise ValueError("Missing expression data")

    if not isinstance(
        X, (np.ndarray, sparse.csr_matrix, sparse.csc_matrix)
    ):
        raise TypeError("Unsupported expression matrix type")

    # The current combine_samples.py does not create a counts layer.
    if "counts" in adata.layers:
        raise ValueError("Unexpected existing counts layer; check combined input")

    adata.layers["counts"] = X.copy()
    original_totals = np.asarray(X.sum(axis=1)).ravel()

    sc.pp.normalize_total(adata, target_sum=target_sum)

    X = adata.X
    if X is None:
        raise ValueError("Missing normalized expression matrix")

    normalized_totals = np.asarray(X.sum(axis=1)).ravel()
    if not np.allclose(normalized_totals, target_sum, rtol=1e-5, atol=1e-3):
        raise ValueError("Unexpected library sizes after normalization")

    sc.pp.log1p(adata)

    adata.uns["normalization"] = {
        "method": "normalize_total_log1p",
        "target_sum": target_sum,
    }
    adata.uns["expression_scale"] = "log1p_normalized_counts"

    print("\n========== NORMALIZATION ==========")
    print("Median counts before normalization:", np.median(original_totals))
    print("Target total counts:", target_sum)
    print("Minimum normalized total before log1p:", normalized_totals.min())
    print("Maximum normalized total before log1p:", normalized_totals.max())
    print("Original counts preserved in .layers['counts']")


# 4. Identify highly variable genes without subsetting
def select_hvgs(adata, n_top_genes, batch_key):
    sc.pp.highly_variable_genes(
        adata,
        flavor=HVG_FLAVOR,
        n_top_genes=n_top_genes,
        batch=f"obs.{batch_key}" if batch_key is not None else None,
        subset=False,
    )

    n_selected = int(adata.var["highly_variable"].sum())
    if n_selected == 0:
        raise ValueError("No highly variable genes selected")

    adata.uns["hvg_selection"] = {
        "flavor": HVG_FLAVOR,
        "n_top_genes_requested": n_top_genes,
        "n_hvgs_selected": n_selected,
        "batch_key": batch_key if batch_key is not None else "none",
        "subset": False,
    }

    print("\n========== HIGHLY VARIABLE GENES ==========")
    print("HVG method:", HVG_FLAVOR)
    print("Batch key:", batch_key)
    print("Requested HVGs:", n_top_genes)
    print("Selected HVGs:", n_selected)
    print("Total genes retained:", adata.n_vars)


# 5. Coordinate normalization and save checkpoint
def run_analysis(args):
    if not np.isfinite(args.target_sum) or args.target_sum <= 0:
        raise ValueError("Target sum must be finite and positive")

    print(f"\n{'=' * 60}\nNORMALIZATION\n{'=' * 60}")
    adata = load_combined()
    original_shape = adata.shape

    if not 1 <= args.n_top_genes <= adata.n_vars:
        raise ValueError("Number of HVGs must be between 1 and total genes")

    normalize_log1p(adata, args.target_sum)
    batch_key = None if args.no_batch_aware_hvg else BATCH_KEY
    select_hvgs(adata, args.n_top_genes, batch_key)

    if adata.shape != original_shape:
        raise ValueError("Unexpected cell or gene loss")

    adata.uns["processing_stage"] = "normalized"
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    # Keep parameter-sensitivity runs separate from the default checkpoint.
    suffix = ""
    if args.target_sum != TARGET_SUM:
        suffix += f"_target{args.target_sum:g}"
    if args.n_top_genes != N_TOP_GENES:
        suffix += f"_{args.n_top_genes}hvg"
    if args.no_batch_aware_hvg:
        suffix += "_global"

    output_path = OUTPUT_DIR / f"normalized{suffix}.h5ad"
    adata.write_h5ad(output_path, compression="gzip")

    print("\n========== NORMALIZATION SUMMARY ==========")
    print(adata)
    print("Cells and genes retained:", adata.shape)
    print("No additional QC filtering applied.")
    print("Saved:", output_path)
    return 0


# 6. Command-line arguments and entry point
def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--target-sum",
        type=float,
        default=TARGET_SUM,
        help="Total counts per cell before log1p; default: 10000",
    )
    parser.add_argument(
        "--n-top-genes",
        type=int,
        default=N_TOP_GENES,
        help="Number of highly variable genes; default: 2000",
    )
    parser.add_argument(
        "--no-batch-aware-hvg",
        action="store_true",
        help="Select HVGs globally rather than by sample",
    )
    return parser.parse_args()


def main():
    args = parse_args()
    return run_analysis(args)


if __name__ == "__main__":
    raise SystemExit(main())
