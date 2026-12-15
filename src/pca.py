"""Run centered PCA on the existing HVGs without changing expression data."""

import argparse
from pathlib import Path

import anndata as ad
import numpy as np
import scanpy as sc
from pandas.api.types import is_bool_dtype
from scipy import sparse

from b01_audit import scRNAseq_ROOT, DATASET_ID, EXPECTED_SAMPLES


# 1. Configuration
DATA_DIR = scRNAseq_ROOT / "data" / "processed" / DATASET_ID
INPUT_DIR = DATA_DIR / "normalized"
OUTPUT_DIR = DATA_DIR / "pca"
N_COMPS = 50
RANDOM_SEED = 42


# 2. Load and validate normalized AnnData
def load_normalized(input_path):
    adata = ad.read_h5ad(input_path)

    if adata.uns.get("processing_stage") != "normalized":
        raise ValueError("Expected normalized AnnData")
    
    if adata.uns.get("expression_scale") != "log1p_normalized_counts":
        raise ValueError("Expected log-normalized expression in .X")
    
    if not {"normalization", "log1p", "hvg_selection"}.issubset(adata.uns):
        raise ValueError("Missing normalization or HVG metadata")
    
    if "counts" not in adata.layers:
        raise ValueError("Missing preserved counts layer")
    
    if not adata.obs_names.is_unique or not adata.var_names.is_unique:
        raise ValueError("Duplicate cell or gene IDs")
    
    if adata.X is None or adata.n_obs == 0 or adata.n_vars == 0:
        raise ValueError("Missing expression data")

    for name, matrix in [(".X", adata.X), ("counts", adata.layers["counts"])]:
        values = matrix.data if sparse.issparse(matrix) else matrix
        if not np.isfinite(values).all() or (values < 0).any():
            raise ValueError(f"Invalid expression values in {name}")

    required_obs = {"sample_id", "patient_id", "stage"}
    if not required_obs.issubset(adata.obs.columns):
        raise ValueError("Missing sample, patient or stage metadata")
    
    samples = adata.obs["sample_id"]
    if samples.isna().any() or set(samples.unique()) != set(EXPECTED_SAMPLES):
        raise ValueError("Sample IDs do not match expected samples")

    if "highly_variable" not in adata.var:
        raise ValueError("Missing HVG selection")
    
    hvgs = adata.var["highly_variable"]
    if not is_bool_dtype(hvgs.dtype) or hvgs.isna().any():
        raise ValueError("HVG mask must contain nonmissing boolean values")
    
    n_hvgs = int(hvgs.sum())
    if n_hvgs == 0 or n_hvgs != adata.uns["hvg_selection"]["n_hvgs_selected"]:
        raise ValueError("HVG mask does not match recorded selection")
    
    if "X_pca" in adata.obsm or "PCs" in adata.varm or "pca" in adata.uns:
        raise ValueError("Input already contains PCA results")

    print("Input:", input_path)
    print(adata)
    print("Selected HVGs:", n_hvgs)
    return adata


# 3. Perform PCA using the existing HVG mask
def run_pca(adata, n_comps, seed):
    n_hvgs = int(adata.var["highly_variable"].sum())
    if not 1 <= n_comps < min(adata.n_obs, n_hvgs):
        raise ValueError("ARPACK requires 1 <= n_comps < min(n_cells, n_hvgs)")

    original_shape = adata.shape
    sc.pp.pca(
        adata,
        n_comps=n_comps,
        mask="var.highly_variable",
        zero_center=True,
        svd_solver="arpack",
        rng=seed,
    )

    if adata.shape != original_shape:
        raise ValueError("Unexpected cell or gene loss")

    scores = np.asarray(adata.obsm["X_pca"])
    loadings = np.asarray(adata.varm["PCs"])
    variance = np.asarray(adata.uns["pca"]["variance"])
    ratios = np.asarray(adata.uns["pca"]["variance_ratio"])

    if scores.shape != (adata.n_obs, n_comps):
        raise ValueError("Unexpected PCA score dimensions")
    
    if loadings.shape != (adata.n_vars, n_comps):
        raise ValueError("Unexpected PCA loading dimensions")
    
    if variance.shape != (n_comps,) or ratios.shape != (n_comps,):
        raise ValueError("Unexpected PCA variance dimensions")
    
    if not all(np.isfinite(a).all() for a in (scores, loadings, variance, ratios)):
        raise ValueError("Nonfinite PCA results")
    
    if (ratios < 0).any() or not 0 < ratios.sum() <= 1.00001:
        raise ValueError("Invalid explained variance ratios")

    adata.uns["pca_run"] = {
        "n_comps": n_comps,
        "n_hvgs": n_hvgs,
        "random_seed": seed,
        "zero_center": True,
        "unit_variance_scaling": False,
        "svd_solver": "arpack",
    }
    print("\n========== PCA SUMMARY ==========")
    print("PCA scores:", scores.shape)
    print("PCA loadings:", loadings.shape)
    print(f"PC1 explained variance: {ratios[0]:.2%}")
    print(f"Cumulative explained variance ({n_comps} PCs): {ratios.sum():.2%}")


# 4. Coordinate analysis and save checkpoint
def run_analysis(args):
    if args.seed < 0:
        raise ValueError("Random seed must be nonnegative")
    
    print(f"\n{'=' * 60}\nPRINCIPAL COMPONENT ANALYSIS\n{'=' * 60}")

    adata = load_normalized(args.input)
    run_pca(adata, args.n_comps, args.seed)

    adata.uns["processing_stage"] = "pca"
    adata.uns["pca_run"]["source_normalized_file"] = str(args.input)

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    suffix = args.input.stem.removeprefix("normalized")

    if suffix and not suffix.startswith("_"):
        suffix = f"_{suffix}"
    if args.n_comps != N_COMPS:
        suffix += f"_{args.n_comps}pcs"
    if args.seed != RANDOM_SEED:
        suffix += f"_seed{args.seed}"

    output_path = OUTPUT_DIR / f"pca{suffix}.h5ad"
    adata.write_h5ad(output_path, compression="gzip")

    print(adata)
    print("Saved:", output_path)

    return 0


# 5. Command-line arguments and entry point
def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input", 
        type=Path, 
        default=INPUT_DIR / "normalized.h5ad",
        help="Normalized AnnData checkpoint"
    )
    parser.add_argument(
        "--n-comps", 
        type=int, 
        default=N_COMPS,
        help="Number of principal components; default: 50"
    )
    parser.add_argument(
        "--seed", 
        type=int, 
        default=RANDOM_SEED,
        help="Random seed; default: 42"
    )
    return parser.parse_args()


def main():
    return run_analysis(parse_args())


if __name__ == "__main__":
    raise SystemExit(main())
