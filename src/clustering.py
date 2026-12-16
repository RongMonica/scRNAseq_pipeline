"""Build a PCA-based neighborhood graph, run Leiden clustering and compute UMAP."""

import argparse
from pathlib import Path

import anndata as ad
import numpy as np
import scanpy as sc
from scipy.sparse.csgraph import connected_components

from b01_audit import scRNAseq_ROOT, DATASET_ID, EXPECTED_SAMPLES


# 1. Configuration
DATA_DIR = scRNAseq_ROOT / "data" / "processed" / DATASET_ID
INPUT_DIR = DATA_DIR / "pca"
OUTPUT_DIR = DATA_DIR / "clustering"
N_PCS = 30
N_NEIGHBORS = 15
RESOLUTION = 0.6
MIN_DIST = 0.3
RANDOM_SEED = 42


# 2. Load and validate PCA checkpoint
def load_pca(input_path, n_pcs, n_neighbors):
    adata = ad.read_h5ad(input_path)

    if adata.uns.get("processing_stage") != "pca":
        raise ValueError("Expected PCA AnnData")
    
    if adata.uns.get("expression_scale") != "log1p_normalized_counts":
        raise ValueError("Expected log-normalized expression in .X")
    
    if adata.X is None or "counts" not in adata.layers:
        raise ValueError("Missing expression or preserved counts")
    
    if not adata.obs_names.is_unique or not adata.var_names.is_unique:
        raise ValueError("Duplicate cell or gene IDs")
    
    if not {"sample_id", "patient_id", "stage"}.issubset(adata.obs.columns):
        raise ValueError("Missing sample, patient or stage metadata")
    
    metadata = adata.obs[["sample_id", "patient_id", "stage"]]

    if metadata.isna().any().any() or set(metadata["sample_id"].unique()) != set(EXPECTED_SAMPLES):
        raise ValueError("Unexpected sample IDs or missing metadata")
    
    if "X_pca" not in adata.obsm or "pca_run" not in adata.uns:
        raise ValueError("Missing PCA results or provenance")
    
    scores = np.asarray(adata.obsm["X_pca"])
    if scores.ndim != 2 or scores.shape[0] != adata.n_obs or not np.isfinite(scores).all():
        raise ValueError("Invalid PCA scores")
    
    if not 1 <= n_pcs <= scores.shape[1]:
        raise ValueError(f"n_pcs must be between 1 and {scores.shape[1]}")
    
    if not 2 <= n_neighbors < adata.n_obs:
        raise ValueError("n_neighbors must be at least 2 and less than n_cells")
    
    if ("neighbors" in adata.uns or "connectivities" in adata.obsp
            or "distances" in adata.obsp or "leiden" in adata.obs
            or "X_umap" in adata.obsm):
        raise ValueError("Input already contains graph, Leiden or UMAP results")
    
    print("Input:", input_path)
    print(adata)
    print(f"Using {n_pcs} of {scores.shape[1]} computed PCs")
    return adata


# 3. Construct the neighborhood graph
def build_neighbors(adata, n_pcs, n_neighbors, seed):
    sc.pp.neighbors(
        adata,
        n_pcs=n_pcs,
        n_neighbors=n_neighbors,
        use_rep="X_pca",
        metric="euclidean",
        method="umap",
        rng=seed,
    )
    graph = adata.obsp["connectivities"]
    n_components, _ = connected_components(graph, directed=False)

    print("Graph shape:", graph.shape)
    print("Connected components:", n_components)

    return int(n_components)


# 4. Cluster the graph and compute a 2D embedding
def run_clustering(adata, resolution, min_dist, seed):
    sc.tl.leiden(
        adata,
        resolution=resolution,
        flavor="igraph",
        directed=False,
        n_iterations=2,
        key_added="leiden",
        rng=seed,
    )
    sc.tl.umap(
        adata, 
        min_dist=min_dist, 
        n_components=2, 
        rng=seed
    )
    if adata.obs["leiden"].isna().any():
        raise ValueError("Missing Leiden labels")
    
    embedding = np.asarray(adata.obsm["X_umap"])
    if embedding.shape != (adata.n_obs, 2) or not np.isfinite(embedding).all():
        raise ValueError("Invalid UMAP embedding")
    
    counts = adata.obs["leiden"].value_counts().sort_index()
    
    print("\n========== CLUSTERING SUMMARY ==========")
    print("Number of clusters:", len(counts))
    print("Cells per cluster:")
    print(counts.to_string())


# 5. Coordinate analysis and save checkpoint
def run_analysis(args):
    if not np.isfinite(args.resolution) or args.resolution <= 0:
        raise ValueError("Resolution must be finite and positive")
    
    if not 0 <= args.min_dist <= 1:
        raise ValueError("min_dist must be between 0 and 1 for spread=1")
    
    if args.seed < 0:
        raise ValueError("Random seed must be nonnegative")
    
    print(f"\n{'=' * 60}\nCLUSTERING AND UMAP\n{'=' * 60}")

    adata = load_pca(
        args.input, 
        args.n_pcs, 
        args.n_neighbors
    )
    original_shape = adata.shape
    n_components = build_neighbors(
        adata, 
        args.n_pcs, 
        args.n_neighbors, 
        args.seed
    )

    run_clustering(
        adata, 
        args.resolution, 
        args.min_dist, 
        args.seed
    )
    if adata.shape != original_shape:
        raise ValueError("Unexpected cell or gene loss")
    
    adata.uns["processing_stage"] = "clustering"

    adata.uns["clustering_run"] = {
        "source_pca_file": str(args.input),
        "n_pcs": args.n_pcs,
        "n_neighbors": args.n_neighbors,
        "metric": "euclidean",
        "connectivity_method": "umap",
        "representation": "X_pca",
        "batch_correction": "none",
        "resolution": args.resolution,
        "leiden_flavor": "igraph",
        "leiden_n_iterations": 2,
        "umap_min_dist": args.min_dist,
        "random_seed": args.seed,
        "n_connected_components": n_components,
        "n_clusters": int(adata.obs["leiden"].nunique()),
    }

    if args.output is None:
        suffix = args.input.stem.removeprefix("pca")
        if suffix and not suffix.startswith("_"):
            suffix = "_" + suffix
        if args.n_pcs != N_PCS:
            suffix += f"_{args.n_pcs}pcs"
        if args.n_neighbors != N_NEIGHBORS:
            suffix += f"_k{args.n_neighbors}"
        if args.resolution != RESOLUTION:
            suffix += f"_r{args.resolution}"
        if args.min_dist != MIN_DIST:
            suffix += f"_md{args.min_dist}"
        if args.seed != RANDOM_SEED:
            suffix += f"_seed{args.seed}"

        output_path = OUTPUT_DIR / f"clustering{suffix}.h5ad"
    else:
        output_path = args.output

    if output_path.resolve() == args.input.resolve():
        raise ValueError("Output must not overwrite the PCA input")
    
    output_path.parent.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(output_path, compression="gzip")

    print(adata)
    print("Saved:", output_path)

    return 0


# 6. Command-line arguments and entry point
def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input", 
        type=Path, 
        default=INPUT_DIR / "pca.h5ad"
    )
    parser.add_argument(
        "--output", 
        type=Path, 
        default=None
    )
    parser.add_argument(
        "--n-pcs", 
        type=int, 
        default=N_PCS
    )
    parser.add_argument(
        "--n-neighbors", 
        type=int, 
        default=N_NEIGHBORS
    )
    parser.add_argument(
        "--resolution", 
        type=float, 
        default=RESOLUTION
    )
    parser.add_argument(
        "--min-dist", 
        type=float, 
        default=MIN_DIST
    )
    parser.add_argument(
        "--seed", 
        type=int, 
        default=RANDOM_SEED
    )

    return parser.parse_args()


def main():
    return run_analysis(parse_args())


if __name__ == "__main__":
    raise SystemExit(main())
