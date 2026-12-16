"""Rank cluster-enriched genes using all log-normalized genes and save results."""

import argparse
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc

from b01_audit import scRNAseq_ROOT, DATASET_ID, EXPECTED_SAMPLES


# 1. Configuration
DATA_DIR = scRNAseq_ROOT / "data" / "processed" / DATASET_ID
INPUT_DIR = DATA_DIR / "clustering"
OUTPUT_DIR = DATA_DIR / "marker_genes"
GROUPBY = "leiden"
RESULT_KEY = "rank_genes_groups"
METHOD = "wilcoxon"


# 2. Load and validate the clustering checkpoint
def load_clustering(input_path):
    adata = ad.read_h5ad(input_path)

    if adata.uns.get("processing_stage") != "clustering":
        raise ValueError("Expected clustering AnnData")
    if adata.uns.get("expression_scale") != "log1p_normalized_counts":
        raise ValueError("Expected log-normalized expression in .X")
    if adata.X is None or "counts" not in adata.layers:
        raise ValueError("Missing expression or preserved counts")

    if not adata.obs_names.is_unique or not adata.var_names.is_unique:
        raise ValueError("Duplicate cell or gene IDs")
    if not {GROUPBY, "sample_id", "patient_id", "stage"}.issubset(adata.obs.columns):
        raise ValueError("Missing clustering or sample metadata")

    metadata = adata.obs[[GROUPBY, "sample_id", "patient_id", "stage"]]
    if (
        metadata.isna().any().any()
        or set(metadata["sample_id"].unique()) != set(EXPECTED_SAMPLES)
    ):
        raise ValueError("Unexpected sample IDs or missing metadata")

    if not {"X_pca", "X_umap"}.issubset(adata.obsm):
        raise ValueError("Missing PCA or UMAP coordinates")
    if "clustering_run" not in adata.uns or "log1p" not in adata.uns:
        raise ValueError("Missing clustering or normalization provenance")
    if RESULT_KEY in adata.uns:
        raise ValueError("Input already contains marker results")

    adata.obs[GROUPBY] = (
        adata.obs[GROUPBY].astype("category").cat.remove_unused_categories()
    )
    sizes = adata.obs[GROUPBY].value_counts()
    if len(sizes) < 2 or (sizes < 2).any():
        raise ValueError("Need at least two clusters with at least two cells each")
    if int(adata.uns["clustering_run"]["n_clusters"]) != len(sizes):
        raise ValueError("Cluster count differs from recorded provenance")

    print("Input:", input_path)
    print(adata)
    print(f"Ranking all {adata.n_vars:,} genes in {len(sizes)} clusters")

    return adata


# 3. Rank genes in each cluster against all other cells
def rank_markers(adata):
    sc.tl.rank_genes_groups(
        adata,
        groupby=GROUPBY,
        groups="all",
        reference="rest",
        method=METHOD,
        use_raw=False,
        n_genes=adata.n_vars,
        rankby_abs=False,
        pts=True,
        tie_correct=True,
        corr_method="benjamini-hochberg",
        key_added=RESULT_KEY,
    )


# 4. Convert Scanpy results to a long-format table
def collect_markers(adata):
    table = sc.get.rank_genes_groups_df(adata, group=None, key=RESULT_KEY)
    table = table.rename(columns={
        "group": "cluster",
        "names": "gene",
        "pct_nz_group": "fraction_in_cluster",
        "pct_nz_reference": "fraction_in_rest",
    })

    required = {
        "cluster", "gene", "scores", "logfoldchanges",
        "pvals", "pvals_adj", "fraction_in_cluster", "fraction_in_rest",
    }
    if not required.issubset(table.columns):
        raise ValueError(f"Missing marker columns: {required - set(table.columns)}")

    sizes = adata.obs[GROUPBY].value_counts()
    table["cluster"] = table["cluster"].astype(str)
    expected = len(sizes) * adata.n_vars
    if len(table) != expected or table.duplicated(["cluster", "gene"]).any():
        raise ValueError("Unexpected number of unique cluster-gene comparisons")

    for cluster, rows in table.groupby("cluster", sort=False):
        if len(rows) != adata.n_vars or set(rows["gene"]) != set(adata.var_names):
            raise ValueError(f"Incomplete gene results in cluster {cluster}")

    table["rank"] = table.groupby("cluster", sort=False).cumcount() + 1
    table["n_cells"] = table["cluster"].map(sizes.astype(int).rename(index=str))
    table["fraction_difference"] = (
        table["fraction_in_cluster"] - table["fraction_in_rest"]
    )

    columns = [
        "cluster", "rank", "gene", "n_cells",
        "scores", "logfoldchanges", "pvals", "pvals_adj",
        "fraction_in_cluster", "fraction_in_rest", "fraction_difference",
    ]

    return table[columns]


# 5. Determine output paths
def get_output_path(args):
    if args.output is not None:
        output = args.output
    else:
        suffix = args.input.stem.removeprefix("clustering")
        if suffix and not suffix.startswith("_"):
            suffix = "_" + suffix
        output = OUTPUT_DIR / f"marker_genes{suffix}.h5ad"

    if output.suffix != ".h5ad":
        raise ValueError("Output must have .h5ad extension")
    if output.resolve() == args.input.resolve():
        raise ValueError("Output must not overwrite the clustering input")
    
    return output


# 6. Record provenance and save results
def save_results(adata, markers, args, output_path):
    table_path = output_path.with_name(f"{output_path.stem}_all.tsv.gz")

    adata.uns["processing_stage"] = "marker_genes"
    adata.uns["marker_genes_run"] = {
        "source_clustering_file": str(args.input),
        "groupby": GROUPBY,
        "method": METHOD,
        "reference": "rest",
        "use_raw": False,
        "expression_source": "X",
        "n_genes_tested": int(adata.n_vars),
        "n_clusters": int(adata.obs[GROUPBY].nunique()),
        "tie_correct": True,
        "correction": "benjamini-hochberg",
        "marker_table": table_path.name,
        "scanpy_version": sc.__version__,
    }

    output_path.parent.mkdir(parents=True, exist_ok=True)
    markers.to_csv(table_path, sep="\t", index=False, compression="gzip")
    adata.write_h5ad(output_path, compression="gzip")

    print("Saved:", output_path)
    print("Saved:", table_path)
    print(f"Cluster-gene comparisons: {len(markers):,}")
    print(
        markers.loc[
            markers["rank"] <= 3,
            ["cluster", "gene", "scores", "logfoldchanges"],
        ].to_string(index=False)
    )


# 7. Coordinate analysis
def run_analysis(args):
    print(f"\n{'=' * 60}\nMARKER GENE IDENTIFICATION\n{'=' * 60}")
    output_path = get_output_path(args)
    adata = load_clustering(args.input)

    rank_markers(adata)
    markers = collect_markers(adata)

    save_results(adata, markers, args, output_path)
    
    return 0


# 8. Command-line arguments and entry point
def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=INPUT_DIR / "clustering.h5ad")
    parser.add_argument("--output", type=Path, default=None)
    return parser.parse_args()


def main():
    return run_analysis(parse_args())


if __name__ == "__main__":
    raise SystemExit(main())
