"""Import audited GSE235063 count matrices (Path B) into individual AnnData files.
Alternatively, import count matrices from Path A into individual AnnData files."""

import argparse

import anndata as ad
import pandas as pd
from scipy.io import mmread
from scipy.sparse import csr_matrix
from typing import cast

from b01_audit import (
    scRNAseq_ROOT,
    DATASET_ID,
    EXPECTED_SAMPLES,
    GENE_ID_COL,
    find_sample_files,
    validate_ids,
)


# 1. Configuration
OUTPUT_DIR = scRNAseq_ROOT / "data" / "processed" / DATASET_ID / "imported"


# 2. Load expression matrix and construct AnnData
def make_h5ad(sample_id):
    geo_id, files = find_sample_files(sample_id)

    # MTX: genes x cells; AnnData: cells x genes.
    X = csr_matrix(mmread(files["matrix"], spmatrix=True).T)
    X.eliminate_zeros()

    barcodes = pd.read_csv(
        files["barcodes"], sep="\t", header=None, dtype=str,
        keep_default_na=False, skip_blank_lines=False,
    ).iloc[:, 0]

    genes = pd.read_csv(
        files["genes"], sep="\t", header=None, dtype=str,
        keep_default_na=False, skip_blank_lines=False,
    )

    barcodes = validate_ids(barcodes, "cell barcodes")
    gene_ids = validate_ids(genes.iloc[:, GENE_ID_COL], "gene IDs")
    
    assert X.shape is not None
    if X.shape != (len(barcodes), len(genes)):
        raise ValueError("Matrix dimensions do not match barcodes and genes")

    print("\n========== MATRIX IMPORT ==========")
    print("Sample:", sample_id)
    print("GEO accession:", geo_id)
    print("Matrix path:", files["matrix"])
    print("Original MTX shape (genes x cells):", X.shape[::-1])
    print("AnnData shape (cells x genes):", X.shape)
    print("Data type:", X.dtype)
    print("Nonzero entries:", X.nnz)

    # Sample-level metadata; no published cell-type labels are imported.
    patient_id, stage = sample_id.split("_")
    obs = pd.DataFrame({
        "original_barcode": barcodes.to_numpy(),
        "sample_id": sample_id,
        "patient_id": patient_id,
        "stage": stage,
        "geo_id": geo_id,
    }, index=pd.Index(sample_id + "_" + barcodes.to_numpy(), name="cell_id"))

    # Keep the original gene-file columns without guessing their meaning.
    var = genes.copy()
    var.columns = [f"gene_file_col_{i}" for i in range(genes.shape[1])]
    var.index = pd.Index(gene_ids.to_numpy(), name="gene_id")

    adata = ad.AnnData(X=X, obs=obs, var=var)
    adata.uns["dataset_id"] = DATASET_ID
    adata.uns["source_files"] = {
        name: files[name].name for name in ("matrix", "barcodes", "genes")
    }
    adata.uns["processing_stage"] = "imported"
    adata.uns["expression_scale"] = "unnormalized_counts"

    print("\n========== ANNDATA OBJECT ==========")
    print(adata)
    print("\nCell metadata (.obs):")
    print(cast(pd.DataFrame, adata.obs).head())
    print("\nGene metadata (.var):")
    print(cast(pd.DataFrame, adata.var).head())

    return adata


# 3. Coordinate sample imports and save checkpoints
def run_analysis(args):
    samples = [args.sample] if args.sample else EXPECTED_SAMPLES
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    results = []

    for sample_id in samples:
        print(f"\n{'=' * 60}\nIMPORTING {sample_id}\n{'=' * 60}")

        adata = make_h5ad(sample_id)
        output_path = OUTPUT_DIR / f"{sample_id}_imported.h5ad"
        adata.write_h5ad(output_path, compression="gzip")

        print("\nSaved:", output_path)
        results.append({
            "sample_id": sample_id,
            "n_cells": adata.n_obs,
            "n_genes": adata.n_vars,
        })
        del adata

    summary = pd.DataFrame(results)
    print("\n========== IMPORT SUMMARY ==========")
    print(summary.to_string(index=False))
    print("Total cells:", summary["n_cells"].sum())
    print(f"Imported: {len(results)}/{len(samples)} samples")
    print("Output directory:", OUTPUT_DIR)

    return 0


# 4. Parse command-line arguments
def argpase():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--sample", choices=EXPECTED_SAMPLES,
        help="Import one sample; default: all nine",
    )
    return parser.parse_args()


# 5. Entry point
def main():
    args = argpase()
    return run_analysis(args)


if __name__ == "__main__":
    raise SystemExit(main())
