"""Audit GSE235063 count matrices before AnnData construction."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy.sparse import csr_matrix


# 1. Configuration
scRNAseq_ROOT = Path(__file__).resolve().parents[1]
DATASET_ID = "GSE235063"
RAW_DIR = scRNAseq_ROOT / "data" / "raw" / DATASET_ID
METADATA_DIR = scRNAseq_ROOT / "data" / "metadata" / DATASET_ID
REPORT_DIR = scRNAseq_ROOT / "reports" / "audit"

EXPECTED_SAMPLES = [
    f"AML{patient}_{stage}"
    for patient in (6, 11, 16)
    for stage in ("DX", "REM", "REL")
]

# First column of the gene TSV (confirm against the downloaded files).
GENE_ID_COL = 0

QC_METRICS = {
    "Counts": "calculated_counts",
    "Features": "calculated_features",
    "nCount_RNA": "calculated_counts",
    "nFeature_RNA": "calculated_features",
}

ISSUE_COLUMNS = [
    "sample_id",
    "Cell_Barcode",
    "metric",
    "calculated",
    "published",
    "issue",
]


# 2. Find input files
def find_sample_files(sample_id):
    sample_dir = RAW_DIR / sample_id
    suffix = f"_{sample_id}_processed_matrix.mtx.gz"
    matches = list(sample_dir.glob(f"GSM*{suffix}"))

    if len(matches) != 1:
        raise ValueError(f"Expected one matrix in {sample_dir}; found {len(matches)}")

    matrix_path = matches[0]
    geo_id = matrix_path.name.removesuffix(suffix)
    prefix = f"{geo_id}_{sample_id}_processed"

    files = {
        "matrix": matrix_path,
        "barcodes": sample_dir / f"{prefix}_barcodes.tsv.gz",
        "genes": sample_dir / f"{prefix}_genes.tsv.gz",
        "metadata": METADATA_DIR / f"{prefix}_metadata.tsv.gz",
    }
    return geo_id, files


# 3. Validate cell and gene identifiers
def validate_ids(values, label):
    values = values.str.strip()
    if values.isna().any() or values.eq("").any() or values.duplicated().any():
        raise ValueError(f"Missing, blank or duplicate {label}")
    return values


# 4. Compare calculated QC metrics with published metadata
def compare_metadata(calculated, metadata, result, issues):
    sample_id = result["sample_id"]
    matrix_only = calculated.index.difference(metadata.index)
    metadata_only = metadata.index.difference(calculated.index)

    result.update(
        metadata_cells=len(metadata),
        matrix_only_barcodes=len(matrix_only),
        metadata_only_barcodes=len(metadata_only),
        barcode_match_rate=1 - len(matrix_only) / len(calculated),
        identical_barcode_order=calculated.index.equals(metadata.index),
    )

    print("\n========== BARCODE AUDIT ==========")
    print("Matrix barcodes:", len(calculated))
    print("Metadata barcodes:", len(metadata))
    print("Matched barcodes:", len(calculated) - len(matrix_only))
    print("Matrix-only barcodes:", len(matrix_only))
    print("Metadata-only barcodes:", len(metadata_only))
    print(f"Matrix barcode match rate: {result['barcode_match_rate']:.2%}")
    print("Identical barcode order:", result["identical_barcode_order"])

    if len(matrix_only):
        print("Example matrix-only barcodes:", matrix_only[:5].tolist())
    if len(metadata_only):
        print("Example metadata-only barcodes:", metadata_only[:5].tolist())

    errors = []
    if len(matrix_only) or len(metadata_only):
        errors.append("Matrix and metadata barcode sets differ")

    for barcode in matrix_only:
        issues.append([sample_id, barcode, "barcode", "", "", "matrix_only"])
    for barcode in metadata_only:
        issues.append([sample_id, barcode, "barcode", "", "", "metadata_only"])

    # Align by barcode; retain all matrix cells.
    comparison = calculated.join(metadata[list(QC_METRICS)], how="left")
    matched = comparison.index.isin(metadata.index)

    print("\n========== ALIGNED METADATA ==========")
    print(comparison.head())
    print("\n========== QC METRIC COMPARISON ==========")

    for published_col, calculated_col in QC_METRICS.items():
        published = pd.to_numeric(comparison[published_col], errors="coerce")
        observed = comparison[calculated_col]
        equal = observed.eq(published).fillna(False)

        # Diagnostics only: compare finite values from matched cells.
        valid = matched & np.isfinite(published) & np.isfinite(observed)
        difference = observed[valid] - published[valid]
        mismatched = valid & ~equal

        print(f"\n--- {calculated_col} vs {published_col} ---")
        print("Comparable cells:", valid.sum())
        print("Missing/invalid values (matched barcodes):", (matched & ~valid).sum())
        print("Unmatched matrix barcodes:", (~matched).sum())
        print("Exact matches:", equal.sum())
        print("Mismatched cells (valid values):", mismatched.sum())
        print(f"Exact match rate (all matrix cells): {equal.mean():.2%}")

        print("Mean absolute difference:", difference.abs().mean())
        print("Median absolute difference:", difference.abs().median())
        print("Maximum absolute difference:", difference.abs().max())

        correlation = (
            observed[valid].corr(published[valid])
            if (
                valid.sum() > 1
                and observed[valid].nunique() > 1
                and published[valid].nunique() > 1
            )
            else np.nan
        )
        print("Pearson correlation:", correlation)

        if (matched & ~equal).any():
            print("Example mismatched or invalid cells:")
            print(
                comparison.loc[matched & ~equal, [calculated_col, published_col]].head(10)
            )

        # Unmatched cells and invalid values count against the match rate.
        result[f"{published_col}_match_rate"] = float(equal.mean())
        if not equal.all():
            errors.append(f"{published_col} does not match for all cells")

        # Missing barcodes were already logged above.
        for barcode in comparison.index[matched & ~equal]:
            issues.append(
                [
                    sample_id,
                    barcode,
                    published_col,
                    observed.loc[barcode],
                    comparison.loc[barcode, published_col],
                    "value_mismatch",
                ]
            )

    return errors


# 5. Audit one sample
def audit_sample(sample_id, result, issues):
    geo_id, files = find_sample_files(sample_id)
    result["geo_id"] = geo_id

    # MTX orientation: genes x cells.
    X = csr_matrix(mmread(files["matrix"], spmatrix=True))
    X.eliminate_zeros()
    values = X.data

    assert X.shape is not None
    if min(X.shape) == 0 or X.nnz == 0:
        raise ValueError("Empty expression matrix")
    if np.iscomplexobj(values) or not np.isfinite(values).all():
        raise ValueError("Matrix contains complex or non-finite values")

    non_integer_fraction = (
        0.0 if np.issubdtype(values.dtype, np.integer)
        else float(np.mean(values != np.round(values)))
    )
    negative_values = int(np.count_nonzero(values < 0))

    assert X.shape is not None
    result.update(
        n_genes=X.shape[0],
        n_cells=X.shape[1],
        dtype=str(X.dtype),
        nnz=X.nnz,
        matrix_density=X.nnz / (X.shape[0] * X.shape[1]),
        non_integer_fraction=non_integer_fraction,
        negative_values=negative_values,
        min_nonzero=values.min(),
        max_nonzero=values.max(),
    )

    print("\n========== MATRIX AUDIT ==========")
    print("Sample:", sample_id)
    print("GEO ID:", geo_id)
    print("Matrix shape:", X.shape)
    print("Data type:", X.dtype)
    print("Minimum:", result["min_nonzero"])
    print("Maximum:", result["max_nonzero"])
    print("Non-integer fraction:", non_integer_fraction)
    print("Negative values:", negative_values)
    print("Nonzero entries:", X.nnz)
    print("Matrix density:", result["matrix_density"])

    if non_integer_fraction or negative_values:
        raise ValueError("Expected nonnegative integer counts")

    # Calculate independent per-cell QC metrics.
    counts_per_cell = np.asarray(X.sum(axis=0)).ravel()
    genes_per_cell = X.getnnz(axis=0)

    result.update(
        min_umi=counts_per_cell.min(),
        median_umi=np.median(counts_per_cell),
        max_umi=counts_per_cell.max(),
        min_features=genes_per_cell.min(),
        median_features=np.median(genes_per_cell),
        max_features=genes_per_cell.max(),
        empty_cells=int(np.count_nonzero(counts_per_cell == 0)),
    )

    print("\nUMI counts per cell:")
    print("Minimum:", result["min_umi"])
    print("Median:", result["median_umi"])
    print("Maximum:", result["max_umi"])

    print("\nDetected genes per cell:")
    print("Minimum:", result["min_features"])
    print("Median:", result["median_features"])
    print("Maximum:", result["max_features"])
    print("\nEmpty cells:", result["empty_cells"])

    # Verify dimensions and identifiers.
    barcodes = pd.read_csv(
        files["barcodes"],
        sep="\t",
        header=None,
        dtype=str,
        keep_default_na=False,
        skip_blank_lines=False,
    ).iloc[:, 0]
    genes = pd.read_csv(
        files["genes"],
        sep="\t",
        header=None,
        dtype=str,
        keep_default_na=False,
        skip_blank_lines=False,
    )

    print("\n========== DIMENSION AUDIT ==========")
    assert X.shape is not None
    print("Matrix rows:", X.shape[0])
    print("Matrix columns:", X.shape[1])
    print("Number of genes:", len(genes))
    print("Number of barcodes:", len(barcodes))

    if X.shape != (len(genes), len(barcodes)):
        raise ValueError("Matrix dimensions do not match genes and barcodes")

    barcodes = validate_ids(barcodes, "matrix barcodes")
    gene_ids = pd.Index(validate_ids(genes.iloc[:, GENE_ID_COL], "gene IDs"))

    print("Dimension and identifier checks: PASS")

    calculated = pd.DataFrame({
        "Cell_Barcode": barcodes.to_numpy(),
        "calculated_counts": counts_per_cell,
        "calculated_features": genes_per_cell,
    }).set_index("Cell_Barcode")

    print("\nCalculated metadata:")
    print(calculated.head())

    # Read the full metadata for its original shape and column names.
    # Only QC columns and identifiers are used for the audit.
    metadata = pd.read_csv(
        files["metadata"],
        sep="\t",
        low_memory=False,
        dtype={"Cell_Barcode": str},
    )

    print("\n========== PUBLISHED METADATA ==========")
    print("Metadata path:", files["metadata"])
    print("Metadata shape:", metadata.shape)
    print("Metadata columns:", metadata.columns.tolist())

    print("Published GEO IDs:", metadata["GEO_ID"].unique())

    print("Published library IDs:", metadata["Library_ID"].unique())

    # Verify sample identity using Library_ID.
    if not metadata["Library_ID"].eq(sample_id).all():
        raise ValueError(
            "Published Library_ID does not match sample ID"
        )

    # Retain only the columns required for the audit.
    metadata = metadata[
        ["Cell_Barcode", *QC_METRICS]
    ].copy()

    metadata["Cell_Barcode"] = validate_ids(
        metadata["Cell_Barcode"],
        "metadata barcodes"
    )

    metadata = metadata.set_index("Cell_Barcode")

    errors = compare_metadata(calculated, metadata, result, issues)
    if result["empty_cells"]:
        errors.append("Zero-count cells in processed matrix")

    result["errors"] = "; ".join(errors)
    result["status"] = "FAIL" if errors else "PASS"
    return gene_ids


# 6. Compare gene axes across samples
def compare_genes(reference_ids, gene_ids, result, issues):
    missing = reference_ids.difference(gene_ids)
    extra = gene_ids.difference(reference_ids)
    result.update(
        same_gene_set=not (len(missing) or len(extra)),
        same_gene_order=reference_ids.equals(gene_ids),
        genes_missing_vs_reference=len(missing),
        genes_extra_vs_reference=len(extra),
    )
    print("\n========== GENE CONSISTENCY ==========")
    print("Reference sample:", result["gene_reference"])
    print("Same gene set:", result["same_gene_set"])
    print("Same gene order:", result["same_gene_order"])
    print("Missing genes:", len(missing))
    print("Extra genes:", len(extra))
    if not result["same_gene_order"]:
        result["warnings"] = "Gene set or order differs; align by gene ID before concatenation"

    for gene in missing:
        issues.append([result["sample_id"], "", "gene_id", "", gene, "gene_missing_vs_reference"])
    for gene in extra:
        issues.append([result["sample_id"], "", "gene_id", gene, "", "gene_extra_vs_reference"])


# 7. Coordinate the analysis
def run_analysis(args):
    samples = [args.sample] if args.sample else EXPECTED_SAMPLES
    results = []
    issues = []
    reference_ids = None
    reference_sample = None

    for sample_id in samples:
        print(f"\n{'=' * 60}\nAUDITING {sample_id}\n{'=' * 60}")
        result = {
            "sample_id": sample_id,
            "geo_id": "",
            "status": "FAIL",
            "errors": "",
            "warnings": "",
        }

        try:
            gene_ids = audit_sample(sample_id, result, issues)

            if reference_ids is None and result["status"] == "PASS":
                reference_ids = gene_ids
                reference_sample = sample_id

            if reference_ids is not None:
                result["gene_reference"] = reference_sample
                compare_genes(reference_ids, gene_ids, result, issues)
        except Exception as exc:
            result["status"] = "FAIL"
            result["errors"] = f"{type(exc).__name__}: {exc}"

        results.append(result)
        print("\n========== SAMPLE AUDIT COMPLETE ==========")
        print(f"{sample_id}: {result['status']} {result['errors']} {result['warnings']}")

    REPORT_DIR.mkdir(parents=True, exist_ok=True)
    suffix = f"_{args.sample}" if args.sample else ""
    summary = pd.DataFrame(results)
    summary_path = REPORT_DIR / f"sample_audit_summary{suffix}.csv"
    mismatch_path = REPORT_DIR / f"metadata_mismatches{suffix}.csv"

    summary.to_csv(summary_path, index=False)
    pd.DataFrame(issues, columns=ISSUE_COLUMNS).to_csv(mismatch_path, index=False)

    print("\n========== AUDIT SUMMARY ==========")
    print(
        summary.reindex(
            columns=[
                "sample_id",
                "status",
                "n_cells",
                "n_genes",
                "barcode_match_rate",
                "same_gene_set",
                "same_gene_order",
            ]
        ).to_string(index=False)
    )

    passed = int(summary["status"].eq("PASS").sum())
    print(f"\nPassed: {passed}/{len(samples)}")
    print("Summary:", summary_path)
    print("Mismatches:", mismatch_path)
    return 0 if passed == len(samples) else 1


# 8. Parse command-line arguments
def argpase():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--sample",
        choices=EXPECTED_SAMPLES,
        help="Audit one sample; default: all nine",
    )
    return parser.parse_args()


# 9. Entry point
def main():
    args = argpase()
    return run_analysis(args)


if __name__ == "__main__":
    raise SystemExit(main())
