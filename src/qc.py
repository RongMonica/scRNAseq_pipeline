"""Calculate and explore QC metrics from imported AnnData files (no filtering)."""

import argparse

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc

from b01_audit import scRNAseq_ROOT, DATASET_ID, EXPECTED_SAMPLES


# 1. Configuration
DATA_DIR = scRNAseq_ROOT / "data" / "processed" / DATASET_ID
INPUT_DIR = DATA_DIR / "imported"
OUTPUT_DIR = DATA_DIR / "qc_metrics"
METADATA_DIR = scRNAseq_ROOT / "data" / "metadata" / DATASET_ID
REPORT_DIR = scRNAseq_ROOT / "reports" / "qc" / DATASET_ID
PLOTS_DIR = scRNAseq_ROOT / "plots" / "qc" / DATASET_ID

QC_METRICS = ["total_counts", "n_genes_by_counts", "pct_counts_mt", "pct_counts_ribo"]
MT_TOLERANCE = 1e-4  # Percentage points; diagnostic only.

# Published QC thresholds
MIN_COUNTS = 1000
MIN_GENES = 500
MAX_MT_PERCENT = 15.0

# Doublet detection configuration
RANDOM_SEED = 42
EXPECTED_DOUBLET_RATE = 0.05
N_PRIN_COMPS = 30

# 2. Load imported AnnData and calculate QC metrics
def load_sample(sample_id):
    input_path = INPUT_DIR / f"{sample_id}_imported.h5ad"
    adata = ad.read_h5ad(input_path)

    print("Input:", input_path)
    print(adata)
    return adata


def calculate_qc(adata):
    # var_names contain gene symbols in the current GEO dataset.
    symbols = adata.var_names.str.upper()
    adata.var["mt"] = symbols.str.startswith("MT-")
    adata.var["ribo"] = symbols.str.startswith(("RPS", "RPL"))
    adata.var["hb"] = symbols.isin([
        "HBA1", "HBA2", "HBB", "HBD",
        "HBE1", "HBG1", "HBG2", "HBM",
        "HBQ1", "HBZ",
    ])

    if not adata.var["mt"].any():
        raise ValueError("No MT- genes found; verify gene symbols before mitochondrial QC")

    sc.pp.calculate_qc_metrics(
        adata, 
        qc_vars=["mt", "ribo", "hb"], 
        percent_top=None,
        log1p=False, 
        out=False,
    )

    print("\n========== QC METRICS ==========")
    print("Mitochondrial genes:", adata.var["mt"].sum())
    print("Ribosomal-prefix genes:", adata.var["ribo"].sum())
    print("Hemoglobin genes:", adata.var["hb"].sum())
    print("\nCell QC metrics:")
    print(adata.obs[[*QC_METRICS, "pct_counts_hb"]].head())
    print("\nGene QC metrics:")
    print(adata.var[["mt", "ribo", "hb", "n_cells_by_counts", "total_counts"]].head())
    print("\nQC distribution:")
    print(
        adata.obs[[*QC_METRICS, "pct_counts_hb"]]
        .describe(percentiles=[.05, .5, .95])
        .to_string()
    )

def detect_doublets(adata):
    sc.pp.scrublet(
        adata,
        expected_doublet_rate=EXPECTED_DOUBLET_RATE,
        n_prin_comps=N_PRIN_COMPS,
        threshold=None,
        rng=RANDOM_SEED,
        out=False,
    )

    stats = {
        "n_predicted_doublets": int(
            adata.obs["predicted_doublet"].sum()
        ),
        "pct_predicted_doublets": (
            adata.obs["predicted_doublet"].mean() * 100
        ),
        "doublet_score_threshold": adata.uns["scrublet"].get(
            "threshold", np.nan
        ),
        "median_doublet_score": adata.obs["doublet_score"].median(),
        "p95_doublet_score": adata.obs["doublet_score"].quantile(.95),
        "max_doublet_score": adata.obs["doublet_score"].max(),
    }

    print("\n========== DOUBLET DETECTION ==========")
    for key, value in stats.items():
        print(f"{key}: {value}")

    return stats

# 3. Compare independently calculated mitochondrial percentages with GEO metadata
def compare_published_mt(sample_id, adata):
    geo_id = adata.obs["geo_id"].iloc[0]
    metadata_path = METADATA_DIR / f"{geo_id}_{sample_id}_processed_metadata.tsv.gz"
    metadata = pd.read_csv(
        metadata_path,
        sep="\t",
        usecols=["Cell_Barcode", "Mitochondria_percent"],
        dtype={"Cell_Barcode": str},
        index_col="Cell_Barcode",
    )

    if not metadata.index.is_unique:
        raise ValueError(f"Duplicate cell barcodes in {sample_id} metadata")

    published = pd.to_numeric(
        adata.obs["original_barcode"].map(metadata["Mitochondria_percent"]),
        errors="coerce",
    )
    calculated = adata.obs["pct_counts_mt"]
    valid = np.isfinite(published) & np.isfinite(calculated)
    difference = calculated[valid] - published[valid]
    close = difference.abs() <= MT_TOLERANCE

    comparison = pd.DataFrame({
        "calculated_pct_counts_mt": calculated,
        "published_mitochondria_percent": published,
        "difference_pp": calculated - published,
    })

    stats = {
        "mt_comparable_cells": int(valid.sum()),
        "mt_missing_or_invalid": int((~valid).sum()),
        "published_mt_min": published[valid].min(),
        "published_mt_median": published[valid].median(),
        "published_mt_max": published[valid].max(),
        "mt_median_difference_pp": difference.median(),
        "mt_mean_abs_difference_pp": difference.abs().mean(),
        "mt_max_abs_difference_pp": difference.abs().max(),
        "mt_match_rate_valid": close.mean() if valid.any() else np.nan,
    }

    print("\n========== PUBLISHED MITOCHONDRIAL QC ==========")
    print("Metadata:", metadata_path)
    print(comparison.head().to_string())
    for key, value in stats.items():
        print(f"{key}: {value}")
    print("Comparison tolerance (percentage points):", MT_TOLERANCE)
    return stats


# 4. Summarize QC metrics (descriptive thresholds only)
def summarize_qc(sample_id, adata):
    obs = adata.obs
    summary = {
        "sample_id": sample_id,
        "n_cells": adata.n_obs,
        "n_genes": adata.n_vars,
        "n_mt_genes": int(adata.var["mt"].sum()),
        "n_ribo_genes": int(adata.var["ribo"].sum()),
        "n_hb_genes": int(adata.var["hb"].sum()),
    }

    # Descriptive statistics
    for metric in [*QC_METRICS, "pct_counts_hb"]:
        values = obs[metric]
        summary[f"min_{metric}"] = values.min()
        summary[f"max_{metric}"] = values.max()
        summary[f"median_{metric}"] = values.median()
        summary[f"p05_{metric}"] = values.quantile(.05)
        summary[f"p95_{metric}"] = values.quantile(.95)

    # Mitochondrial threshold sensitivity
    for threshold in (10, 15, 20):
        summary[f"pct_cells_mt_gt_{threshold}"] = (
            (obs["pct_counts_mt"] > threshold).mean() * 100
        )

    # Validate published QC thresholds
    low_counts = obs["total_counts"] < MIN_COUNTS
    low_genes = obs["n_genes_by_counts"] < MIN_GENES
    high_mt = obs["pct_counts_mt"] > MAX_MT_PERCENT

    failed_qc = low_counts | low_genes | high_mt

    summary["n_low_counts"] = int(low_counts.sum())
    summary["n_low_genes"] = int(low_genes.sum())
    summary["n_high_mt"] = int(high_mt.sum())
    summary["n_failed_qc"] = int(failed_qc.sum())
    summary["pct_failed_qc"] = failed_qc.mean() * 100

    print("\n========== QC THRESHOLD VALIDATION ==========")
    print("Low-count cells:", summary["n_low_counts"])
    print("Low-gene cells:", summary["n_low_genes"])
    print("High-MT cells:", summary["n_high_mt"])
    print("Total failed QC:", summary["n_failed_qc"])

    return summary


# 5. Generate per-sample QC plots
def write_qc_plot(sample_id, adata, output_path):
    obs = adata.obs
    total_counts = obs["total_counts"]
    n_genes = obs["n_genes_by_counts"]
    pct_mt = obs["pct_counts_mt"]
    pct_ribo = obs["pct_counts_ribo"]

    fig, axes = plt.subplots(2, 3, figsize=(15, 9))
    histograms = [
        (axes[0, 0], total_counts, "Count depth", "Total counts"),

        (axes[0, 1], n_genes, "Detected genes", "Number of genes"),

        (axes[0, 2], pct_mt, "Mitochondrial fraction", "Mitochondrial counts (%)"),

        (axes[1, 0], pct_ribo, "Ribosomal fraction", "Ribosomal counts (%)"),
    ]

    for ax, values, title, xlabel in histograms:
        ax.hist(values, bins=80, color="#9ecae1", edgecolor="none")
        ax.set(title=title, xlabel=xlabel, ylabel="Cells")

    ranked_counts = np.sort(total_counts.to_numpy())[::-1]
    axes[1, 1].plot(
        np.arange(1, len(ranked_counts) + 1), 
        ranked_counts
    )
    axes[1, 1].set_yscale("log")
    axes[1, 1].set(
        title="Retained-cell count rank", 
        xlabel="Cell rank", 
        ylabel="Total counts"
    )

    scatter = axes[1, 2].scatter(
        total_counts, 
        n_genes, 
        c=pct_mt, 
        s=2, 
        cmap="viridis", 
        alpha=0.5,
    )
    axes[1, 2].set(
        title="Genes vs count depth", 
        xlabel="Total counts", 
        ylabel="Number of genes"
    )
    fig.colorbar(
        scatter, 
        ax=axes[1, 2], 
        label="Mitochondrial counts (%)"
    )

    fig.suptitle(f"{sample_id} — Imported matrix QC")
    fig.tight_layout()
    fig.savefig(
        output_path,
          dpi=300, 
          bbox_inches="tight"
    )
    plt.close(fig)

def write_hb_qc_plot(sample_id, adata, output_path):
    obs = adata.obs

    fig, axes = plt.subplots(1, 2, figsize=(12, 5))

    # Hemoglobin fraction distribution
    axes[0].hist(
        obs["pct_counts_hb"],
        bins=80,
        color="#9ecae1",
        edgecolor="none",
    )
    axes[0].set(
        title="Hemoglobin fraction",
        xlabel="Hemoglobin counts (%)",
        ylabel="Cells",
    )

    # Transcriptome complexity colored by hemoglobin fraction
    scatter = axes[1].scatter(
        obs["total_counts"],
        obs["n_genes_by_counts"],
        c=obs["pct_counts_hb"],
        s=3,
        cmap="viridis",
        alpha=0.6,
        vmin=0,
        vmax=100,
    )

    axes[1].set(
        title="Genes vs count depth",
        xlabel="Total counts",
        ylabel="Number of genes",
    )

    fig.colorbar(
        scatter,
        ax=axes[1],
        label="Hemoglobin counts (%)",
    )

    fig.suptitle(f"{sample_id} — Hemoglobin QC")
    fig.tight_layout()
    fig.savefig(output_path, dpi=300, bbox_inches="tight")
    plt.close(fig)

def write_doublet_plot(adata, output_path):
    sc.pl.scrublet_score_distribution(
        adata,
        show=False,
    )

    plt.savefig(
        output_path,
        dpi=300,
        bbox_inches="tight",
    )

    plt.close()

# 6. Compare QC distributions across samples
def write_combined_qc_plot(cell_metrics, output_path):
    fig, axes = plt.subplots(2, 2, figsize=(14, 9))
    samples = cell_metrics["sample_id"].unique()

    for ax, metric in zip(axes.flat, QC_METRICS):
        groups = [
            cell_metrics.loc[cell_metrics["sample_id"] == s, metric] for s in samples
        ]
            
        ax.boxplot(groups, showfliers=False)
        ax.set_xticks(
            range(1, len(samples) + 1), 
            samples, 
            rotation=45, 
            ha="right"
        )
        ax.tick_params(axis="both", labelsize=14)
        ax.set_title(metric, fontsize=18)
        if metric.startswith("pct_"):
            ax.set_ylabel("Percent (%)", fontsize=16)

    fig.suptitle("QC distributions across samples", fontsize=20)
    fig.tight_layout()
    fig.savefig(
        output_path, 
        dpi=300, 
        bbox_inches="tight"
    )
    plt.close(fig)


# 7. Coordinate QC exploration
def run_analysis(args):
    samples = [args.sample] if args.sample else EXPECTED_SAMPLES
    for directory in (OUTPUT_DIR, REPORT_DIR, PLOTS_DIR):
        directory.mkdir(parents=True, exist_ok=True)

    results = []
    cell_metrics = []

    for sample_id in samples:
        print(f"\n{'=' * 60}\nQC: {sample_id}\n{'=' * 60}")

        adata = load_sample(sample_id)
        calculate_qc(adata)

        result = summarize_qc(sample_id, adata)

        # Compare with published metadata
        if not args.skip_published_metadata:
            result.update(compare_published_mt(sample_id, adata))

        # Optional doublet detection    
        if args.detect_doublets:
            result.update(detect_doublets(adata))

        # Preserve counts and all cells/genes. Only add QC annotations.
        adata.uns["processing_stage"] = "qc_metrics"
        output_path = OUTPUT_DIR / f"{sample_id}_qc_metrics.h5ad"

        adata.write_h5ad(output_path, compression="gzip")

        # Generate QC plots
        write_qc_plot(
            sample_id, 
            adata, 
            PLOTS_DIR / f"{sample_id}_qc.png"
        )
        write_hb_qc_plot(
            sample_id, adata, 
            PLOTS_DIR / f"{sample_id}_hb_qc.png"
        )
        if args.detect_doublets:
            write_doublet_plot(
                adata,
                PLOTS_DIR / f"{sample_id}_doublet_scores.png",
            )

        # Collect results
        results.append(result)
        cell_metrics.append(adata.obs[["sample_id", *QC_METRICS]].copy())

        print("\nSaved:", output_path)
        print("Cells and genes retained:", adata.shape)
        del adata

    suffix = f"_{args.sample}" if args.sample else ""
    summary = pd.DataFrame(results)
    summary_path = REPORT_DIR / f"qc_summary{suffix}.tsv"
    summary.to_csv(summary_path, sep="\t", index=False)

    if len(samples) > 1:
        write_combined_qc_plot(pd.concat(cell_metrics), PLOTS_DIR / "combined_qc.png")

    print("\n========== QC SUMMARY ==========")
    print(summary[["sample_id", "n_cells", "n_genes", *[f"median_{m}" for m in QC_METRICS]]].to_string(index=False))
    print("Total cells retained:", summary["n_cells"].sum())
    print("Summary:", summary_path)
    print("QC plots:", PLOTS_DIR)
    print("No QC filtering applied.")

    return 0


# 8. Command-line arguments and entry point
def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--sample", 
        choices=EXPECTED_SAMPLES, 
        help="Process one sample; " \
        "default: all nine"
    )
    parser.add_argument(
        "--skip-published-metadata", 
        action="store_true", 
        help="Skip GEO mitochondrial comparison"
    )
    parser.add_argument(
        "--detect-doublets",
        action="store_true",
        help="Run per-sample Scrublet doublet detection",
    )
    return parser.parse_args()


def main():
    args = parse_args()
    return run_analysis(args)


if __name__ == "__main__":
    raise SystemExit(main())
