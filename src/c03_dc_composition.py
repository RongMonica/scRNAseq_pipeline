"""Summarize published DC annotations by sample and disease stage."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from b01_audit import scRNAseq_ROOT


REPORT_DIR = scRNAseq_ROOT / "reports" / "dc_full_cohort"
TABLE_DIR = REPORT_DIR / "tables"
FIGURE_DIR = scRNAseq_ROOT / "plots" / "dc_full_cohort"
STAGES = ["DX", "REM", "REL"]
DC_TYPES = ["cDC", "pDC"]
# Operational definition: annotated DCs and monocytes, not progenitors.
MYELOID_TYPES = DC_TYPES + ["Monocytes", "CD16.Monocytes"]


STAGE_COLORS = ["#526D82", "#16867D", "#B65D50"]
FIGURE_STYLE = {
    "font.size": 13,
    "legend.fontsize": 13,
    "figure.titlesize": 18,
    "axes.titlesize": 15,
    "axes.labelsize": 15,
    "xtick.labelsize": 13,
    "ytick.labelsize": 13,
}


@plt.rc_context(FIGURE_STYLE)
def plot_stage_distributions(data, metrics, titles, ylabel, figure_dir, filename, title):
    """One point per sample; black horizontal line marks the stage median."""
    fig, axes = plt.subplots(1, len(metrics), figsize=(4.2 * len(metrics), 4.8),
                             squeeze=False, layout="constrained")
    for ax, metric, panel_title in zip(axes[0], metrics, titles):
        labels = []
        for i, (stage, color) in enumerate(zip(STAGES, STAGE_COLORS)):
            values = data.loc[data.stage.eq(stage), metric].dropna().sort_values()
            n = len(values)
            labels.append(f"{stage}\n(n={n})")
            if not n:
                continue
            jitter = np.random.default_rng(42 + i).uniform(-0.13, 0.13, n)
            ax.scatter(i + jitter, values, color=color, s=28, alpha=0.75,
                       edgecolors="none", zorder=2)
            ax.hlines(values.median(), i - 0.23, i + 0.23, color="black",
                      linewidth=2.2, zorder=3)
        ax.set_xticks(range(len(STAGES)), labels)
        ax.set_xlim(-0.45, len(STAGES) - 0.55)
        ax.set_ylim(bottom=0)
        ax.set_title(panel_title)
        ax.set_ylabel(ylabel)
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", alpha=0.18)
    fig.suptitle(title + "\nPoints: samples; bars: stage medians")
    fig.savefig(figure_dir / filename, dpi=300, bbox_inches="tight")
    plt.close(fig)


@plt.rc_context(FIGURE_STYLE)
def plot_paired_trajectories(data, figure_dir, filename, tissue):
    """Each panel contains only patients with both stages of that comparison."""
    metric = "dc_pct_normal"
    # If a patient has multiple samples at a stage, do not silently pool them.
    if data.duplicated(["patient_id", "stage"]).any():
        print(f"WARNING: repeated patient-stage samples in {tissue}; skipping paired plot")
        return
    wide = data.pivot(index="patient_id", columns="stage", values=metric).reindex(columns=STAGES)
    pairs = [("DX", "REM"), ("REM", "REL"), ("DX", "REL")]
    fig, axes = plt.subplots(1, 3, figsize=(12, 4.8), sharey=True, layout="constrained")
    for ax, (first, second) in zip(axes, pairs):
        paired = wide[[first, second]].dropna()
        for a, b in paired.itertuples(index=False, name=None):
            color = "#16867D" if b > a else "#B65D50" if b < a else "#999999"
            ax.plot([0, 1], [a, b], color=color, marker="o", markersize=3,
                    linewidth=1, alpha=0.55)
        if len(paired):
            change = (paired[second] - paired[first]).median()
            subtitle = f"n={len(paired)}; median change {change:+.2f} pp"
        else:
            subtitle = "No evaluable pairs"
        ax.set_title(f"{first} to {second}\n{subtitle}")
        ax.set_xticks([0, 1], [first, second])
        ax.set_xlim(-0.25, 1.25)
        ax.set_ylim(bottom=0)
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", alpha=0.18)
    axes[0].set_ylabel("Nonmalignant DCs /\nnonmalignant cells (%)")
    fig.suptitle(
        f"{tissue}: matched patient comparisons\n"
        "Each line: one patient; teal: increase; red: decrease; gray: unchanged"
    )
    fig.savefig(figure_dir / filename, dpi=300, bbox_inches="tight")
    plt.close(fig)


def plot_results(summary, figure_dir):
    """Produce descriptive figures separately for marrow and blood."""
    figure_dir = Path(figure_dir)
    figure_dir.mkdir(parents=True, exist_ok=True)
    valid = summary.loc[summary.stage.isin(STAGES)]
    for origin, data in valid.groupby("biopsy_origin"):
        tissue = {"Marrow": "Bone marrow", "Blood": "Peripheral blood"}.get(origin, origin)
        prefix = origin.lower().replace(" ", "_")
        plot_stage_distributions(
            data, ["dc_pct_total", "dc_pct_normal", "dc_pct_normal_myeloid"],
            ["Among all cells", "Among nonmalignant cells", "Among nonmalignant\nDCs + monocytes"],
            "Nonmalignant DC frequency (%)", figure_dir,
            f"{prefix}_01_dc_abundance.png", f"{tissue}: DC abundance",
        )
        plot_stage_distributions(
            data, ["cDC_pct_normal", "pDC_pct_normal"], ["cDC", "pDC"],
            "Percentage of nonmalignant cells (%)", figure_dir,
            f"{prefix}_02_dc_subsets.png", f"{tissue}: nonmalignant DC subsets",
        )
        plot_paired_trajectories(data, figure_dir, f"{prefix}_03_dc_paired.png", tissue)
        plot_stage_distributions(
            data, ["dc_pct_total", "all_dc_pct_total", "dc_malignant_pct"],
            ["Nonmalignant DCs /\nall cells", "All DC annotations /\nall cells", "Malignant /\nall DC annotations"],
            "Percentage (%)", figure_dir, f"{prefix}_04_dc_malignancy.png",
            f"{tissue}: sensitivity to published malignancy labels",
        )


def run_analysis(table_dir=TABLE_DIR, figure_dir=FIGURE_DIR):
    table_dir = Path(table_dir)
    samples = pd.read_csv(table_dir / "metadata_audit.csv")
    counts = pd.read_csv(table_dir / "sample_annotation_counts.csv")

    # One row per sample; absent cell-type/status combinations are zero.
    wide = counts.pivot_table(
        index="library_id",
        columns=["Classified_Celltype", "Malignant"],
        values="n_cells",
        aggfunc="sum",
        fill_value=0,
    ).reindex(samples.library_id, fill_value=0)

    summary = samples.set_index("library_id").copy()
    normal = wide.xs("Normal", axis=1, level="Malignant")
    malignant = wide.xs("Malignant", axis=1, level="Malignant")

    summary["n_normal"] = normal.sum(axis=1)
    summary["n_malignant"] = malignant.sum(axis=1)
    if not wide.sum(axis=1).eq(summary.n_cells).all():
        raise ValueError("Sample cell counts do not reconcile.")

    summary["n_normal_myeloid"] = normal[MYELOID_TYPES].sum(axis=1)
    for cell_type in DC_TYPES:
        summary[f"n_{cell_type}_normal"] = normal[cell_type]
        summary[f"n_{cell_type}_malignant"] = malignant[cell_type]

    summary["n_dc_normal"] = normal[DC_TYPES].sum(axis=1)
    summary["n_dc_malignant"] = malignant[DC_TYPES].sum(axis=1)
    summary["n_dc_all"] = summary.n_dc_normal + summary.n_dc_malignant

    # An undefined percentage (zero denominator) remains NaN.
    denominators = {
        "total": summary.n_cells,
        "normal": summary.n_normal,
        "normal_myeloid": summary.n_normal_myeloid,
    }
    for label, denominator in denominators.items():
        denominator = denominator.where(denominator > 0)
        summary[f"dc_pct_{label}"] = 100 * summary.n_dc_normal / denominator
        for cell_type in DC_TYPES:
            summary[f"{cell_type}_pct_{label}"] = (
                100 * summary[f"n_{cell_type}_normal"] / denominator
            )

    for cell_type in DC_TYPES:
        summary[f"{cell_type}_pct_dc"] = (
            100 * summary[f"n_{cell_type}_normal"]
            / summary.n_dc_normal.where(summary.n_dc_normal > 0)
        )

    summary["all_dc_pct_total"] = 100 * summary.n_dc_all / summary.n_cells
    summary["dc_malignant_pct"] = (
        100 * summary.n_dc_malignant
        / summary.n_dc_all.where(summary.n_dc_all > 0)
    )
    summary["malignant_pct_total"] = 100 * summary.n_malignant / summary.n_cells

    # Retain all samples in the sample summary, but omit unresolved stages
    # from stage summaries. Keep marrow and blood separate.
    summary = summary.reset_index()
    valid = summary.loc[summary.stage.isin(STAGES)]
    metrics = [
        "dc_pct_total", "dc_pct_normal", "dc_pct_normal_myeloid",
        "cDC_pct_normal", "pDC_pct_normal", "cDC_pct_dc", "pDC_pct_dc",
        "all_dc_pct_total", "dc_malignant_pct", "malignant_pct_total",
    ]

    stage_summary = (
        valid.groupby(["biopsy_origin", "stage"])[metrics]
        .agg(["count", "median", "mean"])
    )
    stage_summary.columns = ["_".join(col) for col in stage_summary.columns]
    stage_summary = stage_summary.reset_index()
    stage_summary["stage"] = pd.Categorical(
        stage_summary.stage, categories=STAGES, ordered=True
    )
    stage_summary = stage_summary.sort_values(["biopsy_origin", "stage"])

    summary.to_csv(table_dir / "dc_sample_summary.csv", index=False)
    stage_summary.to_csv(table_dir / "dc_stage_summary.csv", index=False)

    print(f"Samples: {len(summary)} | Resolved stages: {len(valid)}")
    print(f"Normal DCs: {summary.n_dc_normal.sum():,}")
    print(f"Malignant DC annotations: {summary.n_dc_malignant.sum():,}")
    print("\nMedian DC percentages by tissue and stage:")
    print(stage_summary[[
        "biopsy_origin", "stage", "dc_pct_total_median",
        "dc_pct_normal_median", "dc_pct_normal_myeloid_median",
    ]].round(3).to_string(index=False))
    plot_results(summary, figure_dir)
    print(f"\nFigures: {Path(figure_dir).resolve()}")
    return summary, stage_summary


if __name__ == "__main__":
    run_analysis()
