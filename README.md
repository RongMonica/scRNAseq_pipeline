# scRNA-seq pipeline for pediatric acute myeloid leukemia

This project studies pediatric acute myeloid leukemia (AML) using longitudinal single-cell RNA-seq data. Branch B reanalyzes count matrices from three patients sampled at diagnosis, remission, and relapse and compares marker-based cell identities with the investigators’ labels. Branch C uses the investigators’ per-cell annotations from all 28 patients to study dendritic cell (DC) and immune composition in marrow and blood. [GEO series GSE235063](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE235063)

## Workflow branches

Choose a branch based on the data you are starting with.

| Branch | Starting data | First step |
| --- | --- | --- |
| A | Paired FASTQ files | Align reads and generate count matrices with STARsolo. See [FASTQ alignment and counting](#fastq-route--alignment-and-counting). |
| B | Count triplets supplied by the study authors (matrix, barcodes, and genes) | Audit the published counts against the authors’ metadata, then import the triplets into AnnData. See the [GSE235063 workflow](#gse235063-workflow). |
| C | Existing per-cell metadata supplied by the study authors | Download or reuse the 75 sample tables, audit their labels, and compare cell composition across disease stages. See the [full-cohort metadata workflow](#full-cohort-metadata-workflow). |

For branch A, [triplet conversion and background removal](#optional-triplet-conversion-and-background-removal) cover 10x H5 conversion and optional CellBender processing. Using those H5 files in the downstream workflow would require an importer for their layout and sample metadata.

## Results from the nine-sample analysis

The saved [annotation review](notebooks/annotation_review.ipynb) shows lineage markers and within-patient changes in cell composition. The [published-label comparison](notebooks/annotation_comparison.ipynb) shows where the two annotations agree or differ in resolution.

The joint analysis retained **52,887 cells and 21,298 shared genes**. Marker review assigned the **25 Leiden clusters** to 11 broad categories, including one unresolved cluster. Its 141 cells express both T-cell and myeloid markers and carry a suspected-doublet flag. All cells remain in the sample composition summaries. [Manual annotation table](config/GSE235063/manual_cell_annotations_v1.tsv) · [Annotation review](notebooks/annotation_review.ipynb)

All 52,887 cells matched a GEO metadata row with a published cell-type label. The two annotations use different levels of detail. For example, the investigators labeled 865 of the 1,034 manually annotated erythroid cells as `Late.Erythrocyte` and 168 as `Early.Erythrocyte`. The comparison reports the distribution of labels within each group. [Published-label comparison](notebooks/annotation_comparison.ipynb)

## Setup

From the repository root, create an environment on the first run, then activate it and install the Python dependencies.

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m pip check
```

Run the commands below from the repository root. For notebooks, select `.venv` as the kernel in a Jupyter client such as VS Code and run cells in order. The Python requirements are unpinned. The local analysis environment uses Python 3.14.4, Scanpy 1.13.0, AnnData 0.14.0, igraph 1.0.0, and scikit-image 0.26.0. The manual annotation step checks the exact cluster membership of the reviewed run.

## GSE235063 workflow

Use the commands in order for the nine-sample count-matrix analysis in branch B. The audit and review steps show where to inspect results before continuing. See [GEO audit and import](#geo-route--audit-and-import) for the required input filenames.

| Stage | Command from repository root | What to inspect |
| --- | --- | --- |
| Audit counts against GEO metadata | `python src/b01_audit.py` | [Sample audit summary](reports/audit/sample_audit_summary.csv) |
| Import nine count matrices | `python src/make_h5ad.py` | One AnnData per sample with unique cell IDs |
| Calculate QC and doublet scores | `python src/qc.py --detect-doublets` | [QC review](notebooks/qc_review.ipynb) |
| Audit the shared gene set | `python src/combine_samples.py` | [Gene alignment review](notebooks/combine_review.ipynb) |
| Combine samples on shared genes | `python src/combine_samples.py --combine` | Cell count and aligned library sizes |
| Normalize and select highly variable genes | `python src/normalization.py` | [Normalization review](notebooks/normalization_review.ipynb) |
| Compute principal components | `python src/pca.py` | [PCA review](notebooks/pca_review.ipynb) |
| Build the graph and cluster cells | `python src/clustering.py` | [Clustering review](notebooks/clustering_review.ipynb) |
| Rank cluster markers | `python src/marker_genes.py` | [Marker and lineage review](notebooks/marker_annotation.ipynb) |
| Apply the reviewed cluster annotations | `python src/cell_annotation.py` | [Annotation review](notebooks/annotation_review.ipynb) |
| Compare annotations with published labels | `python src/annotation_comparison.py` | [Published-label comparison](notebooks/annotation_comparison.ipynb) |

## Full-cohort metadata workflow

Branch C starts from the authors’ `*processed_metadata.tsv.gz` files in `data/metadata/GSE235063/`. Each row represents one captured cell. The six steps below use these tables directly and run independently of FASTQ processing, count-matrix import, and clustering. After the [environment setup](#setup), run `python -m pip install requests statsmodels` to ensure the downloader and multiple-testing dependencies are available.

| Step | Command from the repository root | Output |
| --- | --- | --- |
| Download metadata | `python src/c01_download_metadata.py` | Retrieves the processed metadata file for each GEO sample and skips existing files. If all 75 files are already present, start with the audit. |
| Audit sample identities and labels | `python src/c02_metadata_audit.py` | Writes `metadata_audit.csv`, `sample_annotation_counts.csv`, and `annotation_inventory.csv`. Review console warnings and the `stage` column before comparing stages. |
| Summarize DC composition | `python src/c03_dc_composition.py` | Writes `dc_sample_summary.csv` and `dc_stage_summary.csv`. Figures 01–04 show DC abundance, conventional and plasmacytoid DC subsets, paired trajectories, and sensitivity to the published malignancy label. |
| Test paired changes in DC frequency | `python src/c04_dc_statistics.py` | Writes `dc_paired_statistics.csv` with pair counts, median changes, p-values, and adjusted q-values. Figure 05 shows the marrow comparisons. |
| Compare immune populations | `python src/c05_immune_composition.py` | Writes `immune_composition.csv` and `immune_paired_statistics.csv`. Figure 06 shows DCs, monocytes, T cells, B cells, NK cells, and other nonmalignant cells by stage for each tissue. |
| Relate DC changes to blast burden | `python src/c06_dc_blast_association.py` | Writes `dc_blast_paired_changes.csv` and `dc_blast_association.csv`. Figure 07 shows marrow DC changes against changes in reported clinical blast percentage and in the fraction of captured cells labeled malignant. |

The analysis writes CSVs to `reports/dc_full_cohort/tables/` and 300-dpi PNGs to `plots/dc_full_cohort/`. The current run produces 12 figures. For example, `marrow_06_immune_composition.png` shows individual samples and stage medians, while `dc_05_paired_statistics.png` shows within-patient changes. The figure titles, panel titles, axis labels, and tick labels use the shared style in [c03_dc_composition.py](src/c03_dc_composition.py).

### Cohort coverage and paired results

The audit covers **353,948 cells from 75 samples and 28 patients**. Two marrow libraries have conflicting stage labels. The `Patient_Sample` field says diagnosis for `AML1_REM` and remission for `AML1_DX`. Both remain in the sample summary with a blank stage. The stage analyses use the other **73 samples**.

| Tissue | Diagnosis (DX) | Remission (REM) | Relapse (REL) | Unresolved |
| --- | ---: | ---: | ---: | ---: |
| Bone marrow | 19 | 19 | 22 | 2 |
| Peripheral blood | 7 | 4 | 2 | 0 |

The primary measure, `dc_pct_normal`, is the percentage of cells labeled `Normal` in each sample that the authors classified as `cDC` or `pDC`. The sample table also reports DC frequency among all captured cells and among nonmalignant DCs plus monocytes. A zero denominator leaves a missing percentage.

For each tissue and stage pair, the paired analysis uses patients with one eligible sample at each stage. It reports median within-patient changes in percentage points and uses a two-sided Wilcoxon signed-rank test when at least five pairs are available. DC q-values use Benjamini–Hochberg adjustment within tissue and endpoint family.

| Bone marrow comparison | Paired patients | Median change in `dc_pct_normal` (percentage points) | Adjusted q-value |
| --- | ---: | ---: | ---: |
| DX to REM | 13 | +3.37 | 0.000732 |
| REM to REL | 16 | −4.92 | 0.000275 |
| DX to REL | 15 | +0.17 | 0.00585 |

Each blood comparison has one evaluable pair for the primary measure, below the testing threshold. For the exploratory blast analysis, the script computes Spearman correlations of within-patient changes when at least five complete pairs are available and both measures vary. Clinical blast values were available at both diagnosis and relapse for 14 marrow patients, at diagnosis and remission for one, and at remission and relapse for none.

## Repository layout

| Location | Contents |
| --- | --- |
| `src/`, `notebooks/` | Pipeline commands and the eight review notebooks listed above |
| `config/` | GEO accession lookup, marker panel for gene coverage checks, and the versioned manual annotation table for GSE235063 |
| `data/raw/GSE235063/`, `data/metadata/GSE235063/` | Published count triplets and per-cell GEO metadata |
| `data/processed/GSE235063/` | Stage checkpoints through `cell_annotation/cell_annotation.h5ad` and per-cell comparison tables under `annotation_comparison/` |
| `reports/`, `plots/` | Audit and review tables, diagnostic figures, and notebook exports |
| `reports/dc_full_cohort/tables/`, `plots/dc_full_cohort/` | Locally generated branch C metadata summaries, paired statistics, and figures for marrow and blood |
| `reference/`, `results/preprocess/` | STAR reference files and per-sample STARsolo output |
| `data/flat/`, `data/raw/`, `data/processed/` | Flat triplets and arranged per-sample triplets for H5 conversion |
| `data/raw_h5/`, `data/filtered_h5/`, `data/clean_data/` | Raw, filtered, and CellBender-corrected H5 matrices |

Git tracks the scripts, notebooks with saved outputs, configuration, and selected audit, QC, and gene alignment reports. To reproduce branch B, download the nine samples’ count triplets and metadata. For branch C, use the metadata downloader in the full-cohort workflow. The pipeline generates the H5AD checkpoints, cohort tables, and plots locally. Only the FASTQ route requires a STAR reference.

## Running the pipeline

### FASTQ route — alignment and counting

**One sample.** `src/a00_preprocess_fastq_to_counts.sh` runs STARsolo on a 10x v2 or v3 library. Use Linux/Bash with STAR (default 2.7.11b), `zcat`, `gzip`, and `sha256sum`. Supply gzipped mates (R1 barcode + UMI, R2 cDNA), a prebuilt `reference/star_index/`, matching plain `reference/genes.gtf`, and the chemistry-specific whitelist in `reference/` (v3 `3M-february-2018.txt`, v2 `737K-august-2016.txt`, plain or gzipped).

```bash
SAMPLE_NAME=AML_sample01 \
R1_FASTQ=/reads/AML_sample01_R1.fastq.gz \
R2_FASTQ=/reads/AML_sample01_R2.fastq.gz \
bash src/a00_preprocess_fastq_to_counts.sh
```

The script accepts environment variables. Set `THREADS` (default 8), `CHEMISTRY` (default `10xv3`), `EXPECTED_STAR_VERSION`, `REFERENCE_DIR`, `STAR_INDEX_DIR`, `GTF_FILE`, or `WHITELIST` as needed. `GENOME_FASTA` and `REFERENCE_RELEASE` record provenance. `PROJECT_DIR`, `RESULTS_DIR`, `PREPROCESS_DIR`, and `OUTPUT_DIR` control paths. For multiple lanes, give matching comma-separated paths in each mate variable. Choose a new or empty output directory.

**All samples.** `src/a03_run_fastq_samples.sh` calls the single-sample script for each pair. By default it discovers `*_R1.fastq.gz` and `*_R2.fastq.gz` in `data/`. Alternatively, supply a CSV or TSV with columns `sample_name,r1_fastq,r2_fastq` and one FASTQ path per mate. A one-row sheet tests the batch runner on one sample. `config/samples.csv` contains GEO identifiers and has a different schema.

```bash
bash src/a03_run_fastq_samples.sh
# Alternative using a prepared FASTQ sample sheet
SAMPLE_SHEET=/reads/samples.csv bash src/a03_run_fastq_samples.sh
```

Batch settings are `PROJECT_DIR`, `DATA_DIR`, `FASTQ_DIR`, `R1_SUFFIX`, `R2_SUFFIX`, and `SAMPLE_SHEET`, plus the STAR settings above. For either command, check that each intended sample has `results/preprocess/<sample>/Solo.out/Gene/{raw,filtered}/` with `matrix.mtx`, `barcodes.tsv`, and `features.tsv`. Inspect `Log.final.out` for alignment statistics and confirm `Aligned.sortedByCoord.out.bam`, `run-info.tsv`, `inputs.sha256`, and `index-parameters.txt` exist in the sample output.

### Optional triplet conversion and background removal

These utilities accept STARsolo triplets or existing flat 10x-style triplets. The GSE235063 audit and AnnData import below read the original GEO filenames directly and do not require H5 conversion.

**Arrange flat triplets** with `src/a01_arrange_triplet_counts.sh`. In `data/flat/`, use the same `<sample>_raw_` or `<sample>_processed_` prefix for `matrix.mtx`, `barcodes.tsv`, and a feature TSV (`feature`, `features`, `gene`, or `genes`). Each may be gzipped. Test a single sample by setting `SOURCE_DIR` to a directory containing only its files.

```bash
SOURCE_DIR=/path/to/one-sample bash src/a01_arrange_triplet_counts.sh
bash src/a01_arrange_triplet_counts.sh             # Dry-run all sets
MODE=move bash src/a01_arrange_triplet_counts.sh   # Apply the reviewed moves
```

Settings are `PROJECT_DIR`, `SOURCE_DIR`, `DEST_DIR`, `PROCESSED_DEST_DIR`, and `MODE` (`dry-run` or `move`). Check that each planned set contains three moves. After moving, confirm `matrix.mtx`, `barcodes.tsv`, and `features.tsv` under `data/raw/<sample>/` or `data/processed/<sample>/`, with their original compression.

**Convert to H5** with `src/a02_make_h5.py`. For STARsolo, make `Solo.out/Gene/raw/` or `filtered/` available at the corresponding arranged sample path above (a directory symlink works). The converter expects a triplet in each selected immediate sample directory.

```bash
SAMPLE_NAME=AML_sample01 COUNT_TYPE=processed python src/a02_make_h5.py
python src/a02_make_h5.py                         # All samples, both count types
```

`SAMPLE_NAME` and `COUNT_TYPE` (`raw`, `processed`, or default `all`) are the only selectors. Use the single-sample form in a mixed layout: the all-samples scan also treats dataset directories such as `GSE235063/` as sample directories. Check `data/raw_h5/<sample>/raw_feature_bc_matrix.h5` or `data/filtered_h5/<sample>/filtered_feature_bc_matrix.h5`. Its `matrix/shape` must match the feature and barcode counts. The script skips an existing H5 that passes its structure checks.

**Remove background (optional).** Install the separate `cellbender` executable on PATH for this step. `src/a04_cellbender.py` discovers `raw_feature_bc_matrix.h5` recursively under `data/raw_h5/`, `results/preprocess/`, and `data/`, in that order. It runs once per discovered sample and skips an existing output. There is no sample selector. To test one input directly, use the underlying executable with an explicit destination.

```bash
cellbender remove-background --input data/raw_h5/AML_sample01/raw_feature_bc_matrix.h5 \
  --output /tmp/AML_sample01_cellbender.h5
python src/a04_cellbender.py                      # All discovered raw H5 files
```

Pass optional arguments through `CELLBENDER_EXTRA_ARGS`, for example `"--expected-cells 5000 --total-droplets-included 20000"` if appropriate for the library. Check that the corrected count matrix opens in each `data/clean_data/<sample>/<sample>_cellbender.h5`. An existing file alone does not establish that a previous run completed.

### GEO route — audit and import

Use the GSM accessions in [samples.csv](config/samples.csv). For directory names, filenames, and CLI arguments, use the uppercase sample IDs expected by the scripts, for example `AML6_REM` for the CSV entry `AML6_Rm`. The nine IDs pair `AML6`, `AML11`, or `AML16` with `DX`, `REM`, or `REL`.

For each selected GSM accession, download its four `processed` supplementary files from GEO and place them under the directories below. Preserve the GSM accession, uppercase sample ID, and `processed` prefix even though the triplets reside under `data/raw/`. [GEO series and sample records](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE235063)

```text
data/raw/GSE235063/<sample>/<GSM>_<sample>_processed_matrix.mtx.gz
data/raw/GSE235063/<sample>/<GSM>_<sample>_processed_barcodes.tsv.gz
data/raw/GSE235063/<sample>/<GSM>_<sample>_processed_genes.tsv.gz
data/metadata/GSE235063/<GSM>_<sample>_processed_metadata.tsv.gz
```

| Stage | Test one sample | Process all nine |
| --- | --- | --- |
| Audit counts and published metadata | `python src/b01_audit.py --sample AML6_REM` | `python src/b01_audit.py` |
| Import audited triplets as AnnData | `python src/make_h5ad.py --sample AML6_REM` | `python src/make_h5ad.py` |

Both scripts accept `--sample` as their only analysis option. The audit uses `GEO_ID`, `Library_ID`, `Cell_Barcode`, `Counts`, `Features`, `nCount_RNA`, and `nFeature_RNA` from the metadata. Inspect `reports/audit/sample_audit_summary.csv` and `metadata_mismatches.csv` (both names gain `_<sample>` before `.csv` for a single run). Expect exit code 0, `PASS` for each sample, matching barcode sets and count/feature values. All nine samples passed in the saved audit. The mismatch report also records gene-set or gene-order differences, which the alignment audit addresses before concatenation.

After a passing audit, the importer reads the three count files, transposes genes × cells into cells × genes, and writes `data/processed/GSE235063/imported/<sample>_imported.h5ad`. Check dimensions against the audit, unique cell and gene IDs, `obs["original_barcode"]`, and `uns["processing_stage"] == "imported"`. Cell IDs combine the sample ID and original barcode. The importer records patient, stage, and GEO accession and keeps counts unnormalized.

### Quality control — assessment and review

`src/qc.py` reads the imported H5AD for each selected sample. It calculates library depth, detected genes, and mitochondrial, ribosomal, and hemoglobin percentages. It counts cells below 1,000 counts or 500 genes, or above 15% mitochondrial counts. Each cell contributes at most once to `n_failed_qc`. QC annotates all cells and genes.

```bash
# Test QC on a single sample
python src/qc.py --sample AML6_REM

# Run standard QC on all samples
python src/qc.py

# Test doublet detection on a single sample
python src/qc.py --sample AML6_REM --detect-doublets

# Run QC with doublet detection on all samples
python src/qc.py --detect-doublets
```

Choose the command for the intended run. **Rerunning QC without `--detect-doublets` overwrites the selected samples' QC H5ADs and can erase previous doublet annotations.** An older doublet PNG or summary from another run can remain on disk.

- `--sample <ID>` selects one of the nine GEO samples. Omitting it processes all nine.
- `--detect-doublets` runs Scrublet separately per sample (5% expected rate, 30 principal components, seed 42, automatic threshold). It adds `obs["doublet_score"]` and `obs["predicted_doublet"]` and reports the threshold, score summaries and predicted count. Flagged cells are retained.
- `--skip-published-metadata` omits the barcode-matched mitochondrial comparison. Use it when the matching GEO metadata file is unavailable or when only matrix-derived QC is needed. Otherwise QC reads `Cell_Barcode` and `Mitochondria_percent` from the metadata file above. The flag can be combined with either other option and still evaluates the published cutoffs.

| Expected output (relative to root) | Validation |
| --- | --- |
| `data/processed/GSE235063/qc_metrics/<sample>_qc_metrics.h5ad` | Same cell and gene dimensions as imported input, with QC columns and `uns["processing_stage"] == "qc_metrics"`. For a doublet run, sum `predicted_doublet` and compare with the summary. |
| `reports/qc/GSE235063/qc_summary_<sample>.tsv` or batch `qc_summary.tsv` in the same directory | One row or nine, respectively. Check `n_failed_qc` and, when metadata is used, `mt_comparable_cells`, `mt_missing_or_invalid`, and `mt_match_rate_valid`. Agreement uses a tolerance of 0.0001 percentage points on comparable cells. |
| `plots/qc/GSE235063/` | Expect `<sample>_qc.png` and `<sample>_hb_qc.png` for each sample, `<sample>_doublet_scores.png` with Scrublet, and `combined_qc.png` for a batch run. |

**Saved QC results.** Across all nine samples, zero cells failed the published cutoffs and Scrublet flagged 321 of 52,887 cells. See the [per-sample QC summary](reports/qc/GSE235063/qc_summary.tsv). For the AML6_REM run, input and output each contained **3,591 cells × 23,219 genes**. **0** cells failed the published thresholds. Mitochondrial percentages agreed for **3,591/3,591 cells (100%)**. Scrublet flagged **34 cells (0.95%)**. No cells or genes were removed. These figures are specific to AML6_REM.

After a batch run, open `notebooks/qc_review.ipynb` to compare samples and preview custom cutoffs. Setting `save_thresholds = True` saves the selected sample's decision to `reports/qc/GSE235063/qc_thresholds.tsv`.

### GEO route — audit gene alignment and combine samples

**Prerequisites.** Run `python src/qc.py --detect-doublets` for all nine samples to generate `data/processed/GSE235063/qc_metrics/<sample>_qc_metrics.h5ad`. The audit also requires `config/marker_genes.json`.

**Run the gene alignment audit.**

```bash
python src/combine_samples.py
```

Open `notebooks/combine_review.ipynb` to review the three reports in `reports/combine/GSE235063/` and assess whether the inner join is justified for joint clustering and annotation.

- `gene_alignment_summary.tsv` gives per-sample gene and UMI retention, including the number of cells that would lose all counts.
- `gene_availability.tsv` lists which samples contain each gene.
- `marker_availability.tsv` lists which samples contain each configured marker and whether the inner join retains it.

**Combine the samples.** After reviewing per-sample count retention and marker coverage, write the combined checkpoint.

```bash
python src/combine_samples.py --combine
```

**Expected output.** `data/processed/GSE235063/combined/combined_counts.h5ad` contains **52,887 cells × 21,298 genes** for the current nine-sample dataset. The inner join keeps genes shared by all nine samples and preserves their original expression counts, along with cell metadata, per-cell QC metrics, and doublet annotations. In the saved alignment report, the shared genes retain 99.90–99.99% of total counts per sample. Per-cell counts after alignment are stored in `.obs["aligned_total_counts"]` alongside the original QC totals.

### GEO route — normalization and highly variable genes

`src/normalization.py` reads `data/processed/GSE235063/combined/combined_counts.h5ad`, preserves the original counts in `.layers["counts"]`, and applies library-size normalization followed by `log1p`. It marks highly variable genes (HVGs) in `.var["highly_variable"]` and retains all cells and genes.

- `--target-sum` sets the target library size per cell before `log1p` (default 10,000).
- `--n-top-genes` sets the requested number of HVGs (default 2,000).
- `--no-batch-aware-hvg` selects HVGs globally across all cells. By default, Scanpy uses the Seurat dispersion method with `sample_id` as the batch key. The saved baseline selects 2,000 HVGs.

Run from the repository root. The expected filenames under `data/processed/GSE235063/normalized/` appear beside each command.

```bash
# Default normalization
python src/normalization.py                        # normalized.h5ad

# Change the target library size
python src/normalization.py --target-sum 20000     # normalized_target20000.h5ad

# Select 3,000 or 5,000 HVGs
python src/normalization.py --n-top-genes 3000     # normalized_3000hvg.h5ad
python src/normalization.py --n-top-genes 5000     # normalized_5000hvg.h5ad

# Perform global HVG selection
python src/normalization.py --no-batch-aware-hvg   # normalized_global.h5ad
```

After default normalization, run all cells in `notebooks/normalization_review.ipynb` with the project kernel. The notebook checks the aligned counts and log-normalized expression against the combined input, then reviews library sizes, HVG recurrence, marker coverage, and mitochondrial, ribosomal, and hemoglobin gene representation before PCA. It compares HVG overlap and marker coverage when the 3,000-HVG, 5,000-HVG, or global checkpoint is available. Figures are saved under `plots/normalization/GSE235063/` and summary tables under `reports/normalization/GSE235063/`.

### GEO route — PCA and component review

After normalization, run the PCA script from the repository root. By default it reads `data/processed/GSE235063/normalized/normalized.h5ad` and writes `data/processed/GSE235063/pca/pca.h5ad`.

```bash
python src/pca.py
```

The script checks the normalization metadata, the nine sample IDs, the log-normalized expression and counts matrices, and agreement between the HVG mask and the recorded number of selected genes. It rejects inputs that already contain PCA results. Scanpy fits 50 components by default using ARPACK and seed 42. It mean-centers each selected HVG and fits PCA on the log-normalized values without scaling genes to unit variance. The checkpoint retains all cells, all genes, log-normalized expression in `.X`, and the original counts in `.layers["counts"]`.

Cell scores are stored in `.obsm["X_pca"]`, gene loadings in `.varm["PCs"]`, and variance and explained variance ratios in `.uns["pca"]`. Before writing, the script checks their dimensions, finiteness, and the range of the explained variance ratios. It records the input path and fit parameters in `.uns["pca_run"]` and sets `.uns["processing_stage"]` to `pca`. Use `--input`, `--n-comps`, or `--seed` to run a variant. The output filename carries the input suffix and any nondefault component count or seed.

**Review the checkpoint.** Run [pca_review.ipynb](notebooks/pca_review.ipynb) with the project kernel. It opens the default PCA checkpoint read-only, checks the stored arrays, and saves figures to `plots/pca/` and CSV tables to `plots/pca/tables/`. Set `PCA_FILE` in the notebook to review a different fit.

1. **Choose a provisional PC count.** Read the scree and cumulative variance plots alongside the gene loadings and QC associations. In the reviewed GSE235063 checkpoint, the first 30 PCs explain about 52% of the centered HVG variance. The checkpoint contains all 50 PCs. The review proposes using 30 for the initial neighborhood graph and comparing 20, 30, and 50 in downstream clustering.
2. **Interpret separation across samples.** Inspect PC1–PC2 and PC3–PC4 by patient, sample, and disease stage. Rank the positive and negative HVG loadings for the first ten PCs. In this checkpoint, PC1 separates myeloid- and T-cell-associated programs, while PC2, PC3, and PC4 highlight immature granulocytic, MHC class II, and erythroid programs, respectively.
3. **Check technical associations.** Calculate pooled Spearman correlations between PC scores and available QC metrics, then recheck the eight strongest pairs within each sample. PC1 tracks ribosomal percentage and library complexity. Because cell composition varies across samples, the review retains PC1 and the uncorrected embedding pending assessment within annotated populations.
4. **Assess the high-PC4 cells.** The notebook checks that erythroid marker loadings point in the expected positive direction before applying the visually chosen `PC4 > 15` cutoff. It compares marker detection (at least one UMI in the counts layer) and QC distributions between candidates and all remaining cells. It also reports the fraction of retained cells above the cutoff in each sample. Coordinated detection of erythroid markers, including genes outside the PCA fit, and low detection of the leukocyte marker `PTPRC` support retaining these candidates and hemoglobin genes for clustering. Reassess the component, sign, and cutoff after refitting PCA.

### GEO route — clustering and UMAP

Run the baseline from the repository root after the PCA review. The script reads `data/processed/GSE235063/pca/pca.h5ad` and writes `data/processed/GSE235063/clustering/clustering.h5ad`.

```bash
python src/clustering.py
```

The script checks the PCA stage, scores, sample IDs, and patient and stage metadata. It builds a 15-neighbor graph using Euclidean distances on the first 30 uncorrected PCs in `.obsm["X_pca"]`. Leiden partitions this graph at resolution 0.6 using igraph with two iterations. UMAP uses the same graph to generate a two-dimensional embedding with minimum distance 0.3. The default seed is 42.

**Check the output.** The script prints the number of connected components and the cell count per cluster. The checkpoint stores distances and connectivities in `.obsp`, Leiden labels in `.obs["leiden"]`, UMAP coordinates in `.obsm["X_umap"]`, and the input path, parameters, and summary counts in `.uns["clustering_run"]`. The saved GSE235063 baseline contains **52,887 cells × 21,298 genes**, one connected component, and **25 clusters** ranging from 81 to 6,037 cells.

**Compare PC settings.** To test the alternatives identified in the PCA review, run each command against the same PCA checkpoint. The script writes the variants beside the baseline with the filenames shown.

```bash
python src/clustering.py --n-pcs 20   # clustering_20pcs.h5ad
python src/clustering.py --n-pcs 50   # clustering_50pcs.h5ad
```

Use `--input` to select another PCA checkpoint and `--output` to choose a destination. To compare other settings one at a time, use `--n-neighbors` for graph size, `--resolution` for Leiden partitioning, `--min-dist` for UMAP layout, or `--seed` for the random seed. By default, output names include the input suffix and any nondefault settings.

**Review the clusters.** Run [clustering_review.ipynb](notebooks/clustering_review.ipynb) with the project kernel. It reads the baseline from `CLUSTER_FILE` and saves figures under `plots/clustering/<checkpoint-stem>/` (default `plots/clustering/clustering/`).

1. Inspect cluster sizes and color the same UMAP by Leiden label, patient, sample, and disease stage. The composition heatmaps show both what fraction of each sample falls into each cluster and what fraction of each cluster comes from each sample. The notebook also computes these fractions by patient and stage.
2. Compare QC overlays with per-cluster medians for library size, detected genes, mitochondrial, ribosomal and hemoglobin percentages, and doublet scores when available. Record clusters that need marker review before assigning cell identities.
3. For a sensitivity comparison, set `ALT_FILE = CLUSTER_FILE.parent / "clustering_20pcs.h5ad"` in the comparison cell. The notebook aligns Leiden labels by cell ID, reports the adjusted Rand index, and shows how cells from each baseline cluster are distributed across the alternative clusters. Repeat with the 50-PC file to complete the comparison.

### GEO route — marker ranking and lineage review

After reviewing the clusters, run the marker analysis from the repository root. The default input is `data/processed/GSE235063/clustering/clustering.h5ad`.

```bash
python src/marker_genes.py
```

For each Leiden cluster, the script compares its cells with all remaining cells using a tie-corrected Wilcoxon rank-sum test and Benjamini–Hochberg adjustment. It tests all shared genes in log-normalized `.X`, including genes outside the PCA feature set. The saved baseline has **532,450 unique cluster–gene comparisons** (25 clusters × 21,298 genes).

| Default output under `data/processed/GSE235063/marker_genes/` | Contents |
| --- | --- |
| `marker_genes.h5ad` | Clustering checkpoint with rankings in `.uns["rank_genes_groups"]`, run settings and companion table name in `.uns["marker_genes_run"]`, and processing stage `marker_genes` |
| `marker_genes_all.tsv.gz` | One row per cluster and gene with rank, cluster size, score, approximate log fold change, raw and adjusted p-values, detection fractions inside and outside the cluster, and their difference |

Use `--input` to select another clustering checkpoint. For example, `clustering_20pcs.h5ad` produces `marker_genes_20pcs.h5ad` by default. Use `--output` to choose a different H5AD destination. Keep the companion `<output-stem>_all.tsv.gz` beside it so the review notebook can load both.

**Review candidates.** Open [marker_annotation.ipynb](notebooks/marker_annotation.ipynb) and set `MARKER_FILE` if reviewing a variant. The notebook filters candidate positive markers using adjusted p-value < 0.05, approximate log2 fold change ≥ 0.5, detection in ≥ 25% of cluster cells, and a detection fraction at least 10 percentage points higher than in the remaining cells. It exports up to ten candidates per cluster. The complete ranking stays available in the companion table.

The dot plots show detection frequency by size and mean log-normalized expression by color. The heatmap shows gene-wise differences across cluster means. Compare these with the canonical hematopoietic marker panel, sample composition, and QC. The baseline review examines cluster 17 for an erythroid program and compares cluster 22 with cluster 21 for possible doublet enrichment. These IDs belong to the baseline partition. Marker rankings support provisional interpretation, and comparisons across disease stages require sample-level replication.

By default, `plots/marker_genes/` receives the figures, `top_candidate_markers.tsv`, and `cluster_marker_summary.tsv`. The summary includes the dominant sample and its fraction for each cluster.

### GEO route — manual cell-type annotation

```bash
python src/cell_annotation.py
```

The script reads `marker_genes/marker_genes.h5ad` under `data/processed/GSE235063/` and applies one row per Leiden cluster from the [reviewed annotation table](config/GSE235063/manual_cell_annotations_v1.tsv). It checks a fingerprint of every cell ID and its cluster assignment. A different partition needs its own marker review and annotation map, even if it also has 25 clusters.

The default output, `data/processed/GSE235063/cell_annotation/cell_annotation.h5ad`, stores the broad cell type, subtype, confidence, supporting markers, and review flag in `.obs`. Confidence describes the transcriptional phenotype. The independent `malignancy_status` is `unassigned` for every cell. The companion `cell_annotation_summary.tsv` gives the cell count, dominant sample, and dominant sample fraction for each cluster. The H5AD records the annotation table’s SHA-256 checksum in `.uns["cell_annotation_run"]`.

To inspect a phenotype, start with its UMAP and canonical marker dot plot, then check its QC and sample composition. The notebook also compares the three remission-associated monocyte clusters and identifies populations needing further review. Its longitudinal plots show fractions of captured cells within each sample. It exports figures and tables to `plots/cell_annotation/`. [Annotation review](notebooks/annotation_review.ipynb)

### GEO route — comparison with published labels

```bash
python src/annotation_comparison.py
```

The script joins the annotated checkpoint to the nine GEO metadata files using `sample_id` and `original_barcode`. It checks that the join is one-to-one and writes the match audit before stopping if any input cells lack a match. The authors’ `Classified_Celltype` and `Malignant` fields appear as separate columns in the per-cell comparison.

| Output under `data/processed/GSE235063/annotation_comparison/` | What it tells you |
| --- | --- |
| `barcode_match_summary.tsv`, `unmatched_cells.tsv`, `published_only_cells.tsv.gz` | Match coverage by sample and identifiers found on only one side. The saved run has zero unmatched cells on either side. |
| `cell_annotation_comparison.tsv.gz` | One row per input cell with both sets of labels, sample and cluster IDs, and match status. |
| `{cluster,cell_type,cell_subtype}_vs_published_{counts,row_fractions}.tsv` | Counts and fractions of published labels within each independently annotated group, among matched cells with a published label. |
| `comparison_provenance.json` | Input checkpoint path, metadata sources and checksums, join keys, and cell totals. |

The notebook plots both annotations on the same UMAP, examines published labels within each cluster, and compares cell composition across each patient’s three samples. It writes figures and tables to `plots/annotation_comparison/`. A single concordance score requires a reviewed mapping to equivalent categories. The saved run reports the original label cross-tabulations and leaves harmonized concordance uncomputed. [Published-label comparison](notebooks/annotation_comparison.ipynb)

### Standalone utilities and implementation issues

- **Legacy QC summary.** From the repository root, `python src/write_summary_from_h5ad_files.py` is intended to rebuild `results/qc/qc_summary.tsv` from all `results/qc/*.h5ad` files. It has no options or single-sample mode. Its import of the missing `scripts/05_qc.py` currently prevents execution. Use the summary written by `src/qc.py` for GSE235063.
- **Legacy cleanup.** `bash src/deleteExtraFiles.sh` immediately deletes top-level `*.h5ad` files in `results/normalized/` except for nine hard-coded GSM-prefixed filenames. It is independent of the analysis stages. Its only settings are `PROJECT_DIR` and `RESULT_DIR`. Test with `RESULT_DIR=/path/to/disposable-copy bash src/deleteExtraFiles.sh` and check the printed deletions against the files left in the copy. There is no dry-run or sample selector. Short GEO names such as `AML6_REM.h5ad` are outside its keep list.
