# scRNA-seq Pipeline

This repository analyzes single-cell RNA-seq data from AML samples. Choose the route that matches the input.

- **FASTQ route.** STARsolo aligns paired reads and produces raw and filtered count triplets. These can be converted to 10x H5, with optional CellBender background removal on raw H5.
- **GEO route (GSE235063).** Audit the published processed count triplets against GEO metadata, import the counts into AnnData, then assess QC. The nine supported sample IDs combine `AML6`, `AML11`, or `AML16` with `_DX`, `_REM`, or `_REL`.
- **Shared downstream analysis.** Filtering and normalization, clustering, and marker-based annotation can use either route once per-sample AnnData files with counts and QC metrics are available. The current importer and QC CLI use the GSE235063 layout and sample IDs. The repository has no general STARsolo/10x H5/CellBender-to-QC AnnData importer.

## Repository layout

| Location | Contents |
| --- | --- |
| `src/`, `notebooks/` | Pipeline scripts and interactive QC, clustering, and annotation reviews |
| `reference/`, `results/preprocess/` | STAR index, annotation and whitelist inputs, and per-sample STARsolo outputs |
| `data/flat/`, `data/raw/`, `data/processed/` | Flat or arranged triplets. GEO uses a separate dataset-specific layout under `data/raw/GSE235063/` |
| `data/raw_h5/`, `data/filtered_h5/`, `data/clean_data/` | Converted and CellBender-corrected H5 matrices |
| `data/metadata/GSE235063/`, `data/processed/GSE235063/` | Published cell metadata, imported AnnData, and QC-annotated AnnData |
| `reports/audit/`, `reports/qc/GSE235063/`, `plots/qc/GSE235063/` | Audit tables, QC summaries and reviewed thresholds, and QC figures |
| `results/`, `plots/` | Normalized, clustered, annotated, marker and optional velocity outputs, plus review plots |

## Requirements

From the repository root, activate a Python environment and install the dependencies.

```bash
cd ~/scRNAseq_pipeline
# For a fresh checkout, first create the environment with python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m pip check
```

`requirements.txt` includes AnnData, h5py, Matplotlib, NumPy, pandas, SciPy, Scanpy with the Leiden dependencies, and `ipykernel`. **Scrublet's automatic doublet-score threshold requires `scikit-image`, which is listed explicitly.** Versions are unpinned. The local QC environment inspected for this guide has Scanpy 1.13.0 and scikit-image 0.26.0. Use a Jupyter interface with the environment's kernel for the review notebooks.

The FASTQ route requires Linux/Bash, STAR (default version 2.7.11b), `zcat`, `gzip`, and `sha256sum`. CellBender requires a separate `cellbender` executable on PATH. Optional enrichment uses `gseapy` and internet access to Enrichr. Optional velocity uses `scvelo` and spliced/unspliced count layers.

## Running and Testing the Pipeline

Run commands from **`~/scRNAseq_pipeline` with the environment active** unless a block enters `src/`. Paths below are relative to the repository root. The AML6_REM doublet test is recorded under **Verified QC result**. Other commands are execution procedures checked against the source. They were not run as end-to-end tests during this documentation review. Treat each stage's checks as expected results.

### FASTQ route — alignment and counting

**One sample.** `src/a00_preprocess_fastq_to_counts.sh` runs STARsolo on a 10x v2 or v3 library. Supply gzipped mates (R1 barcode + UMI, R2 cDNA), a prebuilt `reference/star_index/`, matching plain `reference/genes.gtf`, and the chemistry-specific whitelist in `reference/` (v3 `3M-february-2018.txt`, v2 `737K-august-2016.txt`, plain or gzipped).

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

**Remove background (optional).** `src/a04_cellbender.py` discovers `raw_feature_bc_matrix.h5` recursively under `data/raw_h5/`, `results/preprocess/`, and `data/`, in that order. It runs once per discovered sample and skips an existing output. There is no sample selector. To test one input directly, use the underlying executable with an explicit destination.

```bash
cellbender remove-background --input data/raw_h5/AML_sample01/raw_feature_bc_matrix.h5 \
  --output /tmp/AML_sample01_cellbender.h5
python src/a04_cellbender.py                      # All discovered raw H5 files
```

Pass optional arguments through `CELLBENDER_EXTRA_ARGS`, for example `"--expected-cells 5000 --total-droplets-included 20000"` if appropriate for the library. Check that the corrected count matrix opens in each `data/clean_data/<sample>/<sample>_cellbender.h5`. An existing file alone does not establish that a previous run completed.

### GEO route — audit and import

For each sample, place the following downloaded files under the indicated directories. Preserve the GSM accession, uppercase sample ID, and `processed` prefix even though the triplets reside under `data/raw/`.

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

Both scripts accept `--sample` as their only analysis option. The audit uses `GEO_ID`, `Library_ID`, `Cell_Barcode`, `Counts`, `Features`, `nCount_RNA`, and `nFeature_RNA` from the metadata. Inspect `reports/audit/sample_audit_summary.csv` and `metadata_mismatches.csv` (both names gain `_<sample>` before `.csv` for a single run). Expect exit code 0, `PASS` for each sample, matching barcode sets and count/feature values. Gene-set or gene-order differences are recorded separately and can coexist with a passing audit.

After a passing audit, the importer reads the three count files, transposes genes × cells into cells × genes, and writes `data/processed/GSE235063/imported/<sample>_imported.h5ad`. Check dimensions against the audit, unique cell and gene IDs, `obs["original_barcode"]`, and `uns["processing_stage"] == "imported"`. Counts remain unnormalized.

### Quality control — assessment and review

`src/qc.py` reads the imported H5AD for each selected sample. It calculates library depth, detected genes, and mitochondrial, ribosomal, and hemoglobin percentages. It counts cells below 1,000 counts or 500 genes, or above 15% mitochondrial counts. Each cell contributes at most once to `n_failed_qc`. QC annotates all cells and genes. Actual filtering happens during normalization.

```bash
cd ~/scRNAseq_pipeline
source .venv/bin/activate
cd src

# Test QC on a single sample
python qc.py --sample AML6_REM

# Run standard QC on all samples
python qc.py

# Test doublet detection on a single sample
python qc.py --sample AML6_REM --detect-doublets

# Run QC with doublet detection on all samples
python qc.py --detect-doublets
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

**Verified QC result.** The single-sample command `python qc.py --sample AML6_REM --detect-doublets` completed successfully. Input and output each contained **3,591 cells × 23,219 genes**. **0** cells failed the published thresholds. Mitochondrial percentages agreed for **3,591/3,591 cells (100%)**. Scrublet flagged **34 cells (0.95%)**. No cells or genes were removed. These figures are specific to AML6_REM.

After a batch run, open `notebooks/qc_review.ipynb` to compare samples and preview custom cutoffs. Setting `save_thresholds = True` saves the selected sample's decision to `reports/qc/GSE235063/qc_thresholds.tsv`.

### GEO route — audit gene alignment and combine samples

**Prerequisites.** Run `python qc.py --detect-doublets` for all nine samples to generate `data/processed/GSE235063/qc_metrics/<sample>_qc_metrics.h5ad`. The audit also requires `config/marker_genes.json`.

**Run the gene alignment audit.**

```bash
cd ~/scRNAseq_pipeline/src
python combine_samples.py
```

Open `notebooks/combine_review.ipynb` to review the three reports in `reports/combine/GSE235063/` and assess whether the inner join is justified for joint clustering and annotation.

- `gene_alignment_summary.tsv` gives per-sample gene and UMI retention, including the number of cells that would lose all counts.
- `gene_availability.tsv` lists which samples contain each gene.
- `marker_availability.tsv` lists which samples contain each configured marker and whether the inner join retains it.

**Combine the samples.** After reviewing the audit, run from the same `src/` directory.

```bash
python combine_samples.py --combine
```

**Expected output.** `data/processed/GSE235063/combined/combined_counts.h5ad` contains **52,887 cells × 21,298 genes** for the current nine-sample dataset. The inner join keeps genes shared by all nine samples and preserves their original expression counts, along with cell metadata, per-cell QC metrics, and doublet annotations. This step performs no additional cell filtering or normalization.

### Shared downstream stages

**Filtering and normalization.** `src/normalization.py` reads per-sample count H5ADs with `total_counts`, `n_genes_by_counts`, and `pct_counts_mt` in `.obs`. It filters using the optional reviewed threshold TSV, stores retained counts in `.layers["counts"]`, then applies `normalize_total` (default target 10,000) and `log1p`.

The script looks up thresholds by **input filename stem**. GEO QC writes `AML6_REM_qc_metrics.h5ad` while the notebook saves `sample_id=AML6_REM`. The commands below stage symlinks with matching names in a new directory. Before filtering, check the TSV has one row per intended sample or a `default` row, plus numeric `min_counts`, `max_counts`, `min_genes`, `max_genes`, and `max_pct_mt`. Use `inf` for an unbounded maximum: a blank maximum from the notebook fails the comparison for every cell in that row. A missing TSV or unmatched sample without a default keeps all cells. Doublet flags do not participate in this filter.

```bash
cd ~/scRNAseq_pipeline
qc_dir="$PWD/data/processed/GSE235063/qc_metrics"
thresholds="$PWD/reports/qc/GSE235063/qc_thresholds.tsv"
review_dir=$(mktemp -d)

# Test one sample with the reviewed thresholds
mkdir "$review_dir/one"
ln -s "$qc_dir/AML6_REM_qc_metrics.h5ad" "$review_dir/one/AML6_REM.h5ad"
python src/normalization.py --input-dir "$review_dir/one" --thresholds "$thresholds" \
  --output-dir "$review_dir/normalized"

# Process all GEO samples
mkdir "$review_dir/all"
for file in "$qc_dir"/*_qc_metrics.h5ad; do
  name=$(basename "$file" _qc_metrics.h5ad)
  ln -s "$file" "$review_dir/all/$name.h5ad"
done
python src/normalization.py --input-dir "$review_dir/all" --thresholds "$thresholds" \
  --output-dir results/normalized/GSE235063
```

For existing `results/qc/<sample>.h5ad` inputs, `python src/normalization.py` uses `results/qc/qc_thresholds.tsv` and writes `results/normalized/<sample>.h5ad`. There is no sample flag. Other options are `--target-sum`, `--compression {gzip,lzf,none}` (default `gzip`), and `--resume` (skips readable outputs, even if thresholds changed). Check that output cell counts match the notebook preview, the gene axis is preserved, and `.layers["counts"]` contains the retained cells' original counts.

**Clustering and batch correction.** `src/clustering.py` reads normalized H5ADs directly inside `--input-dir` (excluding `merged_*`), sets sample IDs from file stems, and joins on shared genes. It keeps full shared-gene expression in `.raw` before selecting highly variable genes. It then runs optional ComBat, PCA, neighbors, UMAP, and Leiden clustering.

```bash
# Test on the single normalized sample from the preceding block
python src/clustering.py --input-dir "$review_dir/normalized" \
  --output "$review_dir/clustered.h5ad" --plots-dir "$review_dir/plots"
# Cluster all normalized GEO samples together
python src/clustering.py --input-dir results/normalized/GSE235063
```

For flat `results/normalized/` inputs use `python src/clustering.py`. Options are `--input-dir`, `--output`, `--plots-dir`, `--n-top-genes` (3000), `--n-pcs` (30), `--resolution` (0.6), `--batch-key` (`sample_id`), and `--batch-correction {combat,none}` (default `combat`, skipped for one batch). Check that `results/clustering/clustered.h5ad` contains all input cells, `.obs["leiden"]`, `.obsm["X_umap"]`, and `.uns["batch_correction"]`. Review `plots/clustering/umap_leiden.png` and `umap_sample_id.png` with `notebooks/02_clustering_review.ipynb`.

**Marker genes and annotation.** `src/marker_genes.py` takes one clustered H5AD with cluster labels and UMAP coordinates. It ranks cluster-vs-rest genes by Wilcoxon testing and assigns each cluster the highest-scoring broad AML marker set. At least one marker set needs two genes present. Review the labels against the ranked genes.

```bash
# Alternative inputs. Both commands write to the same fixed result directories.
python src/marker_genes.py --input "$review_dir/clustered.h5ad"   # Single-sample clusters
python src/marker_genes.py                                      # Combined clusters
```

The default input is `results/clustering/clustered.h5ad`. Use `--groupby` (default `leiden`), `--top-n` (default 100 per group), or `--marker-sets <file>` for a TSV/CSV with `cell_type` and `gene` columns. Check `results/markers/cluster_markers.tsv` for ranked genes per group and `results/annotation/cluster_annotations.tsv` for one label per group. Confirm `results/annotation/annotated.h5ad` retains all clustered cells with `.obs["cell_type"]`. Review `plots/annotation/umap_<groupby>.png` and `umap_cell_type.png` with `notebooks/03_marker_annotation.ipynb`. Start the clustering and annotation notebooks with the kernel working directory set to `notebooks/`.

- `--run-enrichment` submits top genes to Enrichr. `--enrichr-library` defaults to `GO_Biological_Process_2023`. Expect `results/markers/enrichment.tsv` when groups qualify and return results.
- `--run-velocity` writes `results/velocity/velocity.h5ad` when the input has `spliced` and `unspliced` layers and scVelo completes. Ordinary gene-count triplets lack these layers, so the script skips velocity for those inputs.

### Standalone utilities and implementation issues

- **Legacy QC summary.** From the repository root, `python src/write_summary_from_h5ad_files.py` is intended to rebuild `results/qc/qc_summary.tsv` from all `results/qc/*.h5ad` files. It has no options or single-sample mode. Its import of the missing `scripts/05_qc.py` currently prevents execution. Use the summary written by `src/qc.py` for GSE235063.
- **Legacy cleanup.** `bash src/deleteExtraFiles.sh` immediately deletes top-level `*.h5ad` files in `results/normalized/` except for nine hard-coded GSM-prefixed filenames. It is independent of the analysis stages. Its only settings are `PROJECT_DIR` and `RESULT_DIR`. Test with `RESULT_DIR=/path/to/disposable-copy bash src/deleteExtraFiles.sh` and check the printed deletions against the files left in the copy. There is no dry-run or sample selector. Short GEO names such as `AML6_REM.h5ad` are outside its keep list.
