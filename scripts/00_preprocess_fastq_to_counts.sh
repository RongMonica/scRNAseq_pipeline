#!/usr/bin/env bash

set -euo pipefail

# Convert one 10x v2/v3 gene-expression library to STARsolo count matrices.
# Run from Bash on Linux. A prebuilt STAR index and matching plain GTF are required.
# The default STAR pin is 2.7.11b. To use another release, set EXPECTED_STAR_VERSION.
# Example with two lanes:
#   SAMPLE_NAME=AML_sample01 EXPECTED_STAR_VERSION=2.7.11b \
#   R1_FASTQ=/reads/L001_R1.fastq.gz,/reads/L002_R1.fastq.gz \
#   R2_FASTQ=/reads/L001_R2.fastq.gz,/reads/L002_R2.fastq.gz \
#   bash scripts/00_preprocess_fastq_to_counts.sh
# A single R1/R2 pair works the same way. Supply lanes in the same order for
# both mates. Use a separate OUTPUT_DIR for each run you wish to compare.
# For reference provenance, set REFERENCE_RELEASE to the assembly/annotation
# release and GENOME_FASTA to the FASTA used to build the index, if available.
# To pass the output to QC, point data/processed/<sample> at Solo.out/Gene/filtered/
# and run SAMPLE_NAME=<sample> COUNT_TYPE=processed python3 scripts/02_make_h5.py.

SECONDS=0
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="${PROJECT_DIR:-$(dirname "$SCRIPT_DIR")}"
SAMPLE_NAME="${SAMPLE_NAME:-sample01}"
R1_FASTQ="${R1_FASTQ:-$PROJECT_DIR/data/${SAMPLE_NAME}_R1.fastq.gz}"
R2_FASTQ="${R2_FASTQ:-$PROJECT_DIR/data/${SAMPLE_NAME}_R2.fastq.gz}"
REFERENCE_DIR="${REFERENCE_DIR:-$PROJECT_DIR/reference}"
STAR_INDEX_DIR="${STAR_INDEX_DIR:-$REFERENCE_DIR/star_index}"
GTF_FILE="${GTF_FILE:-$REFERENCE_DIR/genes.gtf}"
RESULTS_DIR="${RESULTS_DIR:-$PROJECT_DIR/results}"
PREPROCESS_DIR="${PREPROCESS_DIR:-$RESULTS_DIR/preprocess}"
OUTPUT_DIR="${OUTPUT_DIR:-$PREPROCESS_DIR/$SAMPLE_NAME}"
THREADS="${THREADS:-8}"
CHEMISTRY="${CHEMISTRY:-10xv3}"
EXPECTED_STAR_VERSION="${EXPECTED_STAR_VERSION:-2.7.11b}"

die() { echo "$*" >&2; exit 1; }

require_file() {
    [[ -f "$1" && -r "$1" && -s "$1" ]] || die "Missing, empty or unreadable file: $1"
}

case "$CHEMISTRY" in
    10xv2) UMI_LEN=10; whitelist_name=737K-august-2016.txt ;;
    10xv3) UMI_LEN=12; whitelist_name=3M-february-2018.txt ;;
    *) die "Unsupported CHEMISTRY '$CHEMISTRY'. Use 10xv2 or 10xv3." ;;
esac
if [[ -z "${WHITELIST:-}" ]]; then
    WHITELIST="$REFERENCE_DIR/$whitelist_name"
    [[ -f "$WHITELIST" ]] || WHITELIST="$WHITELIST.gz"
fi

for tool in STAR zcat gzip sha256sum; do
    command -v "$tool" >/dev/null || die "Required command not found: $tool"
done
star_version=$(STAR --version)
if [[ "$star_version" != "$EXPECTED_STAR_VERSION" ]]; then
    die "Expected STAR $EXPECTED_STAR_VERSION, found $star_version."
fi
[[ "$THREADS" =~ ^[1-9][0-9]*$ ]] || die "THREADS must be a positive integer."

# STAR takes comma-separated lanes per mate. Check each file before starting.
for lanes in "$R1_FASTQ" "$R2_FASTQ"; do
    [[ "$lanes" != ,* && "$lanes" != *, && "$lanes" != *,,* && "$lanes" != *$'\n'* ]] ||
        die "Each FASTQ list must contain one path per lane."
done
IFS=, read -r -a r1_files <<< "$R1_FASTQ"
IFS=, read -r -a r2_files <<< "$R2_FASTQ"
[[ ${#r1_files[@]} == ${#r2_files[@]} ]] || die "R1 and R2 lane counts differ."

index_files=()
for name in Genome SA SAindex genomeParameters.txt; do
    index_files+=("$STAR_INDEX_DIR/$name")
done
inputs=("${r1_files[@]}" "${r2_files[@]}" "$GTF_FILE" "$WHITELIST" "${index_files[@]}")
if [[ -n "${GENOME_FASTA:-}" ]]; then
    inputs+=("$GENOME_FASTA")
fi
for file in "${inputs[@]}"; do
    require_file "$file"
done

# Publish the sample directory only after STAR succeeds. Failed runs retain
# their logs in the sibling work directory printed below.
OUTPUT_DIR=${OUTPUT_DIR%/}
if [[ -e "$OUTPUT_DIR" ]] && ! [[ -d "$OUTPUT_DIR" && -z "$(ls -A -- "$OUTPUT_DIR")" ]]; then
    die "Output already exists: $OUTPUT_DIR. Choose an empty or new OUTPUT_DIR."
fi
mkdir -p -- "$(dirname "$OUTPUT_DIR")"
work_dir=$(mktemp -d -- "$OUTPUT_DIR.run.XXXXXXXX")
echo "Processing $SAMPLE_NAME with STAR $star_version in $work_dir"
echo "Recording SHA-256 checksums of the input files and core index files..."
sha256sum -- "${BASH_SOURCE[0]}" "${inputs[@]}" > "$work_dir/inputs.sha256"
# STAR includes the genomeGenerate invocation and index settings in this file.
cp -- "$STAR_INDEX_DIR/genomeParameters.txt" "$work_dir/index-parameters.txt"
{
    printf 'sample\t%s\nchemistry\t%s\nSTAR_version\t%s\n' "$SAMPLE_NAME" "$CHEMISTRY" "$star_version"
    printf 'working_directory\t%s\nreference_release\t%s\n' "$PWD" "${REFERENCE_RELEASE:-unspecified}"
    printf 'R1_lanes\t%s\nR2_lanes\t%s\nwhitelist_source\t%s\n' "$R1_FASTQ" "$R2_FASTQ" "$WHITELIST"
} > "$work_dir/run-info.tsv"

# --readFilesCommand decompresses FASTQs only. STARsolo reads a plain whitelist.
solo_whitelist=$WHITELIST
if [[ "$WHITELIST" == *.gz ]]; then
    solo_whitelist="$work_dir/whitelist.txt"
    gzip -dc -- "$WHITELIST" > "$solo_whitelist"
    require_file "$solo_whitelist"
fi

# STARsolo expects cDNA first and barcode/UMI second. STAR writes the exact
# command and effective settings to Log.out.
STAR \
    --runThreadN "$THREADS" \
    --genomeDir "$STAR_INDEX_DIR" \
    --readFilesIn "$R2_FASTQ" "$R1_FASTQ" \
    --readFilesCommand zcat \
    --sjdbGTFfile "$GTF_FILE" \
    --outFileNamePrefix "$work_dir/" \
    --outSAMtype BAM SortedByCoordinate \
    --soloType CB_UMI_Simple \
    --soloCBstart 1 \
    --soloCBlen 16 \
    --soloUMIstart 17 \
    --soloUMIlen "$UMI_LEN" \
    --soloCBwhitelist "$solo_whitelist" \
    --soloFeatures Gene \
    --soloUMIdedup 1MM_CR \
    --soloCellFilter EmptyDrops_CR

for matrix in raw filtered; do
    for file in matrix.mtx features.tsv barcodes.tsv; do
        [[ -f "$work_dir/Solo.out/Gene/$matrix/$file" ]] ||
            die "Missing $matrix/$file after STAR finished. Inspect $work_dir/Log.out."
    done
done
if [[ "$WHITELIST" == *.gz ]]; then
    rm -- "$solo_whitelist"
fi
mv -T -- "$work_dir" "$OUTPUT_DIR"
echo "Filtered matrix: $OUTPUT_DIR/Solo.out/Gene/filtered/"
echo "Raw matrix: $OUTPUT_DIR/Solo.out/Gene/raw/"
echo "$((SECONDS / 60)) minutes and $((SECONDS % 60)) seconds elapsed"
