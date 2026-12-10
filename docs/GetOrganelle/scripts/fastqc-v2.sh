#!/usr/bin/env bash
# =============================================================================
# CeMoFE | FASTQ quality assessment with FastQC and MultiQC
# =============================================================================
# PURPOSE
#   Run FastQC on FASTQ files and combine results with MultiQC.
#   This is QC only: no reads are modified or filtered.
#
# WORKFLOW
#   1. Parse options and check tools.
#   2. Discover FASTQ inputs and prepare output folders.
#   3. Run FastQC with bounded parallelism.
#   4. Aggregate results using MultiQC if all FastQC jobs succeed.
# =============================================================================
set -euo pipefail

# =============================================================================
# 1. User settings and help
# =============================================================================
INPUT_DIR='/home/passelma/project/getorganelle-intro/raw_reads'
FASTQC_DIR='/home/passelma/project/getorganelle-intro/qc_raw'
MULTIQC_DIR='/home/passelma/project/getorganelle-intro/multiqc_raw'
JOBS=8
THREADS=2

usage() {
    cat <<'HELP'
Usage: fastqc-v2.sh [--input-dir DIR] [--fastqc-dir DIR] [--multiqc-dir DIR]
                     [--jobs N] [--threads N]

Runs FastQC on *.fastq.gz and aggregates the reports with MultiQC.
Input FASTQ files are never changed. Existing report files are not overwritten.

Options:
  --input-dir DIR    Input FASTQ directory
  --fastqc-dir DIR   FastQC output directory
  --multiqc-dir DIR  MultiQC output directory
  --jobs N          Concurrent FastQC processes (default 8)
  --threads N       Threads per FastQC process (default 2)
  -h, --help        Help
HELP
}
fail() { printf 'ERROR: %s\n' "$*" >&2; exit 1; }
while (($#)); do
    case "$1" in
        --input-dir|--fastqc-dir|--multiqc-dir|--jobs|--threads)
            (($# >= 2)) || fail "Missing value for $1"
            case "$1" in
                --input-dir) INPUT_DIR=$2 ;;
                --fastqc-dir) FASTQC_DIR=$2 ;;
                --multiqc-dir) MULTIQC_DIR=$2 ;;
                --jobs) JOBS=$2 ;;
                --threads) THREADS=$2 ;;
            esac
            shift 2 ;;
        -h|--help) usage; exit 0 ;;
        *) fail "Unknown option $1" ;;
    esac
done

# =============================================================================
# 2. Check dependencies and prepare directories
# =============================================================================
command -v fastqc >/dev/null || fail 'fastqc not found in PATH'
command -v multiqc >/dev/null || fail 'multiqc not found in PATH'
[[ $JOBS =~ ^[1-9][0-9]*$ && $THREADS =~ ^[1-9][0-9]*$ ]] || fail 'jobs and threads must be positive integers'
[[ -d "$INPUT_DIR" ]] || fail "Input directory not found: $INPUT_DIR"
mkdir -p "$FASTQC_DIR" "$MULTIQC_DIR"
INPUT_DIR=$(cd "$INPUT_DIR" && pwd -P)
FASTQC_DIR=$(cd "$FASTQC_DIR" && pwd -P)
MULTIQC_DIR=$(cd "$MULTIQC_DIR" && pwd -P)
[[ "$INPUT_DIR" != "$FASTQC_DIR" && "$INPUT_DIR" != "$MULTIQC_DIR" ]] || fail 'Input and report directories must differ'

# =============================================================================
# 3. Discover FASTQ files and prevent report overwrites
# =============================================================================
shopt -s nullglob
FASTQ_FILES=("$INPUT_DIR"/*.fastq.gz)
((${#FASTQ_FILES[@]} > 0)) || fail "No *.fastq.gz files in $INPUT_DIR"
[[ ! -e "$MULTIQC_DIR/multiqc_report.html" ]] || fail 'Existing MultiQC report would be overwritten; choose another --multiqc-dir'
for fastq in "${FASTQ_FILES[@]}"; do
    name=$(basename "$fastq" .fastq.gz)
    [[ ! -e "$FASTQC_DIR/${name}_fastqc.html" && ! -e "$FASTQC_DIR/${name}_fastqc.zip" ]] || fail "Existing FastQC output for $name; choose another --fastqc-dir"
done

# =============================================================================
# 4. Run FastQC on all inputs
# =============================================================================
run_fastqc() {
    local fastq=$1
    printf 'FastQC: %s\n' "$(basename "$fastq")"
    fastqc --threads "$THREADS" --outdir "$FASTQC_DIR" "$fastq"
}
pids=()
failures=0
for fastq in "${FASTQ_FILES[@]}"; do
    run_fastqc "$fastq" &
    pids+=("$!")
    if ((${#pids[@]} >= JOBS)); then
        if ! wait "${pids[0]}"; then failures=$((failures+1)); fi
        pids=("${pids[@]:1}")
    fi
done
for pid in "${pids[@]}"; do
    if ! wait "$pid"; then failures=$((failures+1)); fi
done
((failures == 0)) || fail "$failures FastQC process(es) failed; MultiQC was not run"

# =============================================================================
# 5. Aggregate FastQC results and print summary
# =============================================================================
multiqc "$FASTQC_DIR" --outdir "$MULTIQC_DIR"
printf 'FASTQ files: %d\nFastQC results: %s\nMultiQC results: %s\n' "${#FASTQ_FILES[@]}" "$FASTQC_DIR" "$MULTIQC_DIR"
