# Paired-end read preprocessing with fastp

## Purpose

Clean paired-end reads, trim low-quality ends, detect adapters, and produce per-sample HTML/JSON reports.

## Structure

| Section | Purpose |
|---|---|
| 1 | Settings and help |
| 2 | Dependency and path validation |
| 3 | FASTQ mate-pair discovery |
| 4 | Single-sample fastp processing |
| 5 | Bounded parallel execution and summary |

## Usage

```bash
chmod +x fastp-v2.sh
./fastp-v2.sh \
  --input-dir /home/passelma/project/getorganelle-intro/raw_reads \
  --output-dir /home/passelma/project/getorganelle-intro/cleaned_reads \
  --report-dir /home/passelma/project/getorganelle-intro/fastp_reports \
  --jobs 8 --threads 2
```

View options:

```bash
./fastp-v2.sh --help
```

## Inputs, outputs and safety

The script expects `SAMPLE_1.fastq.gz` and `SAMPLE_2.fastq.gz`. It refuses incomplete pairs and does not overwrite existing results. The original quality and length thresholds (Phred 20; 50 bp minimum) are retained. These are workflow settings, not universally optimal thresholds.

Both scripts preserve their input files. `--jobs` controls concurrent samples/files and `--threads` controls threads per process; the approximate requested CPU concurrency is their product. Select values appropriate for the server.

## Full annotated Bash script

Save the code below as `fastp-v2.sh`.

```bash
#!/usr/bin/env bash
# =============================================================================
# CeMoFE | Paired-end FASTQ preprocessing with fastp
# =============================================================================
# PURPOSE
#   Discover matching *_1.fastq.gz / *_2.fastq.gz pairs, clean each pair,
#   and write separate HTML/JSON reports. No original reads are modified.
#
# WORKFLOW
#   1. Parse settings and check dependencies.
#   2. Validate input/output paths and discover pairs.
#   3. Run fastp for each pair, with controlled parallelism.
#   4. Report success/failure for every sample.
# =============================================================================
set -euo pipefail

# =============================================================================
# 1. User settings and help
# =============================================================================
INPUT_DIR='/home/passelma/project/getorganelle-intro/raw_reads'
OUTPUT_DIR='/home/passelma/project/getorganelle-intro/cleaned_reads'
REPORT_DIR='/home/passelma/project/getorganelle-intro/fastp_reports'
JOBS=8
THREADS=2

usage() {
    cat <<'HELP'
Usage: fastp-v2.sh [--input-dir DIR] [--output-dir DIR] [--report-dir DIR]
                   [--jobs N] [--threads N]

Input: paired files named SAMPLE_1.fastq.gz and SAMPLE_2.fastq.gz.
Output: SAMPLE_clean_1.fastq.gz, SAMPLE_clean_2.fastq.gz, HTML and JSON.
Original FASTQ files are never changed. Existing output files are not overwritten.

Options:
  --input-dir DIR    Raw FASTQ directory
  --output-dir DIR   Cleaned FASTQ directory
  --report-dir DIR   fastp HTML/JSON report directory
  --jobs N          Concurrent samples (default 8)
  --threads N       Threads per fastp process (default 2)
  -h, --help        Help
HELP
}
fail() { printf 'ERROR: %s\n' "$*" >&2; exit 1; }
while (($#)); do
    case "$1" in
        --input-dir|--output-dir|--report-dir|--jobs|--threads)
            (($# >= 2)) || fail "Missing value for $1"
            case "$1" in
                --input-dir) INPUT_DIR=$2 ;;
                --output-dir) OUTPUT_DIR=$2 ;;
                --report-dir) REPORT_DIR=$2 ;;
                --jobs) JOBS=$2 ;;
                --threads) THREADS=$2 ;;
            esac
            shift 2 ;;
        -h|--help) usage; exit 0 ;;
        *) fail "Unknown option $1" ;;
    esac
done

# =============================================================================
# 2. Validate dependencies, settings and paths
# =============================================================================
command -v fastp >/dev/null || fail 'fastp not found in PATH'
[[ $JOBS =~ ^[1-9][0-9]*$ && $THREADS =~ ^[1-9][0-9]*$ ]] || fail 'jobs and threads must be positive integers'
[[ -d "$INPUT_DIR" ]] || fail "Input directory not found: $INPUT_DIR"
mkdir -p "$OUTPUT_DIR" "$REPORT_DIR"
INPUT_DIR=$(cd "$INPUT_DIR" && pwd -P)
OUTPUT_DIR=$(cd "$OUTPUT_DIR" && pwd -P)
REPORT_DIR=$(cd "$REPORT_DIR" && pwd -P)
[[ "$INPUT_DIR" != "$OUTPUT_DIR" && "$INPUT_DIR" != "$REPORT_DIR" ]] || fail 'Input and output/report directories must differ'

# =============================================================================
# 3. Discover read pairs and reject incomplete samples
# =============================================================================
shopt -s nullglob
R1_FILES=("$INPUT_DIR"/*_1.fastq.gz)
((${#R1_FILES[@]} > 0)) || fail "No *_1.fastq.gz files found in $INPUT_DIR"
for r1 in "${R1_FILES[@]}"; do
    r2=${r1%_1.fastq.gz}_2.fastq.gz
    [[ -f "$r2" ]] || fail "Missing mate for $(basename "$r1"): $(basename "$r2")"
done
for r2 in "$INPUT_DIR"/*_2.fastq.gz; do
    [[ -f "${r2%_2.fastq.gz}_1.fastq.gz" ]] || fail "Missing mate for $(basename "$r2")"
done

# =============================================================================
# 4. Clean a single paired-end sample
# =============================================================================
run_sample() {
    local r1=$1 sample r2 out1 out2 html json
    sample=$(basename "${r1%_1.fastq.gz}")
    r2="$INPUT_DIR/${sample}_2.fastq.gz"
    out1="$OUTPUT_DIR/${sample}_clean_1.fastq.gz"
    out2="$OUTPUT_DIR/${sample}_clean_2.fastq.gz"
    html="$REPORT_DIR/${sample}.html"
    json="$REPORT_DIR/${sample}.json"

    # Avoid accidental overwriting of previous runs.
    for file in "$out1" "$out2" "$html" "$json"; do
        [[ ! -e "$file" ]] || { printf 'ERROR: output exists: %s\n' "$file" >&2; return 1; }
    done
    printf 'Processing %s\n' "$sample"
    fastp \
        -i "$r1" -I "$r2" \
        -o "$out1" -O "$out2" \
        --detect_adapter_for_pe \
        --cut_front --cut_tail \
        --qualified_quality_phred 20 \
        --length_required 50 \
        --thread "$THREADS" \
        --html "$html" --json "$json"
}

# =============================================================================
# 5. Run with bounded parallelism and summarize results
# =============================================================================
# Bash job control is used instead of GNU parallel, avoiding quoting issues
# with filenames and exporting shell functions to subprocesses.
pids=()
failures=0
for r1 in "${R1_FILES[@]}"; do
    run_sample "$r1" &
    pids+=("$!")
    if ((${#pids[@]} >= JOBS)); then
        if ! wait "${pids[0]}"; then failures=$((failures+1)); fi
        pids=("${pids[@]:1}")
    fi
done
for pid in "${pids[@]}"; do
    if ! wait "$pid"; then failures=$((failures+1)); fi
done
printf 'Samples: %d | Failed: %d\nCleaned reads: %s\nReports: %s\n' "${#R1_FILES[@]}" "$failures" "$OUTPUT_DIR" "$REPORT_DIR"
((failures == 0)) || exit 1
```
