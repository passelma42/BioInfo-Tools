# GeSeq plastome annotation QC script (v2.2)

This is a readability-focused restructuring of the working v2.1 script. The analysis remains a quick screening step before Geneious, not a source of phylogeny-ready CDS.

## Script sections

1. Help and arguments
2. Prepare files and normalize CRLF
3. Detect assembly layout
4. Validate sequence IDs and coordinates
5. Calculate gene-name inventories and source counts
6. Generate Geneious checklist
7. Write concise QC report, including scaffold-length warning
8. Optional detailed reports
9. Main workflow

## Usage

```bash
chmod +x plastome_annotation_qc-v2.2.sh
./plastome_annotation_qc-v2.2.sh --input GeSeqjob-P164_GFF3+FASTA.gff3 --outdir annotation-qc
./plastome_annotation_qc-v2.2.sh --input corrected-GLOBAL.gff3 --mode scaffolds --detailed --outdir annotation-qc
```

## Complete script

```bash
#!/usr/bin/env bash
# =============================================================================
# CeMoFE | GeSeq plastome annotation QC | v2.2
# =============================================================================
# PURPOSE
#   Screen a combined GeSeq GFF3+FASTA file before reviewing GenBank gene
#   models in Geneious. Generate concise gene-name inventories and a checklist.
#   Do NOT treat the output as validated phylogenetic sequences.
#
# WORKFLOW
#   1. Parse options and prepare output directory.
#   2. Split the combined file; normalize CRLF in working copies.
#   3. Detect one-sequence versus multi-scaffold input.
#   4. Check exact sequence IDs and annotation coordinate bounds.
#   5. Count distinct gene names and CDS features per annotation source.
#   6. Write a short Geneious checklist and QC summary.
#   7. Optionally write detailed per-scaffold and feature statistics.
#
# SAFETY
#   Original input is never modified. Scaffold identifiers are NEVER
#   automatically repaired. A mismatch stops before QC (exit code 2).
# =============================================================================
set -euo pipefail
export LC_ALL=C

# =============================================================================
# 1. Help, error handling and arguments
# =============================================================================
usage() {
    cat <<'HELP'
Usage:
  plastome_annotation_qc-v2.2.sh --input FILE [options]

Options:
  --input FILE       Combined GeSeq GFF3+FASTA file (required)
  --mode MODE        auto (default), circular (one record), scaffolds (>1)
  --outdir DIR       Output directory (default: annotation-qc)
  --detailed         Also generate feature counts and per-scaffold summary
  -h, --help         Show this help

Examples:
  ./plastome_annotation_qc-v2.2.sh --input GeSeqjob-P164_GFF3+FASTA.gff3
  ./plastome_annotation_qc-v2.2.sh --input corrected-GLOBAL.gff3 \
      --mode scaffolds --detailed --outdir P23-166_QC

The original GeSeq file remains unchanged. Sequence-ID mismatches cause
an error report and exit code 2. No CDS/protein FASTA is generated.
HELP
}
fail() { printf 'ERROR: %s\n' "$*" >&2; exit 1; }

INPUT=''
MODE='auto'
OUTDIR='annotation-qc'
DETAILED=0

parse_arguments() {
    while (($#)); do
        case "$1" in
            --input|--mode|--outdir)
                (($# >= 2)) || fail "Missing value after $1"
                case "$1" in
                    --input) INPUT=$2 ;;
                    --mode) MODE=$2 ;;
                    --outdir) OUTDIR=$2 ;;
                esac
                shift 2 ;;
            --detailed) DETAILED=1; shift ;;
            -h|--help) usage; exit 0 ;;
            -mode) fail 'Use --mode (two ASCII hyphens)' ;;
            *) fail "Unknown argument '$1'; see --help" ;;
        esac
    done
    [[ -n "$INPUT" && -f "$INPUT" ]] || fail 'Use --input with an existing combined GFF3+FASTA file'
    case "$MODE" in auto|circular|scaffolds) ;; *) fail "Invalid --mode: $MODE" ;; esac
    [[ -n "$OUTDIR" && "$OUTDIR" != '/' ]] || fail 'Unsafe output directory'
}

# =============================================================================
# 2. Prepare paths and split the combined GeSeq file
# =============================================================================
prepare_files() {
    mkdir -p "$OUTDIR"
    INPUT=$(cd "$(dirname "$INPUT")" && pwd -P)/$(basename "$INPUT")
    OUTDIR=$(cd "$OUTDIR" && pwd -P)
    GFF="$OUTDIR/annotation.gff3"
    FASTA="$OUTDIR/sequences.fasta"
    [[ "$INPUT" != "$GFF" && "$INPUT" != "$FASTA" ]] || fail 'Input path conflicts with generated working file'

    # Remove Windows CR only from generated working copies.
    # Stop the GFF section at ##FASTA and omit that directive from FASTA.
    awk '{sub(/\r$/,"")} /^##FASTA[[:space:]]*$/ {exit} {print}' "$INPUT" > "$GFF"
    awk '{sub(/\r$/,"")} /^##FASTA[[:space:]]*$/ {inside=1;next} inside {print}' "$INPUT" > "$FASTA"
    [[ -s "$GFF" && -s "$FASTA" ]] || fail 'Missing GFF annotations or ##FASTA section'
}

# =============================================================================
# 3. Detect assembly layout (not independent circularity verification)
# =============================================================================
detect_layout() {
    NSEQ=$(awk '/^>/{n++} END{print n+0}' "$FASTA")
    ((NSEQ > 0)) || fail 'No FASTA records found'
    LAYOUT='single_sequence'
    ((NSEQ > 1)) && LAYOUT='scaffolds'
    if [[ "$MODE" == circular && $NSEQ -ne 1 ]] ||
       [[ "$MODE" == scaffolds && $NSEQ -le 1 ]]; then
        fail "Mode $MODE conflicts with $NSEQ FASTA records"
    fi
}

# =============================================================================
# 4. Safety gate: exact seqid matching and valid GFF coordinates
# =============================================================================
validate_sequence_ids() {
    awk -F '\t' '!/^#/ && NF==9 {print $1}' "$GFF" | sort -u > "$OUTDIR/gff.seqids"
    awk '/^>/{id=substr($0,2);sub(/[ \t].*/,"",id);print id}' "$FASTA" | sort -u > "$OUTDIR/fasta.seqids"
    comm -23 "$OUTDIR/gff.seqids" "$OUTDIR/fasta.seqids" > "$OUTDIR/gff_only.seqids"
    comm -13 "$OUTDIR/gff.seqids" "$OUTDIR/fasta.seqids" > "$OUTDIR/fasta_only.seqids"

    if [[ -s "$OUTDIR/gff_only.seqids" || -s "$OUTDIR/fasta_only.seqids" ]]; then
        {
            echo '======================================'
            echo 'SEQID VALIDATION FAILED'
            echo '======================================'
            echo 'GFF-only IDs:'; cat "$OUTDIR/gff_only.seqids"
            echo; echo 'FASTA-only IDs:'; cat "$OUTDIR/fasta_only.seqids"
            echo; echo 'MANUAL CORRECTION REQUIRED:'
            echo '1. Make a COPY of the original combined GFF3+FASTA.'
            echo '2. Verify each possible scaffold pairing using GetOrganelle.'
            echo '3. Correct only the confirmed FASTA header ID to equal GFF column 1.'
            echo '4. Do NOT change nucleotide bases, annotation coordinates, or unrelated IDs.'
            echo '5. Rerun with --input pointing to the corrected combined file.'
            echo 'No identifier is changed automatically.'
        } > "$OUTDIR/seqid_validation_error.txt"
        printf 'ERROR: Sequence IDs differ. See %s/seqid_validation_error.txt\n' "$OUTDIR" >&2
        exit 2
    fi
    rm -f "$OUTDIR/seqid_validation_error.txt" "$OUTDIR/gff_only.seqids" "$OUTDIR/fasta_only.seqids"
}

validate_coordinates() {
    # Calculate each FASTA record length; verify every annotation interval.
    awk '/^>/{if(id!="")print id"\t"len;id=substr($0,2);sub(/[ \t].*/,"",id);len=0;next}
         {gsub(/[ \t]/,"",$0);len+=length($0)}
         END{if(id!="")print id"\t"len}' "$FASTA" > "$OUTDIR/sequence_lengths.tsv"

    awk -F '\t' 'NR==FNR{len[$1]=$2;next}
         /^#/{next}
         NF!=9 || $4!~/^[0-9]+$/ || $5!~/^[0-9]+$/ ||
         $4<1 || $5<$4 || $5>len[$1] {
             print "Invalid GFF interval: "$0 > "/dev/stderr"; bad=1
         }
         END{exit bad}' "$OUTDIR/sequence_lengths.tsv" "$GFF" || fail 'Invalid GFF coordinates; QC stopped'
}

# =============================================================================
# 5. Gene-name inventories and annotation-source counts
# =============================================================================
write_gene_inventory() {
    local type=$1 label=$2
    # Column 3 is feature type; column 9 contains semicolon-separated attributes.
    # Count distinct gene= VALUES, not biological loci or gene copies.
    awk -F '\t' -v t="$type" '$3==t {
        n=split($9,a,";")
        for(i=1;i<=n;i++) if(a[i]~/^gene=/) print substr(a[i],6)
    }' "$GFF" | sort -u > "$OUTDIR/unique_${label}_genes.txt"
}

collect_statistics() {
    write_gene_inventory CDS cds
    write_gene_inventory tRNA trna
    write_gene_inventory rRNA rrna

    CDS=$(wc -l < "$OUTDIR/unique_cds_genes.txt")
    TRNA=$(wc -l < "$OUTDIR/unique_trna_genes.txt")
    RRNA=$(wc -l < "$OUTDIR/unique_rrna_genes.txt")
    TOTAL=$(awk -F '\t' '{n+=$2} END{print n+0}' "$OUTDIR/sequence_lengths.tsv")
    NS=$(awk '!/^>/{n+=gsub(/[Nn]/,"")} END{print n+0}' "$FASTA")

    # One CDS feature may be one exon; multiple annotators may overlap.
    awk -F '\t' '$3=="CDS" {n[$2]++}
         END{for(k in n)print k"\t"n[k]}' "$GFF" | sort > "$OUTDIR/cds_by_source.tsv"

    # Compare names to Chloë, without calling the extra predictions false.
    awk -F '\t' '$3=="tRNA" && $2=="Chloe" {
        n=split($9,a,";")
        for(i=1;i<=n;i++) if(a[i]~/^gene=/) print substr(a[i],6)
    }' "$GFF" | sort -u > "$OUTDIR/chloe_trna_names.txt"
    comm -23 "$OUTDIR/unique_trna_genes.txt" "$OUTDIR/chloe_trna_names.txt" > "$OUTDIR/trna_names_not_in_chloe.txt"
    EXTRA=$(wc -l < "$OUTDIR/trna_names_not_in_chloe.txt")
}

# =============================================================================
# 6. Concise Geneious checklist
# =============================================================================
write_geneious_checklist() {
    {
        echo 'GENEIOUS REVIEW CHECKLIST'
        echo '[ ] Review gene models and translations for selected phylogenetic markers.'
        if grep -Fxq 'rps12' "$OUTDIR/unique_cds_genes.txt"; then
            echo '[ ] Check rps12 trans-splicing.'
        fi
        if grep -Fxq 'clpP1' "$OUTDIR/unique_cds_genes.txt"; then
            echo '[ ] Check clpP1 exon structure and translation.'
        fi
        if ((EXTRA > 0)); then
            echo "[ ] Review $EXTRA tRNA names not reported by Chloe (trna_names_not_in_chloe.txt)."
        fi
        if [[ "$LAYOUT" == scaffolds ]]; then
            echo '[ ] Review scaffold overlaps, alternatives, IR structure and missing regions.'
        fi
        echo '[ ] Export manually validated genes from the matching GeSeq GenBank in Geneious.'
    } > "$OUTDIR/geneious_review.txt"
}

# =============================================================================
# 7. Concise report with scaffold/IR interpretation warning
# =============================================================================
write_summary() {
    {
        echo '============================================='
        echo 'PLASTOME ANNOTATION QC SUMMARY'
        echo '============================================='
        printf 'Input: %s\nAssembly layout: %s (%s FASTA records)\n' "$INPUT" "$LAYOUT" "$NSEQ"

        if [[ "$LAYOUT" == scaffolds ]]; then
            printf 'Sum of scaffold lengths: %s bp\n' "$TOTAL"
            cat <<'WARN'
WARNING: This is NOT an estimate of biological plastome length.
Scaffolds may overlap or represent repeats or alternative assembly paths.
The IR structure may be unresolved. Do not automatically subtract an IR
copy: a complete plastome normally contains both biological IR copies.
GeSeq annotation does not deduplicate scaffold sequences.
WARN
        else
            printf 'Single-sequence length: %s bp\n' "$TOTAL"
            echo 'Circularity is not independently verified by this script.'
        fi

        printf 'Ambiguous N bases: %s\n' "$NS"
        printf '\nGENE-NAME INVENTORY (unverified):\n  CDS: %s\n  tRNA: %s\n  rRNA: %s\n' "$CDS" "$TRNA" "$RRNA"
        echo; echo 'CDS FEATURES BY ANNOTATOR:'
        sed 's/^/  /' "$OUTDIR/cds_by_source.tsv"
        echo; echo 'ITEMS FOR GENEIOUS REVIEW:'
        if ((EXTRA > 0)); then
            echo "  $EXTRA tRNA names absent from Chloe predictions."
        else
            echo '  No additional tRNA names outside Chloe predictions.'
        fi
        grep -Fxq 'rps12' "$OUTDIR/unique_cds_genes.txt" && echo '  rps12: review trans-splicing.' || true
        grep -Fxq 'clpP1' "$OUTDIR/unique_cds_genes.txt" && echo '  clpP1: review exon model.' || true
        [[ "$LAYOUT" == scaffolds ]] && echo '  Fragmented assembly: structural completeness unresolved.'

        echo; echo 'ASSESSMENT:'
        if ((CDS >= 75 && CDS <= 90)); then
            echo '  CDS gene-name inventory broadly plausible for an angiosperm.'
        else
            echo '  CDS inventory outside typical range; inspect.'
        fi
        if ((RRNA == 4)); then echo '  Four distinct rRNA names identified.'
        else echo '  rRNA inventory needs review.'; fi
        if ((NS == 0)); then echo '  No N bases detected.'
        else echo '  Ambiguous N bases present.'; fi
        echo '  Gene inventory does not prove assembly completeness.'
        echo; echo 'Next: open the corresponding GeSeq GenBank in Geneious.'
        echo '============================================='
    } > "$OUTDIR/annotation_summary.txt"
}

# =============================================================================
# 8. Optional detailed reports
# =============================================================================
write_detailed_reports() {
    ((DETAILED)) || return 0
    awk -F '\t' '!/^#/ {n[$3]++} END{for(k in n)print k"\t"n[k]}' "$GFF" | sort > "$OUTDIR/feature_counts.tsv"

    # Per-scaffold raw feature counts and distinct gene-name counts.
    awk -F '\t' '
        NR==FNR {len[$1]=$2; ids[++n]=$1; next}
        !/^#/ && ($3=="CDS" || $3=="tRNA" || $3=="rRNA") {
            f[$1 SUBSEP $3]++
            m=split($9,a,";")
            for(i=1;i<=m;i++) if(a[i]~/^gene=/) {
                g[$1 SUBSEP $3 SUBSEP substr(a[i],6)]=1
                break
            }
        }
        END {
            print "scaffold\tlength_bp\tCDS_features\tCDS_names\ttRNA_features\ttRNA_names\trRNA_features\trRNA_names"
            for(i=1;i<=n;i++) {
                s=ids[i]; delete c
                for(k in g) {split(k,p,SUBSEP);if(p[1]==s)c[p[2]]++}
                print s"\t"len[s]"\t"(f[s SUBSEP "CDS"]+0)"\t"(c["CDS"]+0)"\t"(f[s SUBSEP "tRNA"]+0)"\t"(c["tRNA"]+0)"\t"(f[s SUBSEP "rRNA"]+0)"\t"(c["rRNA"]+0)
            }
        }
    ' "$OUTDIR/sequence_lengths.tsv" "$GFF" > "$OUTDIR/per_scaffold_summary.tsv"
}

# =============================================================================
# 9. Main workflow: execute stages in dependency order
# =============================================================================
main() {
    parse_arguments "$@"
    prepare_files
    detect_layout
    validate_sequence_ids
    validate_coordinates
    collect_statistics
    write_geneious_checklist
    write_summary
    write_detailed_reports
    cat "$OUTDIR/annotation_summary.txt"
    printf 'Reports: %s\n' "$OUTDIR"
}
main "$@"
```
