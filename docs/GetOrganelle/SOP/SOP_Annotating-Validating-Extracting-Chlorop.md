# SOP: Annotating, Validating and Extracting Chloroplast Genes from GeSeq  

| Field | Details |
|---|---|
| Scope | Land-plant plastomes, including complete and scaffolded GetOrganelle assemblies |
| Workflow | GetOrganelle → GeSeq → QC screening → Geneious validation → curated FASTA |
| Main QC input | GeSeq combined `GFF3 + FASTA` file |
| Manual validation input | Corresponding GeSeq GenBank (`.gb` or `.gbff`) |
| QC script | `plastome_annotation_qc-v2.2.sh` |
| Status | Revised technical SOP; validate Geneious menu labels and local software versions |

## 1. Purpose and principles  

This SOP covers preparing GetOrganelle plastid assemblies, annotating them with GeSeq, checking the GFF3 annotations, identifying discrepancies and using Geneious to export validated genes for barcoding, phylogenetics and comparative analyses.

**Division of responsibilities:**

- **GetOrganelle** reconstructs sequences and assembly graphs.
- **GeSeq** predicts genes using reference similarity and complementary annotators.
- **The Bash QC script** screens gene-name inventories, source redundancy, ambiguous bases and assembly layout.
- **Geneious** is used to inspect gene models, verify CDS translations and export curated sequences.

**Never equate** a GFF3 feature count with the number of biological genes; a unique gene *name* is also not a verified gene locus or copy count. No automated QC statistic alone proves that an assembly is complete, circular or biologically correct.

## 2. Software and installation

| Tool | Purpose | Required for routine QC? |
|---|---|---|
| GetOrganelle | Assembly | Upstream |
| GeSeq | Annotation | Web service |
| Bash, AWK, `grep`, `sort`, `comm` | QC and diagnostics | Yes |
| Geneious | Manual gene-model validation and FASTA export | Yes for final curated markers |
| SeqKit | Optional FASTA inspection | No |
| gffread | Optional diagnostic extraction only | No |

Optional Conda installation:

```bash
conda install -c bioconda seqkit gffread
seqkit version
gffread --version
```

On Ubuntu/Debian, `gffread` can also be installed with `sudo apt install gffread`. The **v2.2 QC script does not need gffread**.

## 3. Input and output files

### 3.1 GetOrganelle input for GeSeq

Prefer a validated complete path sequence:

```text
embplant_pt.K105.complete.graph1.1.path_sequence.fasta
```

If a complete path is unavailable, use the scaffold output:

```text
embplant_pt.K105.scaffolds.graph1.1.path_sequence.fasta
```

For scaffolded assemblies, retain the original assembly graph and paths. Do not assume the sum of scaffold lengths is the biological plastome length.

### 3.2 GeSeq outputs to archive

| File | Use |
|---|---|
| `*_GFF3 + FASTA.gff3` | Combined annotations and sequences; **only required input to QC script** |
| `*_GenBank.gb` / `*_GLOBAL_multi-GenBank.gbff` | Manual inspection and final gene extraction in Geneious |
| `*_GFF3.gff3` | Standalone annotation reference |
| `*_GBSON.json` | Optional machine-readable annotation archive |
| Individual annotator reports | Optional troubleshooting of conflicting predictions |

For a fragmented assembly, use the **GLOBAL multi-GFF3+FASTA** to assess all scaffolds together; retain individual scaffold annotations for follow-up.

## 4. Recommended GeSeq annotation

### 4.1 Basic configuration

1. Upload the GetOrganelle FASTA.
2. Set genome type to **Plastid (land plants)**.
3. Set topology to **Circular** only if supported by assembly evidence; use **Linear** for fragmented scaffolds.
4. Enable IR annotation and trans-spliced `rps12` annotation when applicable.
5. Request GenBank and GFF3+FASTA outputs.

### 4.2 Complementary annotation methods

| Method | Role | Practical recommendation |
|---|---|---|
| Chloë | Plastid gene models, CDS, tRNA and rRNA | Enable CDS, tRNA and rRNA |
| BLATX | Protein-coding gene homology | Use appropriate land-plant CDS references |
| BLATN | RNA/DNA reference similarity | Useful for corroborating rRNA and tRNA |
| ARAGORN | tRNA detection | Enable; inspect low-scoring predictions rather than accepting them automatically |
| tRNAscan-SE | Independent tRNA prediction | Enable as complementary evidence |
| MFannot | Additional organellar annotation | Not necessary for routine angiosperm plastomes; availability varies |
| ARWEN | Mainly mitochondrial tRNA prediction | Usually not applicable to plastid settings |

For ARAGORN, the original workflow considered **allow overlaps**, **fix introns** and **report low-scoring tRNAs**, with default maximum intron length unless known loci are missed. Treat low-scoring and overlapping calls as review candidates. For BLAT, identity thresholds around 90–95% were explored in this project, but these are **not universal defaults**: stringent thresholds may miss divergent genes. Adjust to taxonomic distance and inspect the results.

**Recommended strategy:** run relevant tools together once, preserve all their annotations and resolve disagreements during curation. Do not search for a nonexistent universal “keep best annotation only” setting, and do not blindly prefer one annotator for every feature.

## 5. Prepare and understand the combined GFF3+FASTA

A combined GeSeq export has nine-column GFF3 records followed by a `##FASTA` directive and sequence records.

### 5.1 GFF3 columns

| # | Column | Meaning | Example | Use |
|---:|---|---|---|---|
| 1 | `seqid` | Scaffold/sequence identifier | `scaffold_1` | Link annotation to FASTA record |
| 2 | `source` | Annotator | `Chloe`, `blatX` | Compare methods |
| 3 | `type` | Feature class | `gene`, `CDS`, `tRNA`, `rRNA`, `exon`, `intron` | Filter features |
| 4 | `start` | 1-based start | `7594` | Genomic coordinates |
| 5 | `end` | Inclusive end | `8132` | Genomic coordinates |
| 6 | `score` | Source-specific score or `.` | `100.0` | Context, not a universal confidence score |
| 7 | `strand` | Orientation | `+` or `-` | Correct sequence orientation |
| 8 | `phase` | CDS phase (`0`, `1`, `2` or `.`) | `1` | Offset to the next complete codon in the biological 5-prime direction; not a gene-wide reading-frame number |
| 9 | `attributes` | Semicolon-delimited metadata | `ID=...;Parent=...;gene=ndhA` | Names and feature relationships |

Metadata directives such as `##gff-version 3` and `##sequence-region` are not annotation records. After `##FASTA`, lines are sequence data, not GFF3 features.

### 5.2 Manual extraction, only when needed

The QC script performs this automatically. For troubleshooting:

```bash
# Extract the sequence section from a combined GeSeq export.
awk '/^##FASTA[[:space:]]*$/ {f=1; next} f {print}' 'GeSeq_GFF3+FASTA.gff3' > sequences.fasta

# Extract the annotation section.
awk '/^##FASTA[[:space:]]*$/ {exit} {print}' 'GeSeq_GFF3+FASTA.gff3' > annotation.gff3
```

GeSeq GLOBAL scaffold exports may contain mismatched identifiers (e.g. `%28circular%29` versus `(circular)` or ASCII hyphens versus Unicode dashes). Never automatically guess scaffold pairings.

## 6. Run the v2.2 QC script

Place `plastome_annotation_qc-v2.2.sh` alongside the data or use its absolute path:

```bash
chmod +x plastome_annotation_qc-v2.2.sh
./plastome_annotation_qc-v2.2.sh --help
```

### 6.1 Script structure and execution order

The v2.2 script is organized into nine documented stages. It performs **screening**, not automatic gene curation.

| Stage | Function | What it does |
|---:|---|---|
| 1 | `parse_arguments()` | Reads `--input`, `--mode`, `--outdir`, `--detailed`, and help options. |
| 2 | `prepare_files()` | Extracts `annotation.gff3` and `sequences.fasta`; normalizes CRLF only in working copies. |
| 3 | `detect_layout()` | Distinguishes a single FASTA record from multiple scaffolds; does not establish circularity. |
| 4 | `validate_sequence_ids()` and `validate_coordinates()` | Stops on unmatched sequence identifiers or out-of-range annotations. |
| 5 | `collect_statistics()` | Creates distinct CDS/tRNA/rRNA name inventories and CDS feature counts per source. |
| 6 | `write_geneious_checklist()` | Produces a short list of manual review tasks. |
| 7 | `write_summary()` | Writes the concise QC report, including the scaffold-length and IR warning. |
| 8 | `write_detailed_reports()` | Optionally creates feature and per-scaffold tables. |
| 9 | `main()` | Calls the stages in a safe order. |

**Default output:** `annotation_summary.txt`, `geneious_review.txt`, the gene-name inventories, `cds_by_source.tsv`, and working GFF3/FASTA files. Use `--detailed` for `feature_counts.tsv` and `per_scaffold_summary.tsv`.

The corresponding fully annotated script is maintained separately as `GeSeq_QC_Script_v2.2_Annotated.md`; run the `.sh` executable rather than copying code from a rendered document.

### 6.2 Single sequence: P23-164

```bash
./plastome_annotation_qc-v2.2.sh \
  --input GeSeqjob-P164_GFF3+FASTA.gff3 \
  --mode auto \
  --outdir annotation-qc-v2.2
```

`auto` detects one record but does not independently verify circularity.

### 6.3 Multiple scaffolds: P23-166

```bash
./plastome_annotation_qc-v2.2.sh \
  --input corrected-GeSeq_P23-166_scaffolds_GLOBAL_multi-GFF3+FASTA.gff3 \
  --mode scaffolds \
  --outdir annotation-qc-v2.2
```

Add `--detailed` to generate feature counts and per-scaffold statistics:

```bash
./plastome_annotation_qc-v2.2.sh \
  --input corrected-GeSeq_P23-166_scaffolds_GLOBAL_multi-GFF3+FASTA.gff3 \
  --mode scaffolds \
  --detailed \
  --outdir annotation-qc-v2.2
```

### 6.4 Default reports

| Output | Interpretation |
|---|---|
| `annotation_summary.txt` | Concise QC and important caveats |
| `geneious_review.txt` | Short manual review checklist |
| `unique_cds_genes.txt` | Distinct CDS `gene=` values |
| `unique_trna_genes.txt` | Distinct tRNA `gene=` values from all sources |
| `unique_rrna_genes.txt` | Distinct rRNA `gene=` values |
| `trna_names_not_in_chloe.txt` | Names from other predictors absent from Chloë's name list; **not automatically false positives** |
| `cds_by_source.tsv` | Number of CDS feature records per annotator |
| `annotation.gff3`, `sequences.fasta` | Working copies of the input components |

`--detailed` additionally creates `feature_counts.tsv` and `per_scaffold_summary.tsv`.

## 7. Interpret QC results correctly

### 7.1 Features, names, loci and copies

- A **feature** is one GFF3 record, such as a CDS exon or tRNA prediction.
- A **gene name** is an attribute such as `gene=rbcL`. Sorting unique names removes repeated labels, not necessarily duplicated loci.
- A **biological locus** is a particular genomic location. A gene in the IR may have two genuine copies.
- Multi-exon genes such as `ndhA`, `ndhB`, `rpoC1`, `clpP1` and trans-spliced `rps12` may have multiple feature records per gene.

For P23-164, **102 Chloë CDS features + 102 BLATX CDS features** coexist with **79 distinct CDS gene names**. The equal feature counts do not prove identical coordinates or exon models. A distinct-name inventory is useful for screening, but not proof of 79 verified functional loci. Use the phrase **distinct annotated CDS gene names** until gene models have been checked in Geneious.

### 7.2 Typical expectations, not pass/fail rules

| Metric | Broad angiosperm reference point | Caution |
|---|---|---|
| Complete plastome length | Often about 150–170 kb | Varies by lineage; not applicable to scaffold sum |
| Distinct protein-coding names | Often about 75–90 | Gene loss, pseudogenes and naming differ |
| Conventional tRNA names | Often around 30–38 | Multiple predictors may add unusual names |
| Distinct rRNA names | Commonly 4 | IR copies increase loci but not names |
| Ambiguous `N` bases | Ideally 0 | Zero Ns does not establish correctness |

### 7.3 Observed examples

| QC metric | P23-164 | P23-166 |
|---|---:|---:|
| FASTA records | 1 | 10 |
| Single-sequence length / scaffold sum | 169,669 bp | 207,911 bp |
| N bases | 0 | 0 |
| Distinct CDS names | 79 | 80 |
| Distinct tRNA names | 40 | 34 |
| Distinct rRNA names | 4 | 4 |
| Chloë CDS features | 102 | 89 |
| BLATX CDS features | 102 | 93 |
| tRNA names absent from Chloë | 10 | 9 |

These values came from the user's GeSeq runs and are not independently validated gene-copy counts. An earlier P23-164 assembly length of 159,669 bp was also reported; confirm which assembly version is used before interpreting differences.

### 7.4 Scaffold sum and inverted repeats

> **For a fragmented assembly, the sum of scaffold lengths is NOT a biological plastome-length estimate.** Scaffolds may overlap or represent repeats and alternative paths. GeSeq annotates supplied sequences but does not deduplicate them. **Gene-content recovery, scaffold length sum, and structural completeness are different quantities.** A normal complete plastome contains both biological IR copies, so do **not** simply subtract one IR to “correct” the total.

P23-166's 207,911 bp is the sum of 10 scaffold sequences, not proof of a 207,911 bp plastome. Inspect the GetOrganelle graph and consider reference alignment to assess overlap, IR structure and missing regions.

## 8. Sequence-ID validation and troubleshooting

The script first creates working copies, normalizes CRLF endings in those copies and checks that GFF `seqid` values match FASTA identifiers **exactly**. It also checks coordinate bounds.

Before running, confirm that the combined file exists and contains an embedded FASTA directive:

```bash
ls -lh 'GeSeq_GFF3+FASTA.gff3'
grep -n '^##FASTA' 'GeSeq_GFF3+FASTA.gff3'
```

After a successful run, inspect the generated outputs:

```bash
ls -lh annotation-qc-v2.2/
cat annotation-qc-v2.2/annotation_summary.txt
cat annotation-qc-v2.2/geneious_review.txt
```

These are **generated working files**; the original GeSeq export remains unchanged.

On mismatch the script stops and writes `seqid_validation_error.txt`. For example:

```text
GFF:   scaffold_7--314464+%28circular%29
FASTA: scaffold_7--314464+(circular)
```

1. Keep the original combined GeSeq export unchanged.
2. Make a **copy** of the combined file.
3. Verify the suspected scaffold pairing against the original GetOrganelle sequences.
4. Edit only the confirmed FASTA header identifier to match GFF column 1 exactly. Do not change bases or coordinates.
5. Rerun the QC script with `--input` pointing to the corrected copy.

Unicode punctuation and URL-encoding differences are **not** automatically repaired. CRLF conversion is handled in generated working copies.

## 9. Geneious review and curated sequence extraction

The QC report is a **screening step**, not a substitute for validating the annotated nucleotide and protein sequences. Use the matching GeSeq GenBank output for the final curated exports.

### 9.1 Import and verify provenance

1. Import the GenBank `.gb` or `.gbff` file corresponding to the **same GeSeq job and assembly version** as the QC report.
2. Check the number and identifiers of sequences/scaffolds and confirm they match the QC output.
3. Retain the original assembly FASTA and GeSeq GenBank unchanged. Work with a separate curated copy or export.
4. Record the sample ID, assembly version, GeSeq version and annotators before editing any annotations.

### 9.2 Compare alternative gene models

For each selected phylogenetic marker, inspect its `gene`, `CDS`, `exon` and `intron` annotations, including strand and genomic coordinates. Where Chloë and BLATX both predict the gene, compare:

- CDS start and stop coordinates;
- exon count, splice junctions and intron positions;
- whether predictions represent the same locus or distinct IR copies;
- reference similarity and predicted protein translation.

Do **not** automatically choose a single annotator for all CDS, tRNA or rRNA genes. Agreement between tools supports a model but does not independently validate it.

### 9.3 Validate multi-exon and trans-spliced CDSs

1. Select the **complete joined CDS annotation**, not one exon or a whole genomic interval including introns.
2. Confirm that exon segments are joined in biological order, respecting the `+` or `-` strand.
3. For reverse-strand genes, verify that the extracted sequence is in coding orientation.
4. Inspect trans-spliced `rps12` separately, including its spatially separated exons and possible IR-associated copies.
5. Compare questionable exon boundaries against a suitably related reference plastome.

**GFF3 phase caution:** Column 8 indicates the number of nucleotides from the 5-prime end of a CDS segment to the next complete codon, taking strand into account. It is **not** the translation frame of the entire gene. A phase of `1` is not an instruction to translate the whole extracted sequence in SeqKit frame 2.

### 9.4 Verify protein translation

Translate the **curated joined CDS** using the appropriate genetic code (NCBI table 11 is generally appropriate for land-plant plastids). Check:

- a biologically plausible initiation and termination;
- expected protein length and reading frame;
- no unexpected internal stop codons;
- absence of unexplained frameshifts or missing exons;
- broad agreement with a trusted ortholog or GeSeq GenBank `/translation` qualifier.

A stop-free translation alone does not prove that a gene model is correct. Conversely, an unusual start or partial CDS should be recorded and assessed rather than automatically rejected.

### 9.5 Choose IR copies and orthologs

Some plastid genes occur twice in the two biological inverted repeats. Do not mistake these copies for duplicate annotations from Chloë/BLATX. For gene-based phylogeny, normally retain **one appropriate orthologous copy per sample**, using a consistent copy-selection rule and documenting it. For scaffolded assemblies, avoid selecting alternative graph paths or overlapping fragments as independent loci.

### 9.6 Extract noncoding markers correctly

- `rbcL`, `matK` and `ndhF` are protein-coding CDS markers.
- The commonly used `trnL-UAA` intron is **not** the mature tRNA sequence; extract the intron region explicitly.
- `psbA–trnH` is an intergenic spacer; extract the sequence **between** the flanking genes, accounting for strand orientation and plastome circularity.
- rRNA and tRNA features must be exported according to the intended marker, not assumed to be present in a CDS-only FASTA.

### 9.7 Export curated sequences

Export each validated locus from Geneious as nucleotide FASTA (and protein FASTA where required). Use consistent, informative headers, for example:

```fasta
>P23-166_ndhA
ATG...
```

If both IR copies are intentionally retained, label them unambiguously, such as `P23-166_ndhB_IRa` and `P23-166_ndhB_IRb`. Avoid introducing duplicate orthologs into concatenated alignments.

### 9.8 Final sequence validation checkpoint

| Check | Required evidence |
|---|---|
| Identity and orthology | Expected gene and reference context |
| Orientation | Correct coding strand |
| Completeness | Full CDS or explicitly marked partial sequence |
| Exon joining | Correct segment order and splice boundaries |
| Translation | Plausible protein, no unexplained internal stops |
| IR treatment | Consistent copy selection |
| Provenance | Sample, gene, annotator/model and assembly version recorded |
| Alignment readiness | Comparable homologous region across samples |

**Only sequences passing this manual checkpoint should enter the curated phylogenetic FASTA collection.**

### 9.9 Why raw `gffread` output is diagnostic only

In P23-166, `gffread` produced split BLATX `ndhA` fragments and a Chloë CDS whose naive translation had many stops. The GeSeq GenBank `complement(join(...))` model and Geneious instead produced a plausible NDH-A protein beginning `MIIDTTEIQA...`. Raw GFF3-to-`gffread` extraction can mishandle GeSeq's unconventional parent relationships and CDS phases. Do not automatically treat `genes.fasta`, `cds.fasta` or `proteins.faa` from that route as validated markers.

### 9.10 Select the correct sequences for downstream analyses

| Analysis | Curated sequence to export |
|---|---|
| Whole-plastome alignment | Verified complete plastome FASTA, with IR and structural treatment specified |
| Gene-based phylogeny | Orthologous, curated gene/CDS FASTAs (`rbcL`, `matK`, `ndhF`, `ycf1`, etc.) |
| Protein-based comparisons | Verified translated CDS proteins |
| DNA barcoding | Validated regions, including non-CDS markers such as the `trnL-UAA` intron and `psbA–trnH` spacer |
| Plastome structure | GenBank annotations plus assembly graph and validated sequence paths |

## 10. Quick-reference GFF3 commands (optional manual QC)

Run these against `annotation.gff3` in the QC output directory. These commands are supplementary; the script already generates the routine summaries.

### Feature types and annotators

```bash
awk -F '\t' '!/^#/ && NF==9 {n[$3]++} END {for(k in n) print k, n[k]}' annotation.gff3 | sort
awk -F '\t' '!/^#/ && NF==9 {n[$2]++} END {for(k in n) print k, n[k]}' annotation.gff3 | sort
```

### Count CDS features by source

```bash
awk -F '\t' '$3=="CDS" {n[$2]++} END {for(k in n) print k, n[k]}' annotation.gff3 | sort
```

### List distinct CDS names

```bash
awk -F '\t' '$3=="CDS" {
  n=split($9,a,";")
  for(i=1;i<=n;i++) if(a[i]~/^gene=/) print substr(a[i],6)
}' annotation.gff3 | sort -u
```

### Count distinct CDS names

```bash
awk -F '\t' '$3=="CDS" {
  n=split($9,a,";")
  for(i=1;i<=n;i++) if(a[i]~/^gene=/) print substr(a[i],6)
}' annotation.gff3 | sort -u | wc -l
```

Change `CDS` to `tRNA` or `rRNA` for the other inventories.

### How the filter works

| Expression | Purpose |
|---|---|
| `awk -F '\t' '$3=="CDS"'` | Keep rows whose third column is CDS |
| `split($9,a,";")` | Separate semicolon-delimited attributes |
| `a[i]~/^gene=/` | Find the gene-name attribute |
| `substr(a[i],6)` | Remove the `gene=` prefix |
| `sort -u` | Sort and remove repeated names |
| `wc -l` | Count resulting names |

Equivalent basic `grep` expression: `grep -o 'gene=[^;]*'` means “print only `gene=` followed by characters up to the next semicolon.” It does not by itself restrict to CDS rows.

### Check selected marker annotations

```bash
awk -F '\t' '$9 ~ /(^|;)gene=(rbcL|matK|ndhF|ycf1)(;|$)/ {print $1,$2,$3,$4,$5,$7,$9}' annotation.gff3
```

## 11. Reproducibility and final archiving checklist

Record at least: sample ID, input FASTA and assembly version, GetOrganelle settings, GeSeq job/version and reference set, enabled annotation tools, QC script version (2.2), Geneious version, date, and curation decisions. Keep a short log of excluded or partial loci and reasons.


- [ ] GetOrganelle assembly version and graph retained.
- [ ] GeSeq settings and reference set recorded.
- [ ] Original GFF3+FASTA, GenBank and optional annotation reports archived.
- [ ] QC script run successfully, with no seqid or coordinate errors.
- [ ] Scaffold length interpreted as a sum, not biological plastome length, when fragmented.
- [ ] Geneious checklist completed for selected markers.
- [ ] Complete CDS structures, strand, translation and orthology verified.
- [ ] Curated FASTA exports saved with sample/gene identifiers and provenance.
- [ ] QC report and software/script version archived alongside final alignments.

---

**Note:** This consolidated SOP supersedes older drafts that recommended raw `gffread` CDS output as directly suitable for phylogenetics. The v2.2 QC + Geneious curation workflow is the default.
