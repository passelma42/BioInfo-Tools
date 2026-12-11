# SOP: Preparing Illumina Shotgun Reads for GetOrganelle  

## 1. Document Information

| Field | Value |
|---------|---------|
| SOP Title | Preparing Illumina Shotgun Reads for GetOrganelle |
| Version | 2.0 |
| Last Updated | 2026-12-01 |
| Audience | CeMoFE staff, bioinformatics users, graduate students |
| Software | FastQC, MultiQC, fastp, GNU Parallel, GetOrganelle |
| Input | Paired-end Illumina shotgun FASTQ files |
| Output | Cleaned reads suitable for GetOrganelle assembly |

---

**Purpose**  

This SOP describes the recommended workflow for preparing Illumina paired-end shotgun sequencing reads for organellar genome assembly using GetOrganelle.

The workflow focuses on:

- Removing sequencing adapters
- Eliminating low-quality bases
- Preserving organellar reads
- Maintaining reproducibility
- Supporting batch processing of multiple samples

The procedure is suitable for:

- Genome skimming datasets
- Whole-genome shotgun libraries
- Off-target reads from target enrichment experiments
- Fresh tissue DNA
- Herbarium DNA

---

## 2. Background

GetOrganelle is highly tolerant of typical Illumina sequencing errors and generally does not require aggressive read filtering.

Over-trimming can reduce assembly performance by:

- Removing informative reads
- Reducing organellar coverage
- Shortening already fragmented herbarium DNA

For most datasets, adapter removal and light quality trimming are sufficient.

The conda environment (getorganelle) is also prepared with software (gffread) to  extract annotated genes and coding sequences (CDS) from a chloroplast genome assembled with GetOrganelle and annotated using GeSeq.

---

## 3. Software Requirements

### Conda Environment

Create a dedicated environment:

For Illumina QC:
```bash
conda create -n illumina-qc \
    fastqc \
    multiqc \
    fastp \
    parallel \
	seqkit \
	python=3.11
    -c bioconda \
    -c conda-forge
```

For Getorganelle:
```shell
conda create \
  -n getorganelle \
  -c conda-forge \
  -c bioconda \
  gffread \
  python=3.11 \
  getorganelle \
  seqkit \
  bandage
```

Activate:

```bash
conda activate illumina-qc
conda activate getorganelle # one at a time :-)
```

Verify installation:

```bash
fastqc --version
multiqc --version
fastp --version
parallel --version
seqkit --version
getorganelle --version
gffread --version
```

---

## 4. Directory Structure

Recommended project layout:

```text
project/
├── raw_reads/
│   ├── sample1_1.fastq.gz
│   ├── sample1_2.fastq.gz
│   ├── sample2_1.fastq.gz
│   └── sample2_2.fastq.gz
│
├── fastqc_raw/
├── fastqc_clean/
├── multiqc_raw/
├── multiqc_clean/
├── cleaned_reads/
└── getorganelle/
```
A quick way to make the directories:
```shell
mkdir -p <project-name>/getorganelle-intro/{raw_reads,fastqc_raw,fastqc_clean,multiqc_raw,multiqc_clean,cleaned_reads,getorganelle,fastp_reports}
# brace expansion does the job quickly
```


Move to your project directory:

```bash
cd project
```

---

## 5. Flowthrough 

### Step 1. Initial Quality Control

#### Purpose

Evaluate raw sequencing quality before trimming.

---

#### Run FastQC

Single sample:

```bash
fastqc \
    raw_reads/sample_1.fastq.gz \
    raw_reads/sample_2.fastq.gz \
    --threads 16 \
    --outdir fastqc_raw
```

 
---

#### Batch Processing with GNU Parallel

The following command assumes paired-end reads follow:

```text
sample_1.fastq.gz
sample_2.fastq.gz
```

pattern.

```bash
find raw_reads -type f -name "*_1.fastq.gz" | \
parallel -j 8 \
'fastqc {} {= s/_1\.fastq\.gz$/_2.fastq.gz/ =} \
--threads 2 \
--outdir fastqc_raw'
```

---

#### Generate MultiQC Report

```bash
multiqc fastqc_raw \
    -o multiqc_raw
```

---

#### Review Results

Inspect:

- Per-base quality scores
- Adapter contamination
- Overrepresented sequences
- Sequence duplication levels
- Sequence length distributions
- GC content profiles
  
 !!!Note:
 Use *fastq-raw.sh* script to run in parallel and batch

---

 
### Step 2. Read Cleaning with fastp

#### Recommended Default Workflow

For most genome skims and target enrichment datasets.

```bash
fastp \
    -i sample_1.fastq.gz \
    -I sample_2.fastq.gz \
    -o sample_clean_1.fastq.gz \
    -O sample_clean_2.fastq.gz \
    --detect_adapter_for_pe \
    --cut_front \
    --cut_tail \
    --qualified_quality_phred 20 \
    --length_required 50 \
    --thread 16 \
    --html sample_fastp.html \
    --json sample_fastp.json
```

---

#### Parameter Explanation

| Parameter | Description |
|------------|-------------|
| `--detect_adapter_for_pe` | Automatically identifies adapters |
| `--cut_front` | Removes poor-quality bases at read start |
| `--cut_tail` | Removes poor-quality bases at read end |
| `--qualified_quality_phred 20` | Uses Q20 threshold |
| `--length_required 50` | Removes very short reads |
| `--thread 16` | Uses 16 CPU cores |

---

### Step 3. Batch Processing with GNU Parallel

#### Recommended Batch Command

Input:

```text
sampleA_1.fastq.gz
sampleA_2.fastq.gz
sampleB_1.fastq.gz
sampleB_2.fastq.gz
```

Output:

```text
cleaned_reads/sampleA_clean_1.fastq.gz
cleaned_reads/sampleA_clean_2.fastq.gz
cleaned_reads/sampleB_clean_1.fastq.gz
cleaned_reads/sampleB_clean_2.fastq.gz
```

Run:

```bash
mkdir -p cleaned_reads
mkdir -p fastp_reports
```

```bash
find raw_reads -name "*_1.fastq.gz" | \
parallel -j 8 '
sample=$(basename {} _1.fastq.gz)

fastp \
    -i raw_reads/${sample}_1.fastq.gz \
    -I raw_reads/${sample}_2.fastq.gz \
    -o cleaned_reads/${sample}_clean_1.fastq.gz \
    -O cleaned_reads/${sample}_clean_2.fastq.gz \
    --detect_adapter_for_pe \
    --cut_front \
    --cut_tail \
    --qualified_quality_phred 20 \
    --length_required 50 \
    --thread 2 \
    --html fastp_reports/${sample}.html \
    --json fastp_reports/${sample}.json
'
```

#### Notes

- `-j 8` runs eight samples simultaneously.
- Each sample receives two CPU cores.
- Adjust according to available resources.

!!!Notes:
Use script fastp.sh

---

### Step 4. Minimal Filtering Option

For modern high-quality NovaSeq or NextSeq data, adapter removal alone is often sufficient.

```bash
fastp \
    -i sample_1.fastq.gz \
    -I sample_2.fastq.gz \
    -o sample_clean_1.fastq.gz \
    -O sample_clean_2.fastq.gz \
    --detect_adapter_for_pe \
    --thread 16
```

Recommended for:

- NovaSeq PE150
- High-quality NextSeq runs
- High-coverage genome skims

---

### Step 5. Optional Contaminant Filtering

#### When to Consider

Potentially useful for:

- Herbarium specimens
- Environmental samples
- Host-pathogen mixtures
- Severely contaminated datasets

#### Typical Tools

| Tool | Purpose |
|--------|----------|
| Kraken2 | Taxonomic classification |
| Bowtie2 | Reference-based filtering |
| FastQ Screen | Contamination assessment |

In most plastome projects this step is unnecessary.

---

### Step 6. Quality Control After Trimming

Run FastQC on cleaned reads.

Single sample:

```bash
fastqc \
    cleaned_reads/sample_clean_1.fastq.gz \
    cleaned_reads/sample_clean_2.fastq.gz \
    --threads 16 \
    --outdir fastqc_clean
```

---

#### Batch Processing

```bash
find cleaned_reads -name "*_clean_1.fastq.gz" | \
parallel -j 8 \
'fastqc {} {.}_clean_2.fastq.gz \
--threads 2 \
--outdir fastqc_clean'
```

Generate summary:

```bash
multiqc fastqc_clean \
    -o multiqc_clean
```

---

#### Verify

Confirm:

- Adapter sequences removed
- No strong quality deterioration
- Read retention remains high
- Read lengths are reasonable

---

### Step 7. Run GetOrganelle

#### Install plastomes

Avoid this :-)
```shell
############################################################################
ERROR: default embplant_pt,embplant_mt database not added yet!

Install it by: get_organelle_config.py -a embplant_pt,embplant_mt
or
Install all types by: get_organelle_config.py -a all
GetOrganelle completed.
```


#### Chloroplast Genome

```bash
get_organelle_from_reads.py \
    -1 cleaned_reads/sample_clean_1.fastq.gz \
    -2 cleaned_reads/sample_clean_2.fastq.gz \
    -o getorganelle/sample_pt \
    -F embplant_pt \
    -t 16
```

---

#### Mitochondrial Genome

```bash
get_organelle_from_reads.py \
    -1 cleaned_reads/sample_clean_1.fastq.gz \
    -2 cleaned_reads/sample_clean_2.fastq.gz \
    -o getorganelle/sample_mt \
    -F embplant_mt \
    -t 16
```

---

#### Nuclear Ribosomal DNA

```bash
get_organelle_from_reads.py \
    -1 cleaned_reads/sample_clean_1.fastq.gz \
    -2 cleaned_reads/sample_clean_2.fastq.gz \
    -o getorganelle/sample_nr \
    -F embplant_nr \
    -t 16
```

---

#### Batch GetOrganelle Processing

Example chloroplast assembly for all samples.

```bash
mkdir -p getorganelle
```

```bash
find cleaned_reads -name "*_clean_1.fastq.gz" | \
parallel -j 4 '
sample=$(basename {} _clean_1.fastq.gz)

get_organelle_from_reads.py \
    -1 cleaned_reads/${sample}_clean_1.fastq.gz \
    -2 cleaned_reads/${sample}_clean_2.fastq.gz \
    -o getorganelle/${sample}_pt \
    -F embplant_pt \
    -t 4
'
```

---

## 6. Recommendations by Dataset Type

| Dataset | Recommendation |
|----------|---------------|
| NovaSeq PE150 | Adapter removal only or minimal filtering |
| NextSeq PE150 | Minimal filtering |
| MiSeq PE250 | Q20 trimming |
| MiSeq PE300 | Q20 trimming |
| Older HiSeq | Adapter removal plus Q20 trimming |
| Herbarium DNA | Avoid aggressive filtering |
| Genome skims | Standard workflow |
| Target enrichment off-target reads | Standard workflow |

---

## 7. Best Practices

1. Always inspect raw reads before trimming.
2. Remove adapters from all datasets.
3. Avoid aggressive quality filtering.
4. Avoid digital normalization.
5. Avoid read error correction unless quality is genuinely poor.
6. Retain short reads from degraded herbarium material whenever possible.
7. Review assembly graphs in Bandage when assemblies are fragmented.
8. Store FastQC, MultiQC and fastp reports with the final assembly results.

---

## 8. Troubleshooting

### Few Organelle Reads Recovered

Possible causes:

- Poor DNA quality
- Low organellar copy number
- Excessive trimming
- Incorrect GetOrganelle seed database

Try:

- Less stringent filtering
- Increased GetOrganelle iterations
- Increased read subsampling limits

---

### Fragmented Assemblies

Possible causes:

- Insufficient coverage
- Repeat-rich genomes
- Contaminated libraries

Inspect:

```bash
Bandage
```

using the generated assembly graph.

---

## 9. Summary

Recommended workflow:

```text
Raw reads
    ↓
FastQC
    ↓
MultiQC
    ↓
fastp
    ↓
FastQC
    ↓
MultiQC
    ↓
GetOrganelle
    ↓
Bandage validation
```

For most plant Illumina datasets, adapter removal and light quality trimming using `fastp` provides optimal input for GetOrganelle while preserving the organellar read coverage needed for successful assembly.