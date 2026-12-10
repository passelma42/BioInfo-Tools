# GetOrganelle Workflow Explained Step-by-Step

This document explains what happens during a typical GetOrganelle plastome assembly run, including:

- What GetOrganelle is doing biologically and computationally
- Which files are created
- Which parameters affect each step
- Default behavior
- How the results are used in the next step

The examples below refer to a chloroplast assembly using:

```bash
get_organelle_from_reads.py \
    -1 sample_R1.fastq.gz \
    -2 sample_R2.fastq.gz \
    -o output \
    -R 15 \
    -k 21,45,65,85,105 \
    -F embplant_pt \
    -t 8
```

---

## 1. Input Data and Startup

### Log

```text
get_organelle_from_reads.py
-1 sample_R1.fastq.gz
-2 sample_R2.fastq.gz
-o output
-R 15
-k 21,45,65,85,105
-F embplant_pt
-t 8
```

### What Happens

GetOrganelle starts by:

1. Loading the paired-end FASTQ files.
2. Loading the selected seed database.
3. Loading the organelle gene label database.
4. Creating the output directory structure.
5. Checking software dependencies (Bowtie2, SPAdes, BLAST, Bandage).

Biologically, no assembly occurs yet. GetOrganelle is preparing the resources required to identify chloroplast-derived reads among the much larger background of nuclear and mitochondrial reads.

In a typical genome-skimming dataset:

| Genome Type | Copy Number per Cell | Typical Representation |
|------------|------------|------------|
| Nuclear genome | 2 copies | Most bases sequenced |
| Mitochondrial genome | 10–1000 copies | Moderate |
| Chloroplast genome | 100–10,000 copies | Often highly represented |

Because chloroplasts occur in many copies per cell, plastid reads are usually enriched even in untargeted sequencing datasets.

---

### Your Settings

| Parameter | Meaning |
|------------|------------|
| `-1` | Forward reads |
| `-2` | Reverse reads |
| `-o` | Output folder |
| `-F embplant_pt` | Assemble chloroplast genome |
| `-R 15` | Maximum recruitment rounds |
| `-k 21,45,65,85,105` | SPAdes k-mer sizes |
| `-t 8` | Number of CPU threads |

---

### Output

No files are produced yet.

---

## 2. Pre-reading FASTQ Files

### Log

```text
Pre-reading fastq
```

---

### 2.1 Estimating Reads to Use

#### Log

```text
Estimating reads to use ...
```

#### What Happens

GetOrganelle estimates whether it should use all reads or only a subset.

This is important because:

- Organellar genomes are very small.
- Most reads in genome skimming datasets originate from the nuclear genome.
- Using all reads may unnecessarily increase RAM and CPU requirements.

For a typical angiosperm:

| Genome | Approximate Size |
|----------|-----------|
| Nuclear | 500 Mb–30 Gb |
| Chloroplast | 120–180 kb |
| Mitochondrial | 200 kb–10 Mb |

Only a small fraction of reads are required to reconstruct the chloroplast genome.

---

#### Influencing Parameters

Default:

```bash
--reduce-reads-for-coverage auto
--max-reads auto
```

Use all reads:

```bash
--reduce-reads-for-coverage inf
--max-reads inf
```

---

#### Output

Internal estimate only.

No file produced.

---

### 2.2 Reading and Decompressing FASTQ Files

#### Log

```text
Unzipping reads file
```

#### What Happens

Compressed FASTQ files are decompressed and streamed into memory.

Reads are not permanently decompressed.

GetOrganelle records:

- read counts
- sequence lengths
- quality scores

for later parameter optimization.

---

### 2.3 Determining Quality Encoding

#### Log

```text
Identified quality encoding format = Sanger
Phred offset = 33
```

#### What Happens

GetOrganelle determines the FASTQ quality score format.

Modern Illumina sequencing uses:

```text
Phred+33
```

The quality score reflects the probability of sequencing error:

| Q-score | Error Rate |
|---------|------------|
| Q20 | 1% |
| Q30 | 0.1% |
| Q40 | 0.01% |

---

### 2.4 Quality Analysis

#### Log

```text
Mean error rate = 0.0004
```

#### What Happens

GetOrganelle estimates overall sequencing quality.

Example:

```text
0.0004 = 0.04%
```

This indicates excellent Illumina data.

High-quality reads improve:

- read recruitment
- graph construction
- repeat resolution
- plastome circularisation

---

### 2.5 Read Length Analysis

#### Log

```text
Mean = 138.5 bp
Maximum = 151 bp
```

#### What Happens

Read lengths are measured.

These values influence:

- recruitment word size
- k-mer selection
- graph connectivity
- repeat resolution

Longer reads generally improve assembly quality because they span more repetitive regions.

---

#### Output of Step 2

Example:

```text
Reads used = 3626644 + 3626644
```

Total:

```text
~7.3 million paired reads
```

These reads move to the recruitment phase.

---

## 3. Building Seed Reads

### Log

```text
Making seed reads
```

---

### What Happens

This is one of the most important steps in GetOrganelle.

The original sequencing data contains:

- nuclear reads
- chloroplast reads
- mitochondrial reads
- contaminants
- sequencing artefacts

GetOrganelle first identifies reads that almost certainly originate from the target organelle.

---

### Seed Mapping

### Log

```text
Mapping reads to seed bowtie2 index
```

### What Happens

Bowtie2 aligns reads against reference chloroplast genes.

The built-in database contains highly conserved plastid genes such as:

- rbcL
- matK
- psbA
- ndhF
- atpB
- rpo genes
- rrn genes

These genes are found across most land plants and provide reliable starting points.

Biologically, this step captures reads from conserved regions and then expands outward into less conserved parts of the plastome.

---

### Output

```text
seed/embplant_pt.initial.fq
```

Contains:

- candidate plastid reads
- reads matching chloroplast reference genes

---

## 4. Coverage Estimation and Parameter Optimisation

### Log

```text
Checking seed reads and parameters
```

---

### 4.1 Pre-assembly

#### Log

```text
Pre-assembling mapped reads
```

#### What Happens

A small exploratory assembly is built.

Purpose:

- estimate plastome coverage
- estimate graph complexity
- optimise recruitment parameters

This assembly is temporary and not part of the final result.

---

### 4.2 Coverage Estimation

#### Log

```text
Estimated embplant_pt-hitting base-coverage = 27.1
```

#### Biological Interpretation

Estimated chloroplast coverage:

```text
27×
```

Coverage strongly influences assembly success.

| Coverage | Interpretation |
|-----------|-----------|
| <10× | Usually problematic |
| 10–20× | Often fragmented |
| 20–50× | Usually workable |
| 50–100× | Good |
| >100× | Excellent |

For plastomes:

```text
25–30× is adequate but not luxurious
```

The fragmented graph in your run is therefore not surprising.

---

### 4.3 Automatic Word Size Selection

#### Log

```text
Estimated word size(s): 55
Setting '-w 55'
```

#### What Is a Word?

A word is GetOrganelle's internal recruitment unit.

It functions similarly to a k-mer.

The word size determines whether new reads are sufficiently similar to already recruited organelle reads.

---

#### Trade-off

##### Large word size

- More specific
- Fewer false positives
- Can miss low-coverage regions

##### Small word size

- More sensitive
- Better recovery of difficult regions
- More noise

---

#### Parameter

```bash
-w
```

Default:

```text
Automatically estimated
```

---

## 5. Building the Read Index

### Log

```text
Making read index
```

---

### What Happens

GetOrganelle creates a lookup database linking:

```text
word → read
read → word
```

This allows rapid identification of matching reads during recruitment.

---

### Example

```text
5271265 candidates in all 7253288 reads
```

Meaning:

```text
5.3 million reads
```

appear potentially chloroplast-derived.

---

### Output

Internal index only.

No final user file produced.

---

## 6. Iterative Read Recruitment

### Log

```text
Extending
```

This is arguably the key innovation of GetOrganelle.

---

### Initial State

Starts with:

```text
Seed reads
```

identified from Bowtie2 mapping.

---

### Round-Based Extension

### Log

```text
Round 1
Round 2
...
Round 15
```

### What Happens

Each round:

1. Find reads sharing words with recruited reads.
2. Add newly matching reads.
3. Update the recruitment database.
4. Repeat.

Conceptually:

```text
Known plastid reads
       ↓
Find similar reads
       ↓
Recruit them
       ↓
Expand plastid read set
       ↓
Repeat
```

---

### AI and AW

Example:

```text
AI 2342216
AW 89593932
```

#### AI

Accepted Identifiers

Number of recruited read groups.

#### AW

Accepted Words

Number of words stored in the recruitment database.

Growth slows near convergence.

---

### Influence of -R

Your run:

```bash
-R 15
```

Meaning:

```text
Maximum 15 recruitment rounds
```

Your log showed:

```text
Hit the round limit 15 and terminated
```

which suggests recruitment had not yet fully plateaued.

---

### Why Increase -R?

Difficult plastomes may require:

```bash
-R 30
-R 50
-R 100
```

especially:

- low-coverage datasets
- degraded herbarium DNA
- highly rearranged plastomes

---

## 7. Generation of Recruited Read Sets

### Log

```text
Separating extended fastq
```

### What Happens

After recruitment, all candidate plastid reads are written into new FASTQ files.

These files contain only organelle-enriched reads.

---

### Output

```text
extended_1_paired.fq
extended_2_paired.fq
extended_1_unpaired.fq
extended_2_unpaired.fq
```

These are passed directly to SPAdes.

---

## 8. SPAdes Assembly

### Log

```text
Assembling using SPAdes
```

---

### What Happens

Read recruitment stops.

SPAdes constructs de Bruijn graphs from the recruited read set.

The graph represents overlaps among reads.

---

### Your K-mers

```bash
-k 21,45,65,85,105
```

---

### Why Multiple K-mers?

Small k-mers:

- bridge low-coverage regions
- connect fragmented regions

Large k-mers:

- resolve repeats
- remove ambiguity
- improve graph accuracy

SPAdes combines information from all k-mer sizes.

---

### Output

Most important file:

```text
assembly_graph.fastg
```

This is the raw assembly graph.

---

## 9. Graph Slimming

### Log

```text
Slimming assembly graphs
```

---

### What Happens

The raw graph may still contain:

- chloroplast contigs
- mitochondrial contigs
- nuclear contigs
- contaminants
- assembly artefacts

GetOrganelle identifies likely organellar components using BLAST searches against the label databases.

---

### Databases Used

```text
embplant_pt
embplant_mt
```

and associated chloroplast genes.

---

### Output

```text
assembly_graph.fastg.extend-embplant_pt-embplant_mt.fastg
```

This is usually the most informative graph file for Bandage visualisation.

---

## 10. Graph Disentangling

### Log

```text
Disentangling ...
```

---

### What Happens

GetOrganelle attempts to reconstruct complete plastome topology.

Questions it tries to answer:

- Which contigs belong together?
- Which branches are repeats?
- Where are the IRs?
- Which path forms a circular chromosome?

---

### Repeat Copy Number Estimation

Example:

```text
Vertex_95237 #copy = 2
```

Usually indicates:

```text
Inverted Repeat (IR)
```

regions.

These repeats are typically:

```text
20–30 kb
```

in flowering plant plastomes.

---

## 11. Circular Plastome Detection

### Successful Result

Example:

```text
Result status of embplant_pt: circular genome
```

---

### Biological Structure

A typical angiosperm plastome contains:

```text
LSC
 ↓
IRb
 ↓
SSC
 ↓
IRa
 ↓
back to LSC
```

---

### Typical Sizes

| Region | Typical Size |
|----------|----------|
| LSC | 80–95 kb |
| SSC | 16–25 kb |
| IR | 20–30 kb |

---

## 12. SSC Flip-Flop Detection

### Log

```text
More than one circular genome structure produced
```

---

### What It Means

Many chloroplast genomes naturally occur in two alternative forms.

The SSC can invert through recombination between the inverted repeats.

Therefore both structures are biologically valid.

---

### Output

```text
PATH1
PATH2
```

Both usually represent the same plastome.

---

## 13. Final Outputs

### Main Sequence

```text
embplant_pt.K105.complete.graph1.1.path_sequence.fasta
```

The primary plastome assembly.

---

### Alternative SSC Orientation

```text
embplant_pt.K105.complete.graph1.2.path_sequence.fasta
```

Equivalent SSC-flipped structure.

---

### Graph File

```text
embplant_pt.K105.complete.graph1.selected_graph.gfa
```

Graph representation suitable for Bandage.

---

### Image

```text
embplant_pt.K105.complete.graph1.selected_graph.png
```

Quick graph visualisation.

---

## 14. Interpreting Incomplete Results

If the assembly does **not** produce a circular plastome and instead reports:

```text
Multiple isolated embplant_pt components detected
```

or

```text
Result status of embplant_pt: 10 scaffold(s)
```

common causes include:

- low plastome coverage (<30×)
- degraded DNA
- missing regions
- long repeats
- mitochondrial plastid insertions (MTPTs)
- nuclear plastid insertions (NUPTs)
- contamination
- premature recruitment termination

Possible solutions:

```bash
-R 50
```

Increase recruitment rounds.

```bash
-w 45
```

Use a smaller word size.

```bash
-k 21,33,45,65,85
```

Use more sensitive k-mers.

```bash
-s related_species_plastome.fasta
```

Provide a closely related plastome reference.

Always inspect:

```text
assembly_graph.fastg.extend-embplant_pt-embplant_mt.fastg
```

in Bandage before changing parameters.

---

## 15. Summary of the Most Important Parameters

| Parameter | Default | Purpose |
|------------|------------|------------|
| `-F` | none | Organelle type |
| `-R` | auto (~10–15) | Recruitment rounds |
| `-w` | auto | Recruitment word size |
| `-k` | auto | SPAdes k-mers |
| `-t` | 1 | CPU threads |
| `--max-reads` | auto | Maximum reads used |
| `--reduce-reads-for-coverage` | auto | Downsampling |
| `-s` | built-in seed | Reference seed sequence |
| `--genes` | built-in labels | Organelle gene identification |

---

## 16. In One Sentence

GetOrganelle works by identifying a small set of highly confident organelle reads, iteratively recruiting additional organelle-derived reads, assembling them with SPAdes, and then using graph topology, coverage, and organelle gene annotations to reconstruct the most likely complete circular organelle genome.