# Quick Start Tutorial

This page mirrors `examples/tutorial/run_tutorial.sh` and is the fastest way to verify AGP end-to-end.

## Inputs

Located in `examples/tutorial/`:

- `reads.fq.gz`: 50,000 synthetic ancient DNA reads from KapK sample KapK-12-1-37 (AT-rich community, ~25% C→T damage)
- `ref_proteins.faa.gz`: matched reference subset (13,681 of 149,276 proteins from the KapK reference catalogue)
- `data/benchmark_summary.tsv`: benchmark fixture used in tests

## Prerequisites

- Build AGP:
  ```bash
  cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
  cmake --build build -j8
  ```
- Install MMseqs2 (includes VTML20.out):
  ```bash
  conda install -c bioconda mmseqs2
  ```

---

## One-command run

```bash
cd examples/tutorial
DB=./ref_proteins.faa.gz bash run_tutorial.sh
```

---

## Step-by-step walkthrough

### Step 1 - Gene prediction

```bash
cd examples/tutorial
mkdir -p output/tmp

../../build/agp predict \
  -i reads.fq.gz \
  -o output/predictions.gff \
  --fasta-aa output/proteins.faa \
  --damage-index output/predictions.agd \
  --adaptive -t 8
```

**Output:**
```
Ancient Gene Predictor v0.4.0
Input: reads.fq.gz
Output: output/predictions.gff
Domain: gtdb
Threads: 8

[Pass 1] Scanning for damage patterns...
  Reads: 50000 | 5' damage: 28.6% | 3' damage: 26.3% | 4.1 s

[Pass 2] Gene prediction...
  Damage index: 192449 records
  Sequences: 50000 | Genes: 192449 | 2.0 s (25062 seq/s)

Done. Total runtime: 6.1 s
```

**What this means:**

- **Pass 1** scanned all 50,000 reads to estimate the damage level. The 28.6% 5′ damage and 26.3% 3′ damage confirm this is a highly degraded ancient sample - roughly 1 in 4 terminal cytosines was deaminated to uracil post-mortem.
- **Pass 2** used that damage estimate to predict genes with a damage-aware frame selector. It produced **192,449 predicted proteins** (≈3.8 per read on average), reflecting the short read length: each read can produce multiple short ORF candidates, and the scorer selects the most coding-consistent frame.
- The binary `.agd` damage index records per-read damage probability and terminal codon context - required by `damage-annotate` downstream.

---

### Step 2 - MMseqs2 search

```bash
mmseqs easy-search \
  output/proteins.faa \
  ref_proteins.faa.gz \
  output/hits.tsv \
  output/tmp \
  --search-type 1 --min-length 12 -e 10.0 --min-seq-id 0.86 -c 0.65 --cov-mode 2 \
  --sub-mat VTML20.out --seed-sub-mat VTML20.out \
  -s 2 -k 6 --spaced-kmer-pattern 11011101 \
  --format-output "query,target,fident,alnlen,mismatch,gapopen,qstart,qend,tstart,tend,evalue,bits,qlen,tlen,qaln,taln" \
  --threads 8
```

**Output (key lines):**
```
[=================================================================] 185.1K  ~10 s
Time for merging to hits.tsv: 0h 0m 0s 267ms
```

**What this means:**

- MMseqs2 searched 192,449 predicted proteins against 13,681 reference proteins and found **46,628 hits** - roughly 22,400 reads with at least one reference match (~45% of reads).
- **`--sub-mat VTML20.out`** uses a shallow substitution matrix (calibrated for ~20 PAM evolutionary distance) that delivers higher bits per aligned position than the BLOSUM62 default. For short aDNA reads (~23 aa), this amplifies the alignment signal from the few available positions, improving sensitivity without sacrificing specificity.
- **`--min-seq-id 0.86`** reflects that aDNA proteins are short and damage-corrupted - this threshold keeps true homologs while reducing spurious hits. The downstream Bayesian scorer removes remaining false positives.
- **`--cov-mode 2 -c 0.65`** requires the query (predicted protein) to be ≥65% covered, accommodating the short read lengths typical of aDNA (~70-100 bp, ≈23 aa).
- The alignment strings (`qaln`, `taln`) in the output are required by `hits2emi` to detect damage-consistent substitutions.

---

### Step 3 - Build EMI index

```bash
../../build/agp hits2emi \
  -i output/hits.tsv \
  -o output/hits.emi \
  --damage-index output/predictions.agd \
  -t 8
```

**Output:**
```
Lines: 46628 (scan: 3 ms), building dictionary...
  Embedded per-read damage scores from output/predictions.agd into EMI DAMAGE_SCORE
  Using AGD metadata for EMI header: d_max=0.251 lambda=0.424
  Dictionary: 133 ms (22367 reads, 13681 refs, 8 threads)
Parsed: 46628 rows, 22367 reads, 13681 refs in 249 ms (187261 rows/sec)
Written: output/hits.emi
Total time: 298 ms
Throughput: 155946 rows/sec
```

**What this means:**

- `hits2emi` converts the flat TSV into a columnar EMI format that `damage-annotate` can scan efficiently without loading everything into RAM.
- The **d_max=25.1%** and **lambda=0.424** read from the AGD index confirm the damage model: ~25% of cytosines at the very terminal position are deaminated, with the signal decaying exponentially (half-life ≈ 1/0.424 ≈ 2.4 amino acids from the terminus).
- The 22,367 unique reads map to 13,681 reference proteins - meaning nearly every reference protein in this subset was matched by at least one read, consistent with the synthetic benchmark design.

---

### Step 4 - Damage annotation

```bash
../../build/agp damage-annotate \
  --emi output/hits.emi \
  --damage-index output/predictions.agd \
  -o output/annotated.tsv \
  --gene-summary output/gene_summary.tsv \
  --auto-calibrate-spurious \
  -t 8
```

**Output:**
```
Loaded damage index: 192449 records
Index d_max: 25.1%  |  lambda: 0.424  |  Damage informative: yes

EMI metadata:
  Alignments: 46628  |  Reads: 22367  |  References: 13681

EM reassignment:
  Converged in 8 iterations  |  Log-likelihood: 4848100.99
  Unique mappers: 13011  |  Multi-mappers: 9356
  Reassigned vs bitscore-best: 8.1%
  Mean EM margin (top1−top2): 0.892

Annotation runtime: 29 ms (8624 reads with mismatches)
Reads with damage-consistent sites: 5962  |  Total sites: 6722
  C→T class: 2189  |  G→A class: 4533  |  High confidence: 2470

Bayesian scoring:
  q_modern (baseline substitution rate): 0.00500
  Damage detectability: 0.551
  Identity evidence: enabled

Auto-calibration (n=397 genes): min_positional_score=0.786
Gene summary: 591/7645 genes after filtering

Summary: assigned_reads=21819, mismatch_reads=8624, reads_with_damage_sites=5962
Runtime: 186 ms
```

**What this means:**

- **EM reassignment** resolves the 9,356 reads that map to multiple reference proteins. After 8 iterations, 8.1% of reads were reassigned from the bitscore-best hit to a higher-probability target when accounting for damage and reference coverage. The high EM margin (0.892) means most reassignments were unambiguous.
- **Damage-consistent sites:** 5,962 of the 8,624 reads with alignment mismatches show substitutions consistent with C→T (5′) or G→A (3′) deamination. With 6,722 total sites (2,189 C→T, 4,533 G→A) this is a classic double-stranded aDNA profile - the 3′ G→A excess over 5′ C→T reflects the symmetric deamination expected from double-stranded libraries.
- **Bayesian scorer** combines three evidence streams per read: (1) `p_read` from the AGD index (terminal damage probability from Pass 1), (2) `logBF_sites` from the alignment mismatches, and (3) `logBF_identity` from sequence identity relative to the reference. Reads with no alignment mismatches still get a damage score from `p_read` alone.
- **Auto-calibration** (`--auto-calibrate-spurious`) sets the minimum positional score threshold (0.786) from the empirical distribution of 397 well-covered genes. Proteins below this threshold are filtered out of the gene summary as likely spurious hits.
- **Gene summary:** 591 proteins pass all filters and are reported in `gene_summary.tsv` with per-protein damage statistics, coverage metrics, and ancient/modern read counts.

---

## Key output files

| File | Description |
|------|-------------|
| `output/predictions.gff` | Gene predictions in GFF3 format (one gene per read) |
| `output/proteins.faa` | Predicted protein sequences |
| `output/predictions.agd` | Binary per-read damage index |
| `output/hits.tsv` | MMseqs2 alignment table (16-column BLAST-8 format) |
| `output/hits.emi` | Columnar index for damage-annotate |
| `output/annotated.tsv` | Per-read damage posteriors and classification |
| `output/gene_summary.tsv` | Per-protein damage statistics (591 filtered genes) |

---

## Interpreting `annotated.tsv`

Key columns:

| Column | Meaning |
|--------|---------|
| `p_read` | Per-read terminal damage probability from Pass 1 (0-1) |
| `ct_sites` / `ga_sites` | Count of C→T / G→A damage-consistent alignment mismatches |
| `posterior` | Bayesian damage posterior: P(ancient \| alignment evidence) |
| `is_damaged` | `true` if `posterior ≥ 0.7` (Youden-optimal threshold) |
| `tier` | Evidence tier: `none`, `sites`, `terminal`, or `convergent` |
| `em_keep` | Whether the read survived EM reassignment |

A `posterior` near 1.0 means the read shows strong, convergent ancient damage evidence (high `p_read` from Pass 1 + damage mismatches in the alignment). A `posterior` near 0 means a modern hit or a read with no detectable damage signal. Reads with `posterior` between ~0.3-0.7 are ambiguous - they may be undamaged ancient reads or very short reads with limited evidence.

In this tutorial dataset (AT-rich community, 25% damage), you should expect ~40% of annotated reads to have `posterior ≥ 0.5`.

---

## Compare against expected outputs

```bash
diff output/predictions.gff expected/predictions.gff
diff output/annotated.tsv expected/annotated.tsv
```
