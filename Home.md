# AGP: Ancient Gene Predictor

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

AGP translates ancient DNA (aDNA) reads into proteins for functional annotation. It predicts protein-coding genes from short, degraded metagenomic sequences while accounting for post-mortem DNA damage that corrupts standard translation.

## Overview

<p align="center">
<img src="https://raw.githubusercontent.com/genomewalker/agp/main/docs/agp_pipeline.svg" width="700" alt="AGP pipeline: three-row overview">
</p>

The pipeline runs in three stages. **Pass 1** scans all reads to measure the sample's damage level. **Pass 2** translates reads into proteins using that damage estimate to rescue genes that would otherwise be missed. **Functional annotation** searches those proteins against databases and scores each hit for authentic ancient damage.

---

## The problem: ancient DNA is chemically damaged

DNA degrades after death. The most common change is **deamination**: cytosines (C) spontaneously convert to uracil, which reads as thymine (T) during sequencing [Lindahl 1993]. This happens most at the *ends* of DNA fragments. Damage accumulates over time, but the rate is strongly modulated by preservation conditions (temperature, pH, water activity), so damage level reflects depositional environment as much as age [Briggs et al. 2007].

This causes two practical problems for bioinformatics:

1. **False stop codons.** A C→T change at certain codon positions turns a coding codon into a stop codon (e.g., CAA → TAA). Standard gene predictors see the stop and truncate or discard the gene, even though the *real* sequence had no stop there. A heavily damaged ancient sample can lose 30–50% of its genes this way.

2. **False positives.** Some modern samples happen to be rich in T at read termini due to biology, not damage. Naively measuring "how much T is at the ends" gives a false alarm. AGP uses a second, independent signal (stop codon conversion rates) to confirm whether the enrichment is real damage or just natural sequence composition.

---

## How it works

### Step 1: Measure damage without a reference genome

AGP scans all reads *before* any gene prediction to estimate how damaged the sample is. It uses two independent signals:

**Channel A: terminal nucleotide frequencies.** In a damaged sample, C→T events increase the fraction of T at read ends. AGP measures T/(T+C) at each position from the 5′ terminus and fits an exponential decay curve. The amplitude at position 0 is `d_max` (maximum damage rate), and the decay constant is `λ`.

**Channel B: stop codon conversion.** Codons CAA, CAG, and CGA are one C→T change away from becoming stop codons. AGP counts these stop-codon conversions separately at terminal versus interior positions. Real damage produces *more* stops near the ends. Natural composition variation does not; it produces equally elevated stops everywhere.

If Channel A fires but Channel B is flat, the sample is flagged as a **compositional artifact** and `d_max` is set to zero. This prevents false positives in AT-rich organisms where terminal T enrichment is biological rather than chemical.

The output is a `SampleProfile`: a compact damage model with `d_max`, decay constant `λ`, library type (single- or double-stranded), and a `damage_validated` flag.

### Step 2: Translate reads with damage awareness

Standard six-frame translation fails on ancient DNA because damage-induced stop codons break reading frames. AGP rescues genes in two ways:

**Damage-aware frame scoring.** Each candidate reading frame is scored using codon usage, hexamer patterns, and amino acid composition. In damage-aware mode, stop codons near the 5′ end are penalised less if they sit at positions where the sample's damage model predicts a high probability of C→T conversion. A stop that is 80% likely to be a damage artifact barely hurts the frame score; a stop in the middle of a long interior region counts heavily.

**Stop codon masking.** Stops with high damage probability are replaced by `X` in the output protein sequences (`--fasta-aa-masked`). This lets MMseqs2 search across the damaged position and match the true reference protein, recovering alignments that would otherwise fail.

Every read is assigned `p_read`, the probability that its terminal pattern reflects authentic ancient damage, stored in a binary index (`.agd`) for use downstream.

### Step 3: Search and score damage authenticity

Predicted proteins are searched against a reference database (KEGG, CAZy, viral proteins, etc.) with MMseqs2 [Steinegger & Söding 2017] using VTML20 [Müller & Vingron 2000], a low-divergence substitution matrix that penalises conservative amino acid changes less heavily than BLOSUM62, which suits the short, identity-preserving alignments typical of ancient DNA.

After search, `damage-annotate` scores each protein hit for authentic ancient damage using three lines of evidence fused in log-odds space:

**Terminal evidence (BF_terminal).** The per-read `p_read` from Pass 2.

**Site evidence (BF_sites).** The alignment is inspected for amino acid substitutions consistent with C→T or G→A damage: R→W, H→Y, Q→*, E→K, D→N, R→K. Each such substitution near the read terminus contributes positive evidence.

**Identity evidence (BF_identity).** Ancient proteins match their reference proteins *better* than modern spurious hits do. Alignment identity above 0.90 provides modest positive evidence; low identity provides negative evidence.

EM reassignment resolves multi-mapping reads by distributing them probabilistically based on alignment scores and damage probability, converging in 5–15 iterations.

The final output is a per-protein Bayesian posterior: the probability that a protein's read support reflects authentic ancient DNA rather than modern contamination or noise.

---

## Installation

Requires C++20 compiler (GCC 10+ or Clang 12+), CMake 3.18+, zlib, and zstd.

The easiest way to get all build dependencies is via conda:

```bash
conda env create -f environment.yml
conda activate agp
```

Then build:

```bash
git clone https://github.com/genomewalker/agp.git
cd agp
mkdir build && cd build
cmake -DCMAKE_BUILD_TYPE=Release ..
make -j$(nproc)
```

---

## Quick start

### 5-minute tutorial run (recommended)

AGP ships a reproducible tutorial in `examples/tutorial/` with:
- `reads.fq.gz` (KapK synthetic ancient reads)
- `ref_proteins.faa.gz` (matched reference subset)
- `run_tutorial.sh` (end-to-end pipeline)

Run it:

```bash
cd examples/tutorial
AGP=../../build/agp DB=./ref_proteins.faa.gz bash run_tutorial.sh
```

See [[Quick Start Tutorial]] for step-by-step commands and expected outputs.

### Sample damage assessment only

```bash
agp sample-damage reads.fq.gz
```

Output (JSON):
```json
{
  "version": "0.4.0",
  "input": "reads.fq.gz",
  "domain": "gtdb",
  "sequences": 50000,
  "damage": {
    "level": "HIGH DAMAGE",
    "d_max": 16.3,
    "lambda_5prime": 0.480,
    "lambda_3prime": 0.480,
    "damage_validated": true,
    "library_type": "double-stranded"
  }
}
```

`d_max` values are reported as percentages (0–100).

---

## Wiki pages

- [[Quick Start Tutorial]] — step-by-step pipeline with expected outputs
- [[Command Reference]] — all CLI flags
- [[Output Formats]] — GFF3, AGD, EMI, and TSV schemas
- [[Methods and Model]] — damage model math, Bayesian scoring, EM, frame scoring
- [[Benchmarks]] — gene prediction and damage classification results
