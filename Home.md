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

**Site evidence (BF_sites).** The alignment is inspected for amino acid substitutions that are consistent with C→T or G→A damage: R→W, H→Y, Q→*, E→K, D→N, R→K. Each such substitution at a position near the read terminus contributes positive evidence; substitutions in the interior, where damage is rare, contribute near-zero evidence.

**Identity evidence (BF_identity).** Ancient proteins match their reference proteins *better* than modern spurious hits do, because they come from organisms genuinely related to the reference. Alignment identity above 0.90 provides modest positive evidence; low identity provides negative evidence.

EM reassignment resolves multi-mapping reads (reads that hit multiple reference proteins) by distributing them probabilistically based on alignment scores and damage probability, converging in 5–15 iterations.

The final output is a per-protein Bayesian posterior: the probability that a protein's read support reflects authentic ancient DNA rather than modern contamination or noise.

---

## Installation

Requires C++20 compiler (GCC 10+ or Clang 12+), CMake 3.18+, and zlib.

```bash
git clone https://github.com/genomewalker/agp.git
cd agp
mkdir build && cd build
cmake -DCMAKE_BUILD_TYPE=Release ..
make -j$(nproc)
```

---

## Documentation scope

- **README (this file):** installation, quick intro, command usage, and output schemas.
- **Wiki:** long-form methods derivations, benchmark deep dives, and figure-heavy discussion.

If you maintain both, keep CLI behavior and examples in README, and move evolving narrative analysis to the wiki: `https://github.com/genomewalker/agp/wiki`.

---

## Quick start

### 5-minute tutorial run (recommended)

AGP ships a reproducible tutorial in `examples/tutorial/` with:
- `reads.fq.gz` (KapK synthetic ancient reads)
- `ref_proteins.faa.gz` (matched reference subset)
- `run_tutorial.sh` (end-to-end pipeline)
- `data/benchmark_summary.tsv` (benchmark-derived fixture used for docs/tests)

Run it:

```bash
cd examples/tutorial
AGP=../../build/agp DB=./ref_proteins.faa.gz bash run_tutorial.sh
```

Equivalent core commands (from `run_tutorial.sh`):

```bash
# 1) predict
agp predict -i reads.fq.gz -o out/predictions.gff \
  --fasta-aa out/proteins.faa --damage-index out/predictions.agd --adaptive -t 8

# 2) search
mmseqs easy-search out/proteins.faa ref_proteins.faa.gz out/hits.tsv out/tmp \
  --format-output "query,target,fident,alnlen,mismatch,gapopen,qstart,qend,tstart,tend,evalue,bits,qlen,tlen,qaln,taln" \
  --threads 8

# 3) build EMI
agp hits2emi -i out/hits.tsv -o out/hits.emi --damage-index out/predictions.agd -t 8

# 4) damage annotation
agp damage-annotate --emi out/hits.emi --damage-index out/predictions.agd \
  -o out/annotated.tsv --gene-summary out/gene_summary.tsv --auto-calibrate-spurious -t 8
```

### Sample damage assessment only

If you only want a fast sample-level damage profile:

```bash
agp sample-damage reads.fq.gz
```

Output (JSON, current schema):
```json
{
  "version": "0.3.0",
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

Note: `d_max` values in `sample-damage` JSON are reported as percentages (0-100), not fractions.

### Full functional profiling pipeline (custom data)

```bash
# 1. Predict genes with damage model (produces proteins and damage index)
agp predict -i reads.fq.gz -o out.gff \
    --fasta-aa-masked search.faa \
    --damage-index out.agd \
    --adaptive

# 2. Search against a reference database with aDNA-optimized settings
mmseqs easy-search search.faa kegg_genes.faa hits.tsv tmp/ \
    --format-output "query,target,fident,alnlen,mismatch,gapopen,qstart,qend,tstart,tend,evalue,bits,qlen,tlen,qaln,taln"

# 3. Convert hits to columnar index (embeds damage probabilities)
agp hits2emi -i hits.tsv -o hits.emi --damage-index out.agd -t 16

# 4. Annotate hits with per-protein Bayesian damage scores
agp damage-annotate --emi hits.emi -o annotated_hits.tsv -t 16
```

The `--fasta-aa-masked` output replaces damage-induced stop codons with X so MMseqs2 can align across them.
If you have a VTML20 matrix, you can add `--sub-mat <VTML20.out> --seed-sub-mat <VTML20.out>` to `mmseqs easy-search`.

---

