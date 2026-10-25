# Benchmarks

> Status as of 2026-10-25: results below are historical, each labelled with the release that produced it. None has been rerun on DART v2.0.1 (`82a84e4`, libtaph `933877c`); libtaph, assignment calibration and protein authentication have changed since.

Benchmark scripts and processed data are in [`benchmark/`](https://github.com/genomewalker/dart/tree/main/benchmark).

## v1.1.0 frame selection

v1.1.0 added a contrastive wrong-frame null model (log-likelihood ratio against a 5-component mixture of frame-shifted coding sequences), an RC-strand null model for reverse-complement frames, and repaired-codon ancestor scoring at damage-induced stops. The adaptive margin threshold was recalibrated from 2.0 to 4.0 for the wider score range at `kLLRWeight = 2.0`.

10 million simulated reads per damage level (100 bp, Briggs 2007 damage model):

| Damage level | Top-1 accuracy | Δ vs v1.0.4 | Recall | Δ vs v1.0.4 | Stop-read recall | Δ vs v1.0.4 |
|---|---|---|---|---|---|---|
| None | 45.7% | +11.1% | 93.8% | +9.2% | 68.8% | +19.6% |
| Low | 47.9% | +15.1% | 93.8% | +9.3% | 69.1% | +20.1% |
| Medium | 52.1% | +18.3% | 93.3% | +7.8% | 69.1% | +15.1% |
| High | 51.4% | +12.5% | 92.7% | +8.1% | 70.7% | +16.9% |

*Top-1 accuracy*: the correct frame is the highest-scored prediction. *Recall*: the correct frame appears anywhere in the output. *Stop-read recall*: recall on reads containing a damage-induced stop codon.

MMseqs2 functional recall on one simulated library (4.4M reads, adaptive mode):

| Version | Recall | Precision | Proteins/read |
|---|---|---|---|
| v1.0.4 (6-frame) | 64.6% | 92.6% | 5.8 |
| v1.0.4 (adaptive) | 63.0% | 92.7% | 3.9 |
| v1.1.0 (adaptive) | 62.6% | 92.7% | 3.5 |

The 0.4-point recall drop against v1.0.4 adaptive comes with fewer candidates per read (3.5 vs 3.9) at the same precision.

## v1.0.4 gene prediction

18.3 million simulated ancient DNA reads from 10 libraries of a simulated community with known source proteins. A prediction counts as correct if it matches a reference protein at ≥90% identity (MMseqs2 protein alignment).

| Method | Recall | Precision | Mean identity |
|--------|--------|-----------|---------------|
| DART v1.0.4 | 67.6% | 97.2% | 96.2% |
| MMseqs2 blastx [Steinegger & Söding 2017] | 68.5% | 96.3% | 94.8% |
| FGS-rs [Van der Jeugt et al. 2022] | 19.1% | 95.3% | 94.2% |

Timing on 4.4M reads, 8 threads:

| Method | Predict | Search | Total |
|--------|---------|--------|-------|
| DART | 149 s | 4 min | ~6.5 min |
| MMseqs2 blastx | — | 10 min | ~10 min |
| FGS-rs | ~18 s | 4 min | ~4.5 min |

FGS-rs treats damage-induced stop codons as real stops and drops most damaged reads, which accounts for its low recall.

## v1.0.4 read-level damage classification

Per-read posterior from `damage-annotate`, 3.4 million reads from the same 10 simulated libraries (8 with ≥50 non-damaged reads):

| Group | AUC-ROC | P / R / F1 at best τ |
|-------|---------|----------------------|
| AT-rich | 0.857 | 98.4% / 73.3% / 0.840 at τ = 0.91 |
| GC-rich | 0.803 | — |
| Overall | 0.857 | |

<p align="center">
<img src="read_benchmark.png" width="800" alt="Read-level damage classification">
</p>

## v1.0.4 protein damage classification

`assign_mean_posterior` (EM-weighted mean read posterior per protein) on 50,868 proteins from 8 libraries with ≥50 non-damaged proteins each:

| Group | AUC-ROC | P / R / F1 at best τ |
|-------|---------|----------------------|
| AT-rich | 0.955 | 99.7% / 89.0% / 0.941 at τ = 0.89 |
| GC-rich | 0.956 | — |
| Overall | 0.883 | |

<p align="center">
<img src="protein_benchmark.png" width="800" alt="Protein damage classification">
</p>

Precision, recall and F1 are given for AT-rich libraries only. C→T deamination raises terminal T/(T+C) by about `d_max × (1 − baseline_C)`, so in GC-rich genomes the terminal signal is weak and the fitted `d_max` was near 0; a single posterior threshold does not carry across the two groups. The τ values above were the best thresholds on this simulation, not recommendations for real data.

These runs used in-memory SQUAREM EM. Current `damage-annotate` uses `compact_em_map` and reports a separate protein authentication call (`protein_auth_tier`, `auth_binom_call`); `assign_mean_posterior` is not that call. The streaming EM mode mentioned in older versions of this page has been removed.

## Sample-wide damage detection

Reference-free `d_max` against metaDMG [Michelsen et al. 2022] on 31 ancient metagenomes; eight shown:

| Library | metaDMG (%) | DART d_max (%) | Channel B LLR | Decision |
|---------|-------------|----------------|---------------|----------|
| A | 0.53 | 0.00 | negative | No damage (artifact) |
| B | 0.48 | 0.00 | negative | No damage (artifact) |
| C | 8.37 | 6.27 | positive | Validated |
| D | 9.49 | 3.77 | positive | Validated |
| E | 31.47 | 9.06 | positive | Validated |
| F | 39.50 | 39.00 | positive | Validated |
| G | 44.98 | 44.00 | positive | Validated |
| H | 55.82 | 42.00 | positive | Validated |

<p align="center">
<img src="damage_validation_scatter.png" width="600" alt="DART vs metaDMG">
</p>

r = 0.889 over 0–56% damage, mean bias −6.8 points. The estimands differ: metaDMG uses aligned reads only, DART uses all reads. Low-damage libraries with negative Channel B LLR were rejected as compositional artifacts.

## Reporting new results

State the DART and libtaph revisions, the input and truth definition, and the command line. Report gene prediction, functional search, read damage, protein authentication and runtime/memory as separate evaluations; they measure different things. `simulate` and `eval` cover the frame-selection truth workflow, and `fit-calib` fits the assignment calibration from labelled hits.
