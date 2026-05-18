# Benchmarks

Benchmark headline results are kept here for quick reference; full per-sample plots/tables and interpretation should live in the project wiki to keep README focused for new users.

Benchmark scripts and processed data are in [`benchmark/`](https://github.com/genomewalker/dart/tree/main/benchmark).

### v1.1.0 frame selection improvements

v1.1.0 introduces a contrastive wrong-frame null model (log-likelihood ratio scoring against a 5-component mixture of frame-shifted coding sequences), RC-strand null model for reverse-complement frames, and repaired-codon ancestor scoring at damage-induced stops. The adaptive margin threshold was recalibrated (2.0 → 4.0) to match the expanded score range at kLLRWeight = 2.0.

Benchmarked on 10 million simulated reads per damage level (100 bp reads, Briggs 2007 damage model):

| Damage level | Top-1 accuracy | Δ vs v1.0.4 | Recall | Δ vs v1.0.4 | Stop-read recall | Δ vs v1.0.4 |
|---|---|---|---|---|---|---|
| None | 45.7% | +11.1% | 93.8% | +9.2% | 68.8% | +19.6% |
| Low | 47.9% | +15.1% | 93.8% | +9.3% | 69.1% | +20.1% |
| Medium | 52.1% | +18.3% | 93.3% | +7.8% | 69.1% | +15.1% |
| High | 51.4% | +12.5% | 92.7% | +8.1% | 70.7% | +16.9% |

*Top-1 accuracy*: correct frame is the highest-scored prediction. *Recall*: correct frame appears anywhere in output. *Stop-read recall*: recall on reads containing a damage-induced stop codon.

MMseqs2 functional recall on KapK-12-1-34 (4.4M reads, single sample, adaptive mode):

| Version | Recall | Precision | Proteins/read |
|---|---|---|---|
| v1.0.4 (6-frame) | 64.6% | 92.6% | 5.8 |
| v1.0.4 (adaptive) | 63.0% | 92.7% | 3.9 |
| v1.1.0 (adaptive) | **62.6%** | **92.7%** | 3.5 |

The −0.4% functional recall vs v1.0.4-adaptive is explained by fewer output candidates per read (3.5 vs 3.9); precision is identical, confirming the scoring improvements select better candidates. Full 10-sample benchmark update pending.

---

### Gene prediction (v1.0.4)

Benchmarked on 18.3 million synthetic ancient DNA reads from the KapK community (10 samples, known source proteins). A prediction is counted as correct if it matches any reference protein at ≥90% sequence identity (evaluated via MMseqs2 protein alignment).

**Functional matching (≥90% identity):**

| Method | Recall | Precision | Avg Identity |
|--------|--------|-----------|--------------|
| DART v1.0.4 | 67.6% | **97.2%** | **96.2%** |
| MMseqs2 blastx [Steinegger & Söding 2017] | **68.5%** | 96.3% | 94.8% |
| FGS-rs [Van der Jeugt et al. 2022] | 19.1% | 95.3% | 94.2% |

**Timing (4.4M reads, 8 threads):**

| Method | Predict | Search | Total |
|--------|---------|--------|-------|
| DART | 149 s | 4 min | ~6.5 min |
| MMseqs2 blastx | N/A | 10 min | ~10 min |
| FGS-rs | ~18 s | 4 min | ~4.5 min |

DART and BLASTX have equivalent functional recall (~68%), both far exceeding FGS-rs (19%). FGS-rs treats damage-induced stop codons as real stops, discarding most ancient reads. DART produces 1.4% higher identity hits than BLASTX and runs ~1.5× faster. Throughput: ~35,000 sequences/second (8 threads, SIMD).

### Read-level damage classification

`damage-annotate` assigns a per-read Bayesian posterior using terminal damage signal, alignment site evidence, and sequence identity. Evaluated on 3.4 million reads from 10 synthetic KapK samples (8 with ≥50 non-damaged reads):

| Group | AUC-ROC | P/R/F1 @ optimal τ |
|-------|---------|---------------------|
| AT-rich | **0.857** | 98.4% / 73.3% / 0.840 @ τ=0.91 |
| GC-rich | 0.803 | — (see note below) |
| Overall | 0.857 | |

<p align="center">
<img src="read_benchmark.png" width="800" alt="Read-level damage classification">
</p>

### Protein damage classification

After EM reassignment, `damage-annotate` computes `assign_mean_posterior`, the EM-weighted mean posterior across all reads assigned to a protein. Evaluated on 50,868 proteins (8 samples, ≥50 non-damaged proteins each):

| Group | AUC-ROC | P/R/F1 @ optimal τ |
|-------|---------|---------------------|
| AT-rich | **0.955** | 99.7% / 89.0% / 0.941 @ τ=0.89 |
| GC-rich | 0.956 | — (see note below) |
| Overall | 0.883 | |

<p align="center">
<img src="protein_benchmark.png" width="800" alt="Protein damage classification: AUC 0.955 AT-rich">
</p>

Averaging over multiple reads per protein substantially improves discrimination (+10% AUC for AT-rich, +15% for GC-rich).

**Note on GC-rich samples and threshold selection.** C→T deamination creates a T/(T+C) terminal enrichment proportional to `d_max × (1 − baseline_C)`. In GC-rich organisms (baseline C ~27%), this enrichment is inherently weak even at high damage rates; DART correctly sets d_max ≈ 0, and discrimination relies on alignment identity and EM posterior evidence rather than a damage magnitude signal. Consequently, a single classification threshold appropriate for AT-rich samples (where `d_max > 0`) is not meaningful for GC-rich samples. We therefore report precision/recall/F1 for AT-rich samples only; GC-rich performance is captured by AUC-ROC (threshold-independent). In practice, DART reports `d_max` per sample, allowing users to apply regime-specific thresholds.

**Recommended thresholds for real data:**
- AT-rich samples (d_max > 0): τ = **0.89** at protein level (P=99.7%, R=89.0%, F1=0.941), τ = **0.91** at read level (P=98.4%, R=73.3%, F1=0.840)
- GC-rich samples (d_max ≈ 0): rely on AUC/ROC; any threshold is sample-specific

**Note on streaming EM.** For very large EMI files, `damage-annotate` automatically switches to streaming EM (standard EM without SQUAREM acceleration) when estimated memory exceeds `--em-max-memory` (default 4 GB). Streaming mode has been validated to produce equivalent AUC on the KapK benchmark (AT-rich 0.949 vs 0.955, GC-rich 0.941 vs 0.956, Overall 0.879 vs 0.883). Benchmark numbers above were produced with in-memory SQUAREM EM.

### Sample-wide damage detection

DART estimates sample-wide damage without reference alignment. Validated against metaDMG [Michelsen et al. 2022] on 31 real ancient metagenomes:

| Sample | metaDMG (%) | DART d_max (%) | Channel B LLR | Decision |
|--------|-------------|---------------|---------------|----------|
| 0267130b40 | 0.53 | 0.00 | negative | No damage (artifact) |
| 83853d2471 | 0.48 | 0.00 | negative | No damage (artifact) |
| 68825e1df0 | 8.37 | 6.27 | positive | Validated |
| dc76c20bfb | 9.49 | 3.77 | positive | Validated |
| 521588e724 | 31.47 | 9.06 | positive | Validated |
| 7fe94f44b2 | 39.50 | 39.00 | positive | Validated |
| 55b0793258 | 44.98 | 44.00 | positive | Validated |
| dfb2272499 | 55.82 | 42.00 | positive | Validated |

<p align="center">
<img src="damage_validation_scatter.png" width="600" alt="DART vs metaDMG validation">
</p>

Correlation r = 0.889 across the full 0–56% damage range. Mean bias of −6.8% (DART underestimates relative to metaDMG) reflects different estimands: metaDMG analyses only aligned reads while DART analyses all reads. Channel B prevents false positives; low-damage samples (metaDMG < 2%) with negative Channel B LLR are correctly rejected as compositional artifacts.

---
