# Benchmarks

Benchmark headline results are kept here for quick reference; full per-sample plots/tables and interpretation should live in the project wiki to keep README focused for new users.

### Gene prediction

Benchmarked on 18.3 million synthetic ancient DNA reads from the KapK community (10 samples, known source proteins). A prediction is counted as correct if it matches any reference protein at ≥90% sequence identity.

**Functional matching (≥90% identity):**

| Method | Recall | Precision | Avg Identity |
|--------|--------|-----------|--------------|
| DART | 67.6% | **97.2%** | **96.2%** |
| MMseqs2 blastx [Steinegger & Söding 2017] | **68.5%** | 96.3% | 94.8% |
| FGS-rs [Van der Jeugt et al. 2022] | 19.1% | 95.3% | 94.2% |

**Timing (4.4M reads, 8 threads):**

| Method | Predict | Search | Total |
|--------|---------|--------|-------|
| DART | 149 s | 4 min | ~6.5 min |
| MMseqs2 blastx | N/A | 10 min | ~10 min |
| FGS-rs | ~18 s | 4 min | ~4.5 min |

DART and BLASTX have equivalent functional recall (~68%), both far exceeding FGS-rs (19%). FGS-rs treats damage-induced stop codons as real stops, discarding most ancient reads. DART produces 1.4% higher identity hits than BLASTX and runs ~1.5× faster. Throughput: ~35,000 sequences/second (8 threads, SIMD).

<p align="center">
<img src="benchmark_comparison.png" width="700" alt="Method comparison: DART, BLASTX, FGS-rs">
</p>

### Read-level damage classification

`damage-annotate` assigns a per-read Bayesian posterior using terminal damage signal, alignment site evidence, and sequence identity. Evaluated on 3.4 million reads from 10 synthetic KapK samples (8 with ≥50 non-damaged reads):

| Group | AUC-ROC | P/R/F1 @ optimal τ |
|-------|---------|---------------------|
| AT-rich | **0.844** | 98.3% / 71.8% / 0.830 @ τ=0.75 |
| GC-rich | 0.788 | — (see note below) |
| Overall | 0.851 | |

<p align="center">
<img src="read_benchmark.png" width="800" alt="Read-level damage classification">
</p>

### Protein damage classification

After EM reassignment, `damage-annotate` computes `assign_mean_posterior`, the EM-weighted mean posterior across all reads assigned to a protein. Evaluated on 50,868 proteins (8 samples, ≥50 non-damaged proteins each):

| Group | AUC-ROC | P/R/F1 @ optimal τ |
|-------|---------|---------------------|
| AT-rich | **0.947** | 99.7% / 88.1% / 0.935 @ τ=0.96 |
| GC-rich | 0.940 | — (see note below) |
| Overall | 0.878 | |

<p align="center">
<img src="protein_benchmark.png" width="800" alt="Protein damage classification: AUC 0.947 AT-rich">
</p>

Averaging over multiple reads per protein substantially improves discrimination (+10% AUC for AT-rich, +15% for GC-rich).

**Note on GC-rich samples and threshold selection.** C→T deamination creates a T/(T+C) terminal enrichment proportional to `d_max × (1 − baseline_C)`. In GC-rich organisms (baseline C ~27%), this enrichment is inherently weak even at high damage rates; DART correctly sets d_max ≈ 0, and discrimination relies on alignment identity and EM posterior evidence rather than a damage magnitude signal. Consequently, a single classification threshold appropriate for AT-rich samples (where `d_max > 0`) is not meaningful for GC-rich samples. We therefore report precision/recall/F1 for AT-rich samples only; GC-rich performance is captured by AUC-ROC (threshold-independent). In practice, DART reports `d_max` per sample, allowing users to apply regime-specific thresholds.

**Recommended thresholds for real data:**
- AT-rich samples (d_max > 0): τ = **0.96** at protein level (P=99.7%, R=88.1%, F1=0.935), τ = **0.75** at read level (P=98.4%, R=71.3%, F1=0.827)
- GC-rich samples (d_max ≈ 0): rely on AUC/ROC; any threshold is sample-specific

**Note on streaming EM.** For very large EMI files, `damage-annotate` automatically switches to streaming EM (standard EM without SQUAREM acceleration) when estimated memory exceeds `--em-max-memory` (default 4 GB). Streaming mode has been validated to produce equivalent AUC on the KapK benchmark (AT-rich 0.949 vs 0.947, GC-rich 0.941 vs 0.940, Overall 0.879 vs 0.878). Benchmark numbers above were produced with in-memory SQUAREM EM.

### Sample-wide damage detection

DART estimates sample-wide damage without reference alignment. Validated against metaDMG [Michelsen et al. 2022] on 31 real ancient metagenomes:

| Sample | metaDMG (%) | DART d_max (%) | Channel B LLR | Decision |
|--------|-------------|---------------|---------------|----------|
| low_001 | 0.48 | 0.00 | −24,707 | No damage (artifact) |
| low_005 | 8.37 | 6.27 | +808 | Validated |
| low_009 | 31.47 | 9.06 | +39,631 | Validated |
| 69_34 | 39.50 | 39.00 | +5,332,371 | Validated |
| 119_48 | 44.98 | 44.00 | +3,818,288 | Validated |

<p align="center">
<img src="damage_validation_scatter.png" width="600" alt="DART vs metaDMG validation">
</p>

Correlation r = 0.81 across the full 0–55% damage range. The +4.4% bias reflects different estimands: metaDMG analyses only aligned reads while DART analyses all reads. Channel B prevents false positives; samples low_001–low_004 show elevated terminal T/(T+C) but negative Channel B LLR, correctly rejected as compositional artifacts.

---

