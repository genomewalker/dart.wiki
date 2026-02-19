# Methods and Model

AGP pipeline has three stages:

1. **Pass 1 (sample damage estimation)**
2. **Pass 2 (damage-aware gene prediction)**
3. **Post-mapping annotation (`damage-annotate`)**

## Two-channel sample damage validation

- **Channel A:** terminal nucleotide enrichment
- **Channel B:** stop-codon conversion enrichment near termini

If Channel A indicates damage but Channel B fails validation, sample-level damage is treated as artifact-like to reduce false positives.

## Per-read damage probability

Each read receives a `p_read` value from terminal signal and sample-level model parameters.

## Bayesian evidence fusion in `damage-annotate`

Posterior combines:

- terminal evidence (`p_read`)
- site evidence (damage-consistent substitutions)
- identity evidence

with additive log-odds contributions.

## EM reassignment

Reads mapping to multiple references are reassigned using EM responsibilities (`gamma`) before protein-level aggregation.

---

This page is the concise operator summary. Keep mathematical derivations and calibration notes in separate subpages as needed.
