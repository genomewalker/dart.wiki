# Formal Model and Proof Roadmap

## Goal

Define one explicit probabilistic model for DART that:

1. Matches the existing pipeline behavior.
2. Replaces hand-tuned heuristics with priors/likelihood terms where possible.
3. Admits formal guarantees (monotone optimization, calibrated posteriors, controlled FDR under assumptions).

This document is the theory-to-code contract for that migration.

## Scope

Covers:

- Damage-aware read scoring (`src/frame_selector.cpp`, `src/sample_profile.cpp`, `src/damage_probability.cpp`)
- Multi-mapping EM (`include/dart/em_reassign.hpp`, `src/em_reassign.cpp`)
- Coverage-aware outer loop (`include/dart/coverage_em.hpp`, `src/coverage_em.cpp`)
- Protein-level Bayesian fusion (`include/dart/bayesian_damage_score.hpp`, `src/cli/cmd_damage_annotate.cpp`)
- FDR layer (`include/dart/fdr_estimator.hpp`)

## Symbols

- Reads: \(x_i\), \(i=1,\dots,N\)
- Candidate references/proteins: \(j \in \{1,\dots,M\}\)
- Reference abundance weights: \(\pi_j\), \(\sum_j \pi_j = 1\)
- Latent mapping for read \(i\): \(r_i\)
- Latent damage state for read \(i\): \(z_i \in \{A,M\}\) (ancient/modern)
- Latent frame+strand for read \(i\): \(f_i\)
- Sample damage parameters: \(\theta_D = (d_{\max}, \lambda_{5'}, \lambda_{3'}, b)\)
- Ancient fraction: \(\rho = P(z_i=A)\)
- Per-alignment score features: bit score \(S_{ij}\), optional alignment damage likelihoods \(\ell^A_{ij}, \ell^M_{ij}\)

## Proposed Generative Model

For each sample:

1. Draw reference proportions: \(\pi \sim \text{Dirichlet}(\alpha)\)
2. Draw ancient fraction: \(\rho \sim \text{Beta}(a_\rho, b_\rho)\)
3. Draw damage parameters: \(\theta_D \sim p(\theta_D)\) (weakly informative prior; bounded support)

For each read \(i\):

1. Draw reference \(r_i \sim \text{Categorical}(\pi)\)
2. Draw damage state \(z_i \sim \text{Bernoulli}(\rho)\)
3. Draw frame/strand \(f_i \sim p(f)\) (uniform unless prior knowledge exists)
4. Emit read sequence and alignment evidence:
   - \(x_i \sim p(x_i \mid r_i, z_i, f_i, \theta_D)\)
   - Alignment features \((S_{ij}, \ell^A_{ij}, \ell^M_{ij})\) treated as observed statistics from the same generative mechanism

Complete-data log posterior objective:

\[
\log p(\pi,\rho,\theta_D, r,z,f \mid x) =
\log p(\pi) + \log p(\rho) + \log p(\theta_D) +
\sum_i \log p(r_i \mid \pi) +
\sum_i \log p(z_i \mid \rho) +
\sum_i \log p(f_i) +
\sum_i \log p(x_i \mid r_i,z_i,f_i,\theta_D)
\]

## Inference Target

Use coordinate-ascent Variational EM on

\[
\mathcal{L}(q,\pi,\rho,\theta_D) =
\mathbb{E}_q[\log p(x,r,z,f,\pi,\rho,\theta_D)] - \mathbb{E}_q[\log q(r,z,f)]
\]

with factorized posterior \(q(r,z,f) = \prod_i q_i(r_i,z_i,f_i)\).

### E-step

Compute normalized responsibilities with log-sum-exp:

\[
\log q_i(j,z,f) \propto
\log \pi_j + \log p(z \mid \rho) + \log p(f) + \text{score}_{ijzf}
\]

where `score` is implemented from bit score + damage likelihood + frame likelihood terms.

### M-step

- \(\pi_j \propto \alpha_j - 1 + \sum_i q_i(r_i=j)\)
- \(\rho\) from Beta posterior on \(\sum_i q_i(z_i=A)\)
- \(\theta_D\) from weighted maximum likelihood (or MAP) on terminal substitution profiles

This subsumes current EM updates and sample-profile estimation under one objective.

## What Is Already Principled

- EM E/M structure with simplex projection and optional Dirichlet prior.
- Log-sum-exp normalization for stability.
- Coverage-aware outer loop as a deterministic reweighting loop with explicit stopping criterion.
- Bayesian log-odds fusion shape (terminal + sites + identity) once terms are explicitly tied to likelihood components.

## Current Heuristics To Reparameterize

1. Hard caps and gates (`site_cap`, `w0`, binary `damage_informative`, fixed identity cap).
2. Ad-hoc coverage penalties (`tau`, depth gates, clamp to `[w_min,1]`).
3. Heuristic classification cutoffs (`fident`, `z_bpa`, `delta_bits` thresholds).
4. Approximate FDR/PEP mixture assumptions (Gaussian null + exponential tail, stepwise threshold scans). Note: the threshold scan (`find_threshold_for_fdr`) previously broke on the first FDR exceedance; this early-exit bug was fixed in Phase 3 — the scan now covers the full range and returns the globally optimal threshold even when FDR is non-monotone due to decoy spikes.

Migration principle: convert each heuristic into either:

- an explicit prior parameter with posterior update, or
- a decision-theoretic threshold attached to a calibrated posterior loss.

## Proof Roadmap (Realistic Theorems)

### T1: ELBO Monotonicity

Under exact E-step normalization and exact/coordinate-wise M-step maximization, each iteration does not decrease ELBO.

Assumptions:

- Positive floors prevent log(0).
- M-step solves each block objective correctly.

### T2: Stationary-Point Convergence

With bounded objective and compact feasible set (simplex + bounded damage params), iterates converge to a stationary point.

### T3: Consistency of Damage-Decay Estimator

With i.i.d. terminal counts generated from the specified exponential-decay model and sufficient coverage, \(\hat{\theta}_D \to \theta_D^\*\).

### T4: Posterior Calibration (Asymptotic / Well-specified)

Under model correctness and identifiability, posterior ancient probabilities are calibrated.

### T5: FDR Control (Conditional)

Given valid null/decoy exchangeability assumptions, chosen threshold controls expected FDP at target level. Implementation: `find_threshold_for_fdr` scans the full threshold range (no early break) and returns the globally optimal threshold; the contract `estimate_fdr(threshold) ≤ target_fdr` is verified by `test_formal_model::test_fdr_control_contract`.

## Required Assumption Ledger

Maintain a machine-readable assumptions table in code/docs with status:

- `assumption_id`
- statement
- where enforced (runtime check/test)
- violated behavior/fallback

Examples:

- decoy exchangeability for FDR
- sufficient terminal opportunities for stable \(\theta_D\)
- bounded/reference-complete candidate database for identifiability

## Runtime Preconditions To Enforce

1. Non-degenerate sample-profile counts before fitting \(\theta_D\).
2. `min_weight > 0` and simplex validity in EM.
3. Probability clamps and finite log-likelihood checks on every iteration.
4. Explicit warning/fallback when assumptions for FDR calibration are not met.

## Test Plan for Formal Claims

1. ELBO monotonicity regression test on fixed synthetic datasets.
2. Synthetic recovery tests for \(\pi\), \(\rho\), and \(\theta_D\) across coverage/noise regimes.
3. Simulation-based calibration (SBC) for posterior probabilities.
4. FDR control simulation under matched and misspecified decoy regimes.
5. Stress tests for edge cases (low counts, high multi-mapping ambiguity, extreme GC).

## Implementation Phases

### Phase 1: Instrumentation (no behavior change)

- Add unified objective/ELBO logging.
- Add assumption checks and diagnostics.
- Add monotonicity and finite-value assertions in EM loops.

### Phase 2: Unify Objective

- Refactor damage/profile and EM updates into one coordinator module with shared sufficient statistics.
- Keep legacy mode behind feature flag.

### Phase 3: Replace Heuristics

- Recast caps/gates as priors or latent-variable terms.
- Move thresholds to explicit decision layer with calibrated loss.

### Phase 4: Proof + Validation Pack

- Ship theorem statements and proof sketches in docs.
- Ship synthetic benchmarks/tests that exercise theorem preconditions.

## Code Mapping Summary

- E-step/M-step/SQUAREM: `include/dart/em_reassign.hpp`, `src/em_reassign.cpp`
- Coverage outer loop: `include/dart/coverage_em.hpp`, `src/coverage_em.cpp`
- Damage parameter estimation: `src/sample_profile.cpp`
- Per-read/frame likelihood: `src/frame_selector.cpp`, `src/damage_probability.cpp`
- Protein-level posterior fusion: `include/dart/bayesian_damage_score.hpp`
- Decision + output path: `src/cli/cmd_damage_annotate.cpp`
- FDR utilities: `include/dart/fdr_estimator.hpp`

## Definition of Done

The model is considered “formalized” when:

1. Every score term in production maps to a term in the written objective.
2. Every hard heuristic is either removed or justified as a prior/decision parameter.
3. ELBO/objective monotonicity is tested in CI.
4. Calibration and FDR behavior are validated by simulation tests with published assumptions.
