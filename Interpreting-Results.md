# Interpreting Results

> Status as of 2026-10-25: checked against DART v2.0.1 (`82a84e4`, libtaph `933877c`): EM-weighted protein/gene summaries (`eff_reads`), damaged-read columns and `auth_binom_k/n` counted once per read on its best hit, candidate-specific multimap gamma, and the per-bin target-decoy FDR (`--null-fdr`, default 0.05; `null_q` column).

This page covers read assignment, damage evidence and protein authentication. Schemas: [[Output Formats]]. Flags: [[Command Reference]].

DART answers three questions in order:

1. **Where does each read belong?** EM scores candidate references and can reject or abstain on reads (`gamma`, `em_keep`, ...).
2. **Does this read look damaged?** Terminal, substitution and identity evidence give a per-read `posterior`.
3. **Is this protein ancient?** A per-protein binomial test on the damaged-read count (`auth_binom_*`, `protein_auth_tier`).

Only step 3 is a protein-level ancient call. A high per-read posterior is evidence, not a verdict.

---

## 1. Read assignment (EM columns)

| Column | Meaning |
|--------|---------|
| `gamma` | EM responsibility of the read's reported reference: the probability that the read came from it, given all its candidate hits. |
| `gamma_ancient` | The part of `gamma` attributed to ancient (damaged) reads. By default it is `gamma` × the read's `p_damaged` from the damage index, computed after the EM. It is reported only when the damage index calls the library π DETECTED; for any other library the column is empty in the TSV and absent from the `.dcx`. An empty value means "not estimated", not "modern". |
| `best_hit` | `1` when the EM's top reference equals the MMseqs2 best-bit-score hit. `0` means EM reassigned the read. |
| `em_keep` | `1` when the assignment is kept: `gamma ≥ --em-min-prob` (1e-6). Calibrated null rejection or abstention clears this flag; an uncalibrated null flag alone does not. |
| `em_keep_threshold` | The keep threshold applied. |
| `em_margin` | `gamma` of the top reference minus the second (0–1). Near 1 = unambiguous. |
| `em_ref_neff` | Effective competing real references, `1 / Σ gamma_real²`; real weights are normalized separately from the null. 1 = unique. |
| `em_ambiguous` | `1` when `em_reject_reason ≠ 0`, `em_margin < 0.5` or `em_ref_neff > 2`. Ambiguous reads are not damage or authentication evidence. Reads flagged by the null (bit `1` of `em_reject_reason`) are also left out of abundance by default (`--keep-null-flagged` keeps them); other ambiguous reads still count for abundance. |
| `gamma_null` | Responsibility of the null (spurious-hit) component in the EM. Informative with a calibration model; with the uncalibrated decoy null it stays near 0 and does not drive rejection. |
| `null_p` | Chance probability of the read's best hit: the probability that a decoy query gets a best hit in the same aligned-length bin with at least this bit score. `NA` without a null model or in an unfit bin. Small is good. |
| `null_q` | Per-bin target-decoy q-value of the best hit: the false discovery rate of keeping this read and every read in its bin that scores at least as high. Above `--null-fdr` (0.05) the read is flagged. `NA` without a hit, in an unfit bin, or under `--null-p-max`. |
| `em_reject_reason` | Bitmask, `0` = kept. `1` chance hit: `null_q > --null-fdr` (or `null_p > --null-p-max`) with the decoy null (`<emi>.null` or `--em-null-model`), or, with `--em-calib-model`, LLR ≤ −5 (or `gamma_null > --em-null-tau` without an LLR); `2` low margin; `4` high `neff`; `8` abstain (calibrated runs only): the evidence cannot separate a true hit from the null (LLR between the reject and keep thresholds). Values add, e.g. `6` = low margin + high neff. On the uncalibrated null path a `1` flags the read but leaves `em_keep` unchanged. |

Without a loaded null or calibration model, explicit `--no-null` runs have no null component: `gamma_null` is uninformative and bits `1` and `8`
cannot fire (`cmd_damage_annotate.cpp`), so reads from proteins absent from the database can be force-mapped to a homolog. The same holds for
a `<emi>.null` in which no bin is fitted (the stderr `Null model:` line says `0 own, 0 pooled, 6 unfit of 6 bins`). Use the decoy null (`hits2emi --decoy-hits`,
`dart null`) or a calibration model when absent-source reads are part of the intended analysis.

**Abundance is soft credit.** With EM enabled, protein and gene summaries credit each
retained candidate to its own reference, weighted by that candidate's `gamma`. Use
`eff_reads` for abundance. `n_reads` counts assignments and can sum to more than the
number of input reads. Retained weights are not renormalized after candidate filtering,
so total effective mass can be lower than the input read count. This applies whether
or not `--emit-multimap` is requested; that flag controls per-read output. Library-wide
damage statistics still use one best-hit alignment per read. `--no-em` keeps best-hit
assignment.

## 2. Per-read damage evidence

The posterior combines three log Bayes factors with a prior: the library's own π when it is DETECTED, otherwise 0.10 (`--prior-ancient` or `--auto-prior-ancient` override it):

```
posterior = logistic( logit(prior) + logBF_terminal + logBF_sites + logBF_identity )
```

| Column | Meaning |
|--------|---------|
| `p_read` | Stored reference-free terminal-damage score from AGD; its prior handling depends on library state. Inspect the library gate before interpreting it as a posterior. |
| `logBF_terminal` | Evidence from `p_read`, scaled by the sample's damage detectability. Zero when `p_read ≤ 0.01` or damage is undetectable. |
| `logBF_sites` | Evidence from damage-consistent substitutions (C→T / G→A classes) over susceptible positions; capped at ±`--site-cap` (3.0), absence evidence tempered by `--w0` (0.3). |
| `logBF_identity` | `20 × (fident − 0.90)`, clamped to ±5. |
| `posterior` | Probability that the read carries ancient damage. Always reported. |
| `is_damaged` | `1` if `posterior ≥ 0.7`, `0` otherwise, `.` when the sample's damage is not informative. |
| `damage_informative` | `1` when the sample has usable damage signal (detectability > 0). |
| `tier` | Which evidence is present: `none`, `sites` (substitutions only), `terminal` (strong `p_read ≥ --terminal-threshold` only), `convergent` (both). |
| `damage_class` | `ancient` if `posterior ≥ --ancient-threshold` (0.60), `modern` if `≤ --modern-threshold` (0.25), else `uncertain`. |
| `classification` | `ancient_confident` / `modern_confident` / `undetermined` by the same thresholds when damage is informative. When it is not, `ancient_likely` if `fident ≥ 0.90`, `z_bpa ≥ 0.5` and `delta_bits ≥ 5`, else `undetermined`. |
| `delta_bits` | Bit-score gap to the runner-up hit. |
| `bpa`, `z_bpa`, `length_bin` | Bits per aligned residue, its z-score within the read-length bin, and the bin (0: < 25 aa, 1: < 40, 2: < 60, 3: ≥ 60). |
| `ox_hits`, `ox_total`, `ox_fraction` | Gly→Cys substitutions / glycine positions: an oxidative-damage proxy, separate from deamination. |

The tier records which inputs contributed evidence; it is not a guarantee of correctness. Inspect the individual terms and library state alongside the posterior.

## 3. Protein authentication (`--protein-summary`)

The primary call tests the damaged-read count under a modern background rate. It uses eligible read records (`em_keep = 1`, non-ambiguous, with AGD evidence). The implementation treats these as independent observations; the count is not proof of molecular independence.

| Column | Meaning |
|--------|---------|
| `auth_binom_n` | Eligible reads with reference-free AGD evidence; integer counts, not `gamma` weights. Each read is counted once, on its best hit. |
| `auth_binom_k` | Of those, reads called damaged (`p_read > --per-read-damage-threshold`, default 0.5). |
| `auth_binom_logLR` | `k·ln(π/ε₀) + (n−k)·ln((1−π)/(1−ε₀))`: library damaged-read rate π vs modern rate ε₀ (`--modern-damage-rate`, 0.02). |
| `auth_binom_p_ancient` | `logistic(logLR)`, a flat-prior LR posterior. |
| `auth_binom_pvalue` | Exact one-sided binomial tail of `k` under ε₀. |
| `auth_binom_call` | `ancient` if `pvalue ≤ --auth-alpha` (0.05); `modern` otherwise; `undetermined_low_coverage` when `n` is below the minimum needed for 80% power at that level, or the library prior is unusable. |
| `protein_auth_tier` | Whether the call can be trusted: `detected` (library damage detected, call valid); `advisory` (library prior usable but damage not firmly detected); `unauthenticatable` (no usable library damage rate); `no_library` (no library prior at all). `_filtered` is appended when the protein fails a filter below. |
| `library_damage_state` | Library damage state from libtaph: 0 DETECTED, 1 TRACE, 2 NOT_DETECTED, 3 UNDETERMINED, 4 ANCIENT_CPG, 5 LOW_ABUNDANCE, 6 BELOW_FLOOR, 7 UNIDENTIFIED_INSUFFICIENT_LENGTH_STRUCTURE, 8 EXCESS_PRESENT_DECAY_UNAUTHENTICATED, 255 index without a state. |
| `p_protein_damaged_band_low/high` | Heuristic ±1.96·√(Σγ²) band around the protein damage score. Not a calibrated confidence interval. |
| `depurination_detected`, `purine_enrich_5p/3p` | Reserved; currently always `false` / `0`. |

**The library gate.** Authentication needs a usable library damage rate π: states 0, 1, 4 and 5
with a positive usable point. If the library has no usable pi, `damage-annotate` prints
`[libtaph gate] WARNING: library pi.state=N has no usable pi — every protein fails the damage gate
(library_not_authenticatable)` and no protein can be called ancient. Per-read posteriors are still
written. Use the library profile appropriate to the reads. A supplied sidecar can also carry an abstain state; its presence alone does not authenticate the library.

**Filters.** A protein fails (`*_filtered`, `filter_fail`) when it has fewer than `--min-reads` (3),
breadth < `--min-breadth` (0.10), depth < `--min-depth` (0.5), fewer than `--min-distinct-starts`
(2) start pairs when n_reads >=3, fewer than `--min-informative-reads` (3), or more than
`--max-single-molecule-frac` (0.5) of its evidence on one molecule. Failing zeroes
`protein_damage_confidence` but keeps `p_protein_damaged`.

**Reading it.** Report a protein as ancient when `protein_auth_tier = detected` and
`auth_binom_call = ancient`. `advisory` calls are suggestive. `undetermined_low_coverage` means
"not enough reads", not "modern".

## 4. Coverage (`ref-stats`)

`breadth` is covered positions / reference length (0–1) for one sample; `depth_mean` is aligned
target residues / covered positions; `avg_identity` is the mean alignment identity. With `--trim`,
`ceil(mean target span) + 10` positions at each end are ignored (still divided by the full length),
using the implementation's interval convention. Coverage is per library; compare
libraries explicitly rather than pooling them.

## Reading the profile JSON

DART doesn't read these fields, but they are the ones people tend to quote from a profile.

- **`pi_authentic`** (per length bin) says whether that bin's damaged fraction (`pi_damaged`,
  `pi_lo`, `pi_hi`) can be read as the fraction of damaged reads. It needs both a split
  interval and a DETECTED `tau_discriminator`. The tau cutoffs (35 and 80 bp) were calibrated
  on three labelled libraries. Check tau against libraries whose damage status you already know
  before you rely on the flag.
- **tau length.** `tau_discriminator.point` and `burial_fingerprint.tau_hat` are null when tau
  is not DETECTED. In that case the likelihood is flat from 10 to 400 bp, so any single number
  would mean little.
- **`w_length`** is deprecated and should not be used as evidence: it reads about 0.5 in every
  library. Use `tau_discriminator` instead.
- **Approximate curves.** tau and the short-bin damaged fraction come from per-bin profile
  likelihoods. If `channels.bulk_damage.converged` or `bins[].profile_converged` is false, treat
  them as approximate.

## Library profile: what DART consumes

The [libtaph JSON field guide](https://github.com/genomewalker/libtaph/blob/main/docs/interpretation.md) explains the full `fqdup profile --json` report. DART does **not** ingest that JSON: `predict --library-profile` reads its compact binary TDM1 `DamageSummary` sidecar. The supported v2/v3 payload restores the following profile values; v2 lacks the v3 prevalence field.

| TDM1 values | Effect in DART |
|---|---|
| `d_max_combined`, `d_max_5prime`, `d_max_3prime`, `d_max_cooc_point` | Damage amplitude for prediction and terminal evidence; the combined amplitude also feeds annotation detectability. |
| `lambda_5prime`, `lambda_3prime`, `fit_baseline_5prime`, `fit_baseline_3prime` | Per-end fallback decay shapes and backgrounds for terminal scoring. |
| `pi_shape_lambda`, `pi_shape_baseline`, `pi_shape_fitted`, `pi_shape_3p_lambda`, `pi_shape_3p_baseline`, `pi_shape_3p_fitted` | Preferred fitted terminal shapes when available, including the separate 3′ shape during prediction. |
| `library_type` | Selects SS C→T versus DS G→A evidence at the 3′ end; unresolved type is not a positive damage call. |
| `damage_validated`, `damage_artifact`, `channel_b_valid`, `terminal_shift_5prime`, `stop_decay_llr_5prime` | Validation/artifact gates and detectability inputs for downstream damage interpretation. |
| `pi_point`, `pi_state` | Per-read prior and library-state gate. DETECTED supports a prior-aware per-read posterior; otherwise DART emits a prior-free terminal ranking. Annotation accepts positive finite `pi_point` in states 0, 1, 4 or 5, with non-DETECTED states advisory. |
| `pi_damaged_point` | Library prior carried into AGD for the secondary protein score and, with a usable library state, the primary binomial authentication test. It is not independent corroboration of the terminal evidence. |

`predict` applies these values before scoring reads and writes per-read evidence plus a scalar subset into AGD. `damage-annotate` consumes AGD, not the original JSON or TDM1 file: it uses stored read evidence, amplitude/detectability and library prior/state for the outputs above. Oxidation and depurination registry calls, QC tables, confidence intervals and other JSON diagnostics are not imported as authentication evidence.

An unavailable `pi_damaged_point = -1` is not a numerical prior. With no surviving positive profile prior, the protein tier is `no_library` and primary authentication is undetermined; a positive prior with an unusable `pi_state` instead yields `unauthenticatable`. Current `DamageSummary::apply_to` leaves the existing profile prior unchanged for a negative value. Because prediction can self-profile before applying the sidecar, inspect the resulting AGD prior/state and `protein_auth_tier`: the sidecar sentinel alone does not guarantee `no_library`.
