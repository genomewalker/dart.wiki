# Interpreting Results

> **Status as of 2026-10-16** (DART `main`, commit 78d253b). Explains the per-read EM and damage
> columns of `damage-annotate -o`, the authentication block of `--protein-summary`, and
> `ref-stats` coverage. Column lists are in [[Output Formats]]; flags in [[Command Reference]].

DART answers three questions in order:

1. **Where does each read belong?** EM assigns every read to a reference (`gamma`, `em_keep`, ...).
2. **Does this read look damaged?** Terminal, substitution and identity evidence give a per-read `posterior`.
3. **Is this protein ancient?** A per-protein binomial test on the damaged-read count (`auth_binom_*`, `protein_auth_tier`).

Only step 3 is a protein-level ancient call. A high per-read posterior is evidence, not a verdict.

---

## 1. Read assignment (EM columns)

| Column | Meaning |
|--------|---------|
| `gamma` | EM responsibility of the read's reported reference: the probability that the read came from it, given all its candidate hits. |
| `gamma_ancient` | The part of `gamma` attributed to the damaged component (computed afterwards; mapping itself is damage-free unless `--em-use-damage-mapping`). |
| `best_hit` | `1` when the EM's top reference equals the MMseqs2 best-bit-score hit. `0` means EM reassigned the read. |
| `em_keep` | `1` when the assignment is kept: `gamma ≥ --em-min-prob` (1e-6), and not rejected or abstained by the null model. |
| `em_keep_threshold` | The keep threshold applied. |
| `em_margin` | `gamma` of the top reference minus the second (0–1). Near 1 = unambiguous. |
| `em_ref_neff` | Effective number of competing references, `1 / Σ gamma²`. 1 = unique. |
| `em_ambiguous` | `1` when `em_reject_reason ≠ 0`, `em_margin < --em-min-margin` (0.5) or `em_ref_neff > --em-max-neff` (2.0). Ambiguous reads still count for abundance but are **excluded from damage and authentication evidence**. |
| `gamma_null` | Responsibility of the null (spurious-hit) component. Only meaningful with `--em-null-model`. |
| `em_reject_reason` | Bitmask, `0` = kept. `1` null-dominated: `gamma_null > --em-null-tau` with `--em-null-model`, or LLR ≤ `--em-reject-llr` when `--em-calib-model` is also loaded; `2` low margin; `4` high `neff`; `8` abstain (calibrated runs only) — the evidence cannot separate a true hit from the null (LLR between the reject and keep thresholds). Values add, e.g. `6` = low margin + high neff. On the uncalibrated null path a `1` flags the read but leaves `em_keep` unchanged. |

With `--no-null` there is no null component: `gamma_null` is uninformative and bits `1` and `8`
cannot fire (`cmd_damage_annotate.cpp:3450`), so reads from proteins absent from the database can be force-mapped to a homolog.
Use `--em-null-model` for any database that may not contain the true source.

## 2. Per-read damage evidence

The posterior combines three log Bayes factors with a prior (`--prior-ancient`, default 0.10):

```
posterior = logistic( logit(prior) + logBF_terminal + logBF_sites + logBF_identity )
```

| Column | Meaning |
|--------|---------|
| `p_read` | Terminal-damage probability of the read from the `.agd` index (libtaph). |
| `logBF_terminal` | Evidence from `p_read`, scaled by the sample's damage detectability. Zero when `p_read ≤ 0.01` or damage is undetectable. |
| `logBF_sites` | Evidence from damage-consistent substitutions (C→T / G→A classes) over susceptible positions; capped at ±`--site-cap` (3.0), absence evidence tempered by `--w0` (0.3). |
| `logBF_identity` | `20 × (fident − 0.90)`, clamped to ±5; off with `--no-identity`. |
| `posterior` | Probability that the read carries ancient damage. Always reported. |
| `is_damaged` | `1` if `posterior ≥ --threshold` (0.7), `0` otherwise, `.` when the sample's damage is not informative. |
| `damage_informative` | `1` when the sample has usable damage signal (detectability > 0). |
| `tier` | Which evidence is present: `none`, `sites` (substitutions only), `terminal` (strong `p_read ≥ --terminal-threshold` only), `convergent` (both). |
| `damage_class` | `ancient` if `posterior ≥ --ancient-threshold` (0.60), `modern` if `≤ --modern-threshold` (0.25), else `uncertain`. |
| `classification` | `ancient_confident` / `modern_confident` / `undetermined` by the same thresholds when damage is informative. When it is not, `ancient_likely` if `fident ≥ 0.90`, `z_bpa ≥ 0.5` and `delta_bits ≥ 5`, else `undetermined`. |
| `delta_bits` | Bit-score gap to the runner-up hit. |
| `bpa`, `z_bpa`, `length_bin` | Bits per aligned residue, its z-score within the read-length bin, and the bin (0: < 25 aa, 1: < 40, 2: < 60, 3: ≥ 60). |
| `ox_hits`, `ox_total`, `ox_fraction` | Gly→Cys substitutions / glycine positions: an oxidative-damage proxy, separate from deamination. |

**Reading it.** `convergent` reads with `posterior ≥ 0.6` are the strongest single-read evidence.
`terminal`-only reads depend entirely on the damage profile; `sites`-only reads on a few
substitutions. Short reads (`length_bin 0`) carry little evidence either way.

## 3. Protein authentication (`--protein-summary`)

The ancient call for a protein is a binomial test: among its independent reads (`em_keep = 1`,
not ambiguous), are more damaged than modern DNA would produce?

| Column | Meaning |
|--------|---------|
| `auth_binom_n` | Reads that count as evidence (integer molecules, not `gamma`-weighted). |
| `auth_binom_k` | Of those, reads called damaged (`p_read ≥ --per-read-damage-threshold`, 0.5). |
| `auth_binom_logLR` | `k·ln(π/ε₀) + (n−k)·ln((1−π)/(1−ε₀))`: library damaged-read rate π vs modern rate ε₀ (`--modern-damage-rate`, 0.02). |
| `auth_binom_p_ancient` | `logistic(logLR)`, a flat-prior LR posterior. |
| `auth_binom_pvalue` | Exact one-sided binomial tail of `k` under ε₀. |
| `auth_binom_call` | `ancient` if `pvalue ≤ --auth-alpha` (0.05); `modern` otherwise; `undetermined_low_coverage` when `n` is below the minimum needed for 80% power at that level, or the library prior is unusable. |
| `protein_auth_tier` | Whether the call can be trusted: `detected` (library damage detected, call valid); `advisory` (library prior usable but damage not firmly detected); `unauthenticatable` (no usable library damage rate); `no_library` (no library prior at all). `_filtered` is appended when the protein fails a filter below. |
| `library_damage_state` | Library damage state from libtaph: 0 DETECTED, 1 TRACE, 2 NOT_DETECTED, 3 UNDETERMINED, 4 ANCIENT_CPG, 5 LOW_ABUNDANCE, 6 BELOW_FLOOR, 7 UNIDENTIFIED_INSUFFICIENT_LENGTH_STRUCTURE, 8 EXCESS_PRESENT_DECAY_UNAUTHENTICATED, 255 index without a state. |
| `p_protein_damaged_band_low/high` | Heuristic ±1.96·√(Σγ²) band around the protein damage score. Not a calibrated confidence interval. |
| `depurination_detected`, `purine_enrich_5p/3p` | Reserved; currently always `false` / `0`. |

**The library gate.** Authentication needs a usable library damage rate π: states 0, 1, 4 and 5
with π > 0. In any other state `damage-annotate` prints
`[libtaph gate] WARNING: library pi.state=N has no usable pi — every protein fails the damage gate
(library_not_authenticatable)` and no protein can be called ancient. Per-read posteriors are still
written. Supplying the fqdup library profile (`predict --library-profile`) is the intended way to
get a usable π; self-profiles (`--allow-self-profile`) often end in an abstain state.

**Filters.** A protein fails (`*_filtered`, `filter_fail`) when it has fewer than `--min-reads` (3),
breadth < `--min-breadth` (0.10), depth < `--min-depth` (0.5), fewer than `--min-distinct-starts`
(2) start positions, fewer than `--min-informative-reads` (3), or more than
`--max-single-molecule-frac` (0.5) of its evidence on one molecule. Failing zeroes
`protein_damage_confidence` but keeps `p_protein_damaged`.

**Reading it.** Report a protein as ancient when `protein_auth_tier = detected` and
`auth_binom_call = ancient`. `advisory` calls are suggestive. `undetermined_low_coverage` means
"not enough reads", not "modern".

## 4. Coverage (`ref-stats`)

`breadth` is covered positions / reference length (0–1) for one sample; `depth_mean` is aligned
target residues / covered positions; `avg_identity` is the mean alignment identity. With `--trim`,
`ceil(mean target span) + 10` positions at each end are ignored (still divided by the full length),
which matches x-filter's breadth up to its off-by-one interval. Coverage is per library; compare
libraries explicitly rather than pooling them.

## Tutorial example

The tutorial (`examples/tutorial`) self-profiles its reads, and its library ends in state 3
(UNDETERMINED), so every protein is `unauthenticatable`. Its per-read results are still useful:
6,704 of 8,500 annotated reads have `posterior ≥ 0.5`. Run with an fqdup library profile to see
protein calls.
