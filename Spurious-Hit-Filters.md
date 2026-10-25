# Spurious-Hit Filters

> Status as of 2026-10-25: checked against DART v2.0.1 (`82a84e4`, libtaph `933877c`): decoy null with the per-bin target-decoy FDR (`--null-fdr`, default 0.05; `null_q` column), sidecar version 2.

These filters describe assignment coverage. They are separate from the EM null model and from protein damage authentication. Neither coverage pattern proves that a hit is true or false.

## Positional score

`--min-positional-score` defaults to 0 (off). The score is:

```text
positional_score = sqrt(start_diversity * start_span)
```

The accumulators measure distinct start positions or start pairs and their span relative to reference length. Concentrated starts lower the score. The assigned-read and protein accumulators use different start keys, so their counts need not be identical.

## Terminal-to-middle coverage

`--min-terminal-ratio` defaults to 0 (off). The ratio compares coverage at both ends of a reference with its middle, using the smaller terminal mean and a read-length geometry correction. A low value can reflect an internal-domain match, but incomplete sampling or nonuniform biological coverage can also produce it. It is not an assay of damage at read termini.

## Auto-calibration

`--auto-calibrate-spurious` considers references with at least 10 assigned reads and three distinct starts. It changes thresholds only when at least 100 references qualify. It uses the index `n / 20` of each sorted score list, and floors the inferred terminal ratio at 0.20. It raises the positional threshold only if the inferred value exceeds the configured value.

An explicit `--min-terminal-ratio` is preserved, including zero. For example, this calibrates the positional score while disabling the terminal ratio filter:

```bash
dart damage-annotate --emi hits.emi --damage-index predictions.agd \
  --auto-calibrate-spurious --min-terminal-ratio 0 -o annotated.tsv
```

Auto-calibration itself neither guarantees a false-discovery rate nor accounts for every preservation bias.

## Chance-hit rule (`null_q`, `null_p`)

The null model is `hits.emi.null` next to the EMI, written by `hits2emi --decoy-hits`.
With a decoy null, each read's best hit gets `null_p = w_b · (1 − exp(−exp(−(bits − mu_b)/beta_b)))`:
`b` is the aligned-length bin of the best hit, `mu_b` and `beta_b` the bin's Gumbel fit to decoy best
hits, and `w_b` the share of submitted decoys whose best hit landed in that bin. It is the chance
that a random query produces this outcome at all, not the tail within the bin: decoys that reach a
long bin are a selected set, so the conditional tail alone would flag good long alignments.
By default the reject rule is a per-bin target-decoy false discovery rate. `Q` is the number of
queries searched: the record count of `--damage-index` (one record per predicted protein), or
`--null-queries N` when the searched set differs. `Q · null_p` is the number of chance best hits
expected at or above a read's score in its bin. Within each bin damage-annotate ranks the reads by
bit score, divides the expected chance hits at each score by the reads at or above it, and takes
the running minimum from below. That is the read's q-value, written as `null_q`: the false
discovery rate of keeping it and every read above it. Every query counts, including those with a
true hit, so the rule is conservative. `null_q` is `NA` without a hit, in an unfit bin, or under
`--null-p-max`.

A read with `null_q > --null-fdr` (default 0.05) gets reject bit `1` and counts as ambiguous: it
leaves the authentication evidence, including reads with no mismatch that have no table row, but
stays in the modern-baseline pool, so `q_modern` and the other reads' posteriors do not move.
By default it is also left out of protein and gene abundance (`n_reads`, `eff_reads`, coverage,
the damaged-read counts and `auth_binom_k/n`); `--keep-null-flagged` keeps its credit. The `-o`
per-read table and `--dcx` are unchanged and still carry `null_q` and `em_reject_reason`. Reads flagged only
for low margin, high neff or calibrated abstain are not dropped.
Because `null_q` is in the table, a stricter cutoff is a filter on one run's output.

`--null-p-max P` replaces the FDR with a fixed per-query chance: a read is flagged when
`null_p > P`. Only a bin holding more than `P` of the decoys can then flag, so on a large database
0.05 flags nothing; a smaller `P` flags more reads, not fewer. The two options are exclusive.
Without a damage index or `--null-queries`, damage-annotate cannot count the queries, falls back to
`null_p > 0.05` and says so.

At the end damage-annotate prints one `null reject:` line per bin. Under the FDR rule it gives the
reads, the share flagged, `chance` (the chance best hits expected in the bin, `Q · w_b`) and the
lowest kept bit score (`NA` when nothing in the bin is flagged). Under `--null-p-max` it gives
`S* = mu_b + beta_b · (−ln(−ln(1 − p/w_b)))`, the score below which the bin flags (`NA` when
`w_b ≤ p`, so the bin never flags). `hits2emi --decoy-hits` requires the decoy count
(`--decoy-fasta` or `--decoys-submitted`). An older sidecar without it (count `0`) falls back to
`w_b` per decoy with a hit, several times larger on a large database.

## Other filters and presets

| Setting | Default |
|---|---:|
| Minimum reads | 3 |
| Minimum breadth | 0.10 |
| Minimum depth | 0.5 |
| Minimum distinct starts, checked when n_reads >=3 | 2 |
| Minimum informative reads | 3 |
| Maximum single-molecule evidence fraction | 0.5 |

DART 2.0 removed `--preset`. To get the old settings, pass the flags yourself. Loose (exploratory, not an authentication verdict): `--min-reads 1 --min-breadth 0 --min-depth 0 --min-damage-sites 1 --min-informative-reads 1 --max-single-molecule-frac 1 --min-distinct-starts 0`. Strict: `--min-reads 5 --min-breadth 0.2 --min-depth 1.0 --min-damage-sites 5 --auto-calibrate-spurious`.

A protein can retain its secondary damage probability while failing the filters; inspect `pass_mapping_filter`, `filter_fail` and `protein_auth_tier`. Low coverage is not evidence of modern origin. Choose filters from the intended analysis and evaluate their effect rather than selecting them by a damage-percentage or taxonomic shortcut.
