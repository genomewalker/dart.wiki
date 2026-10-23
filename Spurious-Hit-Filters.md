# Spurious-Hit Filters

> Status as of 2026-10-23: checked against DART release/v2.0.0 `e8befa9` (libtaph `c3b3a5d`): decoy null with the per-read chance rule (`null_p`, default `--null-p-max 0.05`), sidecar version 2.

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

## Chance-hit rule (`null_p`)

The null model is `hits.emi.null` next to the EMI, written by `hits2emi --decoy-hits`.
With a decoy null, each read's best hit gets `null_p = w_b · (1 − exp(−exp(−(bits − mu_b)/beta_b)))`:
`b` is the aligned-length bin of the best hit, `mu_b` and `beta_b` the bin's Gumbel fit to decoy best
hits, and `w_b` the share of submitted decoys whose best hit landed in that bin. It is the chance
that a random query produces this outcome at all, not the tail within the bin: decoys that reach a
long bin are a selected set, so the conditional tail alone would flag good long alignments.
A read with `null_p > --null-p-max` (default 0.05) gets reject bit `1` and counts as ambiguous:
it leaves the authentication evidence, including reads with no mismatch that have no table row,
but stays in the modern-baseline pool, so `q_modern` and the other reads' posteriors do not move.
A smaller `--null-p-max` flags more reads, not fewer.

The `null reject:` lines give `S*` per bin, the bit score at which `null_p` reaches the threshold:
`S* = mu_b + beta_b · (−ln(−ln(1 − p/w_b)))`, `NA` when `w_b ≤ p`. A bin with `NA` never flags. On a
large protein database most decoy best hits are 7-12 aa long. At the default 0.05 only a bin
holding more than 5% of the decoys can flag, which is usually the 10-12 aa bin alone, where reads
below about the decoys' typical best score are flagged; 0.01 also reaches the 7-9 aa bin and 0.001
every bin up to 24 aa. With short peptides the flagged share grows quickly as the threshold drops,
so read the lines before trusting a run, and record the decoy count (`--decoy-fasta`): without it
`w_b` is per decoy with a hit, several times larger on a large database.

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
