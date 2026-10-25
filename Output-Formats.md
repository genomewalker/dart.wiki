# Output Formats

> Status as of 2026-10-25: checked against feature branch `null-drop-abundance` at `f347cbf` (base release/v2.0.0 `122bbc3`, libtaph `c3b3a5d`). Default null-flagged abundance exclusion is awaiting review, not merged into release.

Column lists below follow the emitted headers. Value interpretation: [[Interpreting Results]].

## GFF3 (`predict -o`)

```text
##gff-version 3
<read_id>  AncientGenePredictor  CDS  3  71  0.474  +  2  ID=<read_id>_gene0;damage_pct=0.0;p_damaged=0.611;aa_corr=0;stop_fix=0
```

Columns 4–5 are 1-based nucleotide coordinates on the read, column 6 the coding score, column 8 the
frame. Attributes:

| Attribute | Description |
|-----------|-------------|
| `damage_pct` | Per-read damage percentage |
| `p_damaged` | Per-read damage probability |
| `aa_corr` | Amino acids corrected by the damage model |
| `stop_fix` | Damage-induced stops corrected |

## Protein FASTA (`predict --fasta-aa`)

```text
>read_id_+_2_0 3..44 length=14aa damage_pct=0 p_damaged=0.5 log_lr=0.5 dmg_info=0 aa_corr=0 stop_fix=0 corr_score=0
```

The id is `<read>_<strand>_<frame>_<ordinal>`; the ordinal makes every ORF of a read unique. This is
the `query` id MMseqs2 reports and the key into the `.agd`.

## AGD damage index (`predict --damage-index`)

Binary, one record per ORF, for constant-time lookup by `hits2emi` and `damage-annotate`: sequence
length, frame and strand, per-read damage probability (`p_read`) and quantized terminal codon
context. The header carries the sample `d_max`, `lambda` and library damage state. `dart
damage-info file.agd [--json]` prints it.

## EMI v7 (`hits2emi`, `hits2emi-stream`, `emi-merge`)

Columnar alignment index read by `damage-annotate` and `ref-stats`. Older v5/v6 files are rejected
with `not an EMI v7 file`; rebuild them with the current `hits2emi`.

Layout: `header | block directory | read degree | read→block | read annotations | block chunks |
read-name dictionary | reference-name dictionary | footer`. Rows are sorted by read, then bit score
descending, then reference. Blocks hold about 65,536 rows and never split a read; each column of a
block is a separately compressed chunk. Hot-column codecs can be ZSTD or LZ4, as recorded in the header. Name dictionaries are front-coded and compressed. The
footer repeats the magic so truncation is detected.

Per-alignment fields:

| Field | Type | Description |
|-------|------|-------------|
| `read_idx`, `ref_idx` | uint32 | Dense read / reference ids (names via the dictionaries) |
| `bit_score` | float | MMseqs2 bit score |
| `damage_score` | float | Per-read damage score. `hits2emi --damage-index` copies the read's `p_damaged` from the AGD; `hits2emi-stream` leaves it at 0. `damage-annotate` takes `p_damaged` from `--damage-index` instead, so this column does not affect `gamma_ancient` |
| `evalue_log10` | float | log10 e-value |
| `identity_q` | uint16 | Identity × 65535 |
| `aln_len` | uint16 | `max(q span, t span) + 1` |
| `qstart`, `qend`, `tstart`, `tend` | uint16 | 1-based alignment coordinates |
| `qlen`, `tlen` | uint16 | Query / target length (aa) |
| `dmg_k`, `dmg_m`, `dmg_ll_a`, `dmg_ll_m` | uint16 / float | Alignment damage evidence: damage-consistent hits, opportunities, ancient / modern log-likelihoods |
| `qaln`, `taln` | string | Aligned query / target sequences |

Coordinates and lengths are 16-bit; do not assume longer values are preserved. `dart emi-verify` checks structural invariants, not biological correctness. Current writers leave per-read annotation arrays empty; retain the matching AGD for annotation.

## Per-read TSV (`damage-annotate -o`)

One row per reported read; reads without a retained assignment need not appear. This is not an audit of every input read:

```
query_id target_id evalue bits fident alnlen total_mismatches damage_consistent non_damage
ct_sites ga_sites high_conf damage_fraction max_p_damage p_damaged p_read posterior is_damaged
classification logBF_terminal logBF_sites logBF_identity m_opportunities k_hits q_eff tier
damage_class syn_5prime syn_3prime delta_bits bpa length_bin z_bpa damage_informative
ox_hits ox_total ox_fraction
```

With EM (the default) these are appended:

```
gamma gamma_ancient best_hit em_keep em_keep_threshold em_margin em_ref_neff em_ambiguous
gamma_null null_p null_q em_reject_reason
```

`null_p` is `NA` without a decoy null model or when the read's length bin is unfit.

## Gene summary (`--gene-summary`)

Use `eff_reads` for abundance. With EM enabled, each retained read/reference candidate
contributes its own responsibility (`gamma`) to that reference; `eff_reads` is their sum.
`n_reads` counts candidate assignments, not a partition of the input reads: a read can
count on more than one reference. Candidates below the keep threshold or outside the
retained pool lose their mass; DART does not renormalize the remaining weights.
`--emit-multimap` changes per-read output, not this summary rule. `--no-em` retains
best-hit assignment instead.

Whenever a null rule runs, reads carrying null-reject bit `0x1` are excluded by default
from both gene and protein summary inputs, with explicit or auto-discovered null models.
Their contribution disappears
from `n_reads`, `eff_reads`, `assign_*`, coverage, breadth, depth, damaged-read counts and
`auth_binom_k/n`; a target supported only by those reads has no summary row.
`--keep-null-flagged` restores their previous abundance treatment and is a harmless no-op
without a null model. Margin-only (`0x2`), high-neff-only (`0x4`) and calibrated
abstain-only (`0x8`) reads keep their existing treatment. Per-read TSV/DCX rows and their
null fields remain unchanged, as do the modern-baseline pool, library-wide damage
statistics and `null reject:` diagnostics. The additional `null drop:` line reports actual
removed read count and EM mass; the opt-out instead prints `null drop: off (--keep-null-flagged)`.
In the known-content calibration, 52.8% of true 10-12 aa hits were null-flagged and lose
their credit under the default, alongside chance hits. This short-hit sensitivity cost
is calibration-specific, not a universal error rate.

```
target_id n_reads eff_reads n_damage_reads eff_damage_reads n_ancient n_modern n_undetermined
ancient_frac ci_low ci_high mean_posterior mean_identity breadth abundance depth_std
depth_evenness n_unique_starts start_diversity start_span positional_score terminal_middle_ratio
avg_aln_len std_aln_len coverage_deviance completeness_fhat coverage_weight abundance_adjusted
```

## Protein summary (`--protein-summary`)

Columns in emitted order, grouped below:

| Group | Columns |
|-------|---------|
| Reads and damage | `protein_id n_reads eff_reads n_damage_reads n_damaged damage_sites terminal_5 terminal_3 max_p_damaged mean_p_damaged frac_damaged frac_damaged_all` |
| Damage confidence | `protein_damage_confidence damage_confidence_ungated delta_mle ci_lower ci_upper lrt_pvalue log_bf d_aa` |
| Alignment quality | `avg_delta_bits avg_bpa length_bin` |
| Positional / spurious filters | `n_unique_starts start_diversity start_span positional_score terminal_middle_ratio avg_aln_len std_aln_len` |
| EM-assigned reads | `assign_n_reads assign_eff_reads assign_n_damage_reads assign_eff_damage_reads assign_n_ancient assign_n_modern assign_n_undetermined assign_ancient_frac assign_ci_low assign_ci_high assign_mean_posterior assign_mean_identity assign_breadth assign_abundance assign_depth_std assign_depth_evenness` |
| Coverage model | `coverage_deviance completeness_fhat coverage_weight abundance_adjusted` |
| Oxidative / other damage | `ox_hits ox_total p_ox_protein any_damage_pass ox_detected ox_rate_terminal depurination_detected purine_enrich_5p purine_enrich_3p` |
| Filters | `pass_mapping_filter filter_fail max_ni_frac n_informative_reads` |
| Authentication | `p_protein_damaged p_protein_damaged_band_low p_protein_damaged_band_high protein_damage_prior library_damage_state protein_auth_tier auth_binom_k auth_binom_n auth_binom_logLR auth_binom_p_ancient auth_binom_pvalue auth_binom_call` |

The same abundance rule applies here: use `eff_reads` (or `assign_eff_reads`), not
`n_reads`, when comparing protein support. Damage evidence is also weighted by the
candidate's own `gamma`. The damaged-read columns (`n_damaged`, `mean_p_damaged`,
`frac_damaged`, `frac_damaged_all`) and `auth_binom_k`/`auth_binom_n` are integer counts, not
weighted abundance: each read is counted once, on its best hit, so one damaged read cannot
authenticate several candidate proteins. `max_p_damaged` and `eff_reads` use every credited
candidate.

## `.dcx` interchange (`damage-annotate --dcx`)

Columnar per-library file for downstream SAAV analysis: grain A holds per-read alignment and EM
fields (`gamma`, posterior, `em_keep`, target interval, identity), grain B per-site substitutions
(reference / observed amino acid and codon, `p_damage`). With `--emit-multimap`, the top-K EM
candidates per read are written instead of only the best one. Records are ordered by target and
start position; DART sorts them in memory, and spills sorted chunks to the EM tape directory only
when a library exceeds the 8 GiB sort budget (see [[File Formats and Memory]]).

## Damage profile JSON (`dart profile -o`, `fqdup profile --json`)

Both commands write the libtaph profile JSON, byte-identical for the same reads and options. The
[libtaph JSON field guide](https://github.com/genomewalker/libtaph/blob/main/docs/interpretation.md)
describes every field. `identity.libtaph_git_sha` records the libtaph build that wrote it.

Changes in v2.0.0 (libtaph c3b3a5d):

| Field | Change |
|---|---|
| `channels.bulk_damage.bins[].pi_authentic` | New. True when the bin has a damaged-fraction interval (`pi_identified`) and `tau_discriminator.state` is DETECTED. |
| `channels.bulk_damage.bins[].pi_damaged`, `pi_lo`, `pi_hi` | Now given when the damaged-read d_max clears the largest per-bin δ by 1.96 standard errors. The old `w_length > 0.5` rule no longer applies. |
| `tau_discriminator.point`, `burial_fingerprint.tau_hat` | Null unless `tau_discriminator.state` is DETECTED. |
| `channels.bulk_damage.w_length`, `slope_m` | Deprecated. Still written, but not used by anything. `w_length` reads about 0.5 in every library. |
| `qc.preservation.f_coh`, `evidence`, `score` | Lower than in earlier builds, since the term built from `w_length` is now 0. The preservation tier is not reported; the score is a diagnostic. |

## Coverage (`ref-stats`)

```
sample_id ref_id ref_length n_reads n_alns breadth depth_mean avg_identity
```

| Column | Description |
|--------|-------------|
| `sample_id` | `--sample` value |
| `ref_id`, `ref_length` | Reference name and length (aa) |
| `n_reads`, `n_alns` | Distinct reads / alignments on the reference |
| `breadth` | Covered positions / `ref_length` (0–1); trimmed with `--trim` |
| `depth_mean` | Aligned target residues (`tend − tstart + 1`, summed) / covered positions |
| `avg_identity` | Mean alignment identity |
