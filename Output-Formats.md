# Output Formats

> **Status as of 2026-10-16** (DART `main`, commit 78d253b). Column lists match the headers the code
> writes. What the values mean: [[Interpreting Results]].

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
>69_B2_..._seq-18---0:ancient:+:10838:10884:46:None_+_2_0 3..44 length=14aa damage_pct=0 p_damaged=0.5 log_lr=0.5 dmg_info=0 aa_corr=0 stop_fix=0 corr_score=0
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
block is a separately ZSTD-compressed chunk. Name dictionaries are front-coded and compressed. The
footer repeats the magic so truncation is detected.

Per-alignment fields:

| Field | Type | Description |
|-------|------|-------------|
| `read_idx`, `ref_idx` | uint32 | Dense read / reference ids (names via the dictionaries) |
| `bit_score` | float | MMseqs2 bit score |
| `damage_score` | float | Per-read damage prior from the AGD (`hits2emi --damage-index`) |
| `evalue_log10` | float | log10 e-value |
| `identity_q` | uint16 | Identity × 65535 |
| `aln_len` | uint16 | `max(q span, t span) + 1` |
| `qstart`, `qend`, `tstart`, `tend` | uint16 | 1-based alignment coordinates |
| `qlen`, `tlen` | uint16 | Query / target length (aa) |
| `dmg_k`, `dmg_m`, `dmg_ll_a`, `dmg_ll_m` | uint16 / float | Alignment damage evidence: damage-consistent hits, opportunities, ancient / modern log-likelihoods |
| `qaln`, `taln` | string | Aligned query / target sequences |

Coordinates and lengths are 16-bit, so references longer than 65,535 residues are not representable.
`dart emi-verify` checks the invariants.

## Per-read TSV (`damage-annotate -o`)

One row per assigned read:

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
gamma_null em_reject_reason
```

## Gene summary (`--gene-summary`)

```
target_id n_reads eff_reads n_damage_reads eff_damage_reads n_ancient n_modern n_undetermined
ancient_frac ci_low ci_high mean_posterior mean_identity breadth abundance depth_std
depth_evenness n_unique_starts start_diversity start_span positional_score terminal_middle_ratio
avg_aln_len std_aln_len coverage_deviance completeness_fhat coverage_weight abundance_adjusted
```

## Protein summary (`--protein-summary`, `--protein-filtered`)

75 columns, in groups:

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

## `.dcx` interchange (`damage-annotate --dcx`)

Columnar per-library file for downstream SAAV analysis: grain A holds per-read alignment and EM
fields (`gamma`, posterior, `em_keep`, target interval, identity), grain B per-site substitutions
(reference / observed amino acid and codon, `p_damage`). With `--emit-multimap`, the top-K EM
candidates per read are written instead of only the best one.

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
