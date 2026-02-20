# Output Formats

## GFF3 (`predict`)

Example line:

```text
read_001  AncientGenePredictor  gene  1  150  0.85  +  .  ID=gene1;frame=0;conf=0.88;damage_signal=0.41;damage_pct=15.3;p_damaged=0.72
```

| Attribute | Description |
|-----------|-------------|
| frame | Reading frame used for the prediction |
| conf | Prediction confidence derived from sequence length and coding score |
| damage_signal | Per-read damage signal score |
| damage_pct | Estimated damage percentage at the sample level |
| p_damaged | Per-read damage posterior from prediction |

## AGD (`--damage-index`)

Binary format for O(1) per-read damage lookup. Contains sequence length, frame, strand, damage probability, and terminal codon information. Required by `damage-annotate`.

Contains (quantized):

- sequence length, frame, and strand metadata
- per-read damage probability
- terminal codon context (5' and 3')

## EMI (`hits2emi` output)

Columnar alignment index consumed by `damage-annotate` and EM reassignment. Stores MMseqs2 alignments in a memory-efficient columnar layout optimised for streaming EM and damage annotation.

**Core stored columns (EMI schema):**

| Column | Type | Description |
|--------|------|-------------|
| read_idx | uint32 | Read identifier index |
| ref_idx | uint32 | Reference protein identifier index |
| fident | float32 | Fractional sequence identity |
| bits | float32 | Bit score |
| qaln | string | Query alignment string (required for damage detection) |
| taln | string | Target alignment string |
| damage_score | float32 | Per-read damage prior (from AGD when provided) |

`query_id` / `target_id` are resolved via EMI name dictionaries; `damage-annotate` exposes them in TSV output.

## Annotated Hits TSV (`damage-annotate`)

Per-read output from `damage-annotate`:

| Column | Description |
|--------|-------------|
| p_read | Per-read damage probability from DART predict |
| ct_sites | C→T substitution count at protein level |
| ga_sites | G→A substitution count at protein level |
| posterior | Bayesian posterior probability of damage |
| is_damaged | 1 if posterior >= threshold |
| em_keep | 1 if read assignment passes EM posterior filter |
| gamma | EM responsibility for the selected target |
