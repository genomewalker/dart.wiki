# Output Formats

## GFF3 (`predict`)

Example line:

```text
read_001  AncientGenePredictor  gene  1  150  0.85  +  .  ID=gene1;frame=0;conf=0.88;damage_signal=0.41;damage_pct=15.3;p_damaged=0.72
```

Common attributes:

- `frame`
- `conf`
- `damage_signal`
- `damage_pct`
- `p_damaged`

## AGD (`--damage-index`)

Binary index for fast per-read damage lookup in downstream annotation.

Contains (quantized):

- sequence/frame/strand metadata
- per-read damage probability
- terminal codon context

## EMI (`hits2emi` output)

Columnar alignment index consumed by `damage-annotate` and EM reassignment.

Core stored columns include:

- `read_idx` (read dictionary index)
- `ref_idx` (reference dictionary index)
- `bit_score`
- `damage_score`
- `qaln`, `taln`

`query_id`/`target_id` are resolved via EMI dictionaries.

## Annotated TSV (`damage-annotate`)

Key columns:

- `p_read`
- `posterior`
- `is_damaged`
- `damage_class`
- `ct_sites`, `ga_sites`
- `gamma`, `em_keep` (when EM enabled)
