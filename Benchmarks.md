# Benchmarks

This page tracks benchmark outcomes and links to reproducible inputs.

## In-repo benchmark fixture

A compact benchmark-derived fixture is included at:

- `examples/tutorial/data/benchmark_summary.tsv`

It contains per-sample summary rows (AT-rich + GC-rich) and is validated by CI smoke tests.

## Suggested benchmark structure

- **Quick headline metrics:** keep in README + this page
- **Per-sample plots/tables:** keep in wiki subpages
- **Raw intermediate artifacts:** keep outside git or as release assets

## Sections to maintain

1. Gene prediction quality (recall/precision/identity)
2. Read-level damage classification (AUC + threshold behavior)
3. Protein-level classification (EM-aggregated posterior)
4. Sample-level `d_max` validation vs external references

## Figure policy

Prefer linking versioned figures from the main repo (`docs/`) or release assets to avoid stale copies in wiki history.
