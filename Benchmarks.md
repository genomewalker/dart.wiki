# Benchmarks

This page tracks AGP headline benchmark outcomes and links to reproducible inputs.

## In-repo benchmark fixture (docs + tests)

Included file:

- `examples/tutorial/data/benchmark_summary.tsv`

This compact fixture contains representative AT-rich and GC-rich summary rows and is validated by repository tests.

## Gene prediction benchmark (KapK synthetic aDNA)

Dataset: 18.3M synthetic ancient reads across 10 samples.  
Match criterion: predicted protein matches any source reference at >=90% identity.

| Method | Recall | Precision | Avg identity |
|--------|--------|-----------|--------------|
| AGP | 67.6% | **97.2%** | **96.2%** |
| MMseqs2 blastx | **68.5%** | 96.3% | 94.8% |
| FGS-rs | 19.1% | 95.3% | 94.2% |

Timing on 4.4M reads (8 threads):

| Method | Predict | Search | Total |
|--------|---------|--------|-------|
| AGP | 149 s | 4 min | ~6.5 min |
| MMseqs2 blastx | n/a | 10 min | ~10 min |
| FGS-rs | ~18 s | 4 min | ~4.5 min |

## Read-level damage classification (`damage-annotate`)

Evaluation set: 3.4M reads from 10 synthetic KapK samples.

| Group | AUC-ROC | P/R/F1 @ tau |
|-------|---------|--------------|
| AT-rich | **0.844** | 98.3% / 71.8% / 0.830 @ 0.75 |
| GC-rich | 0.788 | threshold-dependent |
| Overall | 0.851 | n/a |

## Protein-level damage classification (after EM reassignment)

Evaluation set: 61,945 proteins (8 samples with >=50 non-damaged proteins each).

| Group | AUC-ROC | P/R/F1 @ tau |
|-------|---------|--------------|
| AT-rich | **0.948** | 99.3% / 87.4% / 0.930 @ 0.70 |
| GC-rich | 0.938 | threshold-dependent |
| Overall | 0.875 | n/a |

## Sample-level damage validation

AGP sample-level `d_max` was compared to metaDMG on 31 real ancient metagenomes.

| Sample | metaDMG (%) | AGP `d_max` (%) | Channel B LLR | Decision |
|--------|-------------|-----------------|---------------|----------|
| low_001 | 0.48 | 0.00 | -24707 | No damage (artifact) |
| low_005 | 8.37 | 6.27 | +808 | Validated |
| low_009 | 31.47 | 9.06 | +39631 | Validated |
| 69_34 | 39.50 | 39.00 | +5332371 | Validated |
| 119_48 | 44.98 | 44.00 | +3818288 | Validated |

Observed correlation is `r = 0.81` across the 0-55% range.

## Threshold guidance

- AT-rich samples (`d_max > 0`): protein tau `0.70`, read tau `0.75`
- GC-rich samples (`d_max ~= 0`): use ROC/AUC and sample-specific operating points

## Figures

Keep heavyweight figures in the main repo `docs/` and link from wiki:

- `https://github.com/genomewalker/agp/blob/main/docs/benchmark_comparison.png`
- `https://github.com/genomewalker/agp/blob/main/docs/read_benchmark.png`
- `https://github.com/genomewalker/agp/blob/main/docs/protein_benchmark.png`
- `https://github.com/genomewalker/agp/blob/main/docs/damage_validation_scatter.png`

## Repro entry points

1. Tutorial pipeline: [[Quick Start Tutorial]]
2. Core commands: [[Command Reference]]
3. Model interpretation: [[Methods and Model]]
