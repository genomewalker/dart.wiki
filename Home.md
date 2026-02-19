# AGP Wiki

AGP (Ancient Gene Predictor) translates ancient DNA reads into proteins and scores whether each hit is consistent with authentic aDNA damage.

## Start here

1. [[Quick Start Tutorial]]: exact commands from `examples/tutorial/run_tutorial.sh`
2. [[Command Reference]]: CLI options and typical flag combinations
3. [[Output Formats]]: GFF/AGD/EMI/annotated TSV schemas

## Methods and validation

- [[Methods and Model]]: damage model, Bayesian scoring, EM reassignment
- [[Benchmarks]]: headline results and interpretation guidance

## Quick intro (recommended)

```bash
cd examples/tutorial
AGP=../../build/agp DB=./ref_proteins.faa.gz bash run_tutorial.sh
```

This runs:
`predict` -> `mmseqs easy-search` -> `hits2emi` -> `damage-annotate`

Tutorial assets:
- `reads.fq.gz`
- `ref_proteins.faa.gz`
- `data/benchmark_summary.tsv` (benchmark-derived fixture used in docs/tests)

## Project links

- Main repository: https://github.com/genomewalker/agp
- README quick start: https://github.com/genomewalker/agp#quick-start
