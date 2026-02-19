# AGP Wiki

AGP (Ancient Gene Predictor) translates ancient DNA reads into proteins and annotates damage authenticity.

## Start Here

1. [[Quick Start Tutorial]]
2. [[Command Reference]]
3. [[Output Formats]]

## Background

- [[Methods and Model]]
- [[Benchmarks]]

## Recommended first run

```bash
cd examples/tutorial
AGP=../../build/agp DB=./ref_proteins.faa.gz bash run_tutorial.sh
```

This runs the full pipeline (`predict` → `mmseqs easy-search` → `hits2emi` → `damage-annotate`) on a small benchmark-derived tutorial set.

## Repository links

- Main repo: https://github.com/genomewalker/agp
- README quick intro: https://github.com/genomewalker/agp#quick-start
