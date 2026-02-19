# Quick Start Tutorial

This page mirrors `examples/tutorial/run_tutorial.sh` and is the fastest way to verify AGP end-to-end.

## Inputs

Located in `examples/tutorial/`:

- `reads.fq.gz`: 50k KapK synthetic ancient reads
- `ref_proteins.faa.gz`: matched reference subset
- `data/benchmark_summary.tsv`: small benchmark fixture (used in docs/tests)

## Prerequisites

- Build AGP (`build/agp`)
- Install MMseqs2

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j8
```

## End-to-end commands

```bash
cd examples/tutorial
mkdir -p output/tmp

# 1) Predict genes + AGD index
../../build/agp predict \
  -i reads.fq.gz \
  -o output/predictions.gff \
  --fasta-aa output/proteins.faa \
  --damage-index output/predictions.agd \
  --adaptive -t 8

# 2) Search against reference proteins
mmseqs easy-search \
  output/proteins.faa \
  ref_proteins.faa.gz \
  output/hits.tsv \
  output/tmp \
  --search-type 1 --min-length 12 -e 10.0 --min-seq-id 0.86 -c 0.65 --cov-mode 2 \
  -s 2 -k 6 --spaced-kmer-pattern 11011101 \
  --format-output "query,target,fident,alnlen,mismatch,gapopen,qstart,qend,tstart,tend,evalue,bits,qlen,tlen,qaln,taln" \
  --threads 8

# 3) Build EMI index
../../build/agp hits2emi \
  -i output/hits.tsv \
  -o output/hits.emi \
  --damage-index output/predictions.agd \
  -t 8

# 4) Damage annotation
../../build/agp damage-annotate \
  --emi output/hits.emi \
  --damage-index output/predictions.agd \
  -o output/annotated.tsv \
  --gene-summary output/gene_summary.tsv \
  --auto-calibrate-spurious \
  -t 8
```

## Optional VTML20 scoring

If you have a VTML20 matrix:

```bash
mmseqs easy-search ... --sub-mat /path/VTML20.out --seed-sub-mat /path/VTML20.out
```

## Expected key outputs

- `output/predictions.gff`
- `output/proteins.faa`
- `output/predictions.agd`
- `output/hits.emi`
- `output/annotated.tsv`
- `output/gene_summary.tsv`

## One-command version

```bash
cd examples/tutorial
AGP=../../build/agp DB=./ref_proteins.faa.gz bash run_tutorial.sh
```

The README quick-start section mirrors this command and the same four pipeline stages.
