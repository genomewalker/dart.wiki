# Quick Start Tutorial

> Status as of 2026-10-26: checked against DART v2.0.1 (`82a84e4`, libtaph `933877c`): decoy null with the per-bin target-decoy FDR (`--null-fdr`, default 0.05; `null_q` column), sidecar version 2. Nextflow pipeline: [dart-nf](https://github.com/genomewalker/dart-nf).

The bundled example in `examples/tutorial/` contains synthetic reads, matching reference proteins and a workflow script. This page documents the commands; it does not prescribe output counts or runtime for another revision or library.

## Prerequisites

Build DART using the repository README and install MMseqs2. The build needs C++20, CMake, zlib, zstd, ISA-L, NASM and pkg-config; libtaph must match the pinned clean revision. The example provides `reads.fq.gz`, `ref_proteins.faa.gz`, `data/VTML20.out` and `expected/`.

## Script

```bash
cd examples/tutorial
DART=../../build/dart DB=./ref_proteins.faa.gz bash run_tutorial.sh
```

The optional first argument selects the output directory. Environment settings are `DART`, `DB`, `MMSEQS` and `THREADS`.

The same steps run as a Nextflow pipeline in [dart-nf](https://github.com/genomewalker/dart-nf); `nextflow run genomewalker/dart-nf -profile test --dart /path/to/dart --mmseqs /path/to/mmseqs --outdir results` runs its bundled test.

The script opts into `--allow-self-profile` because no fqdup library profile is supplied. The null model comes from the pipeline itself: with `--fasta-aa`, `predict` writes `proteins.decoy.faa` by default (the script also passes `--decoy-every 10` explicitly, which is the default) (the reversed proteins of every 10th read, ids prefixed `DECOY_`), the script searches it with the same MMseqs2 options, and `hits2emi --decoy-hits` fits the null into `hits.emi.null`, which `damage-annotate` picks up by itself. The tutorial database is the 13,681 proteins the reads come from, too small for chance hits: the decoy search returns a handful of hits, no bin reaches two decoy queries, and both commands print that EM runs with the null coordinate off (the same as `--no-null`). A real database fills the bins; `dart damage-info output/hits.emi.null` shows them.

## Commands

Run these from `examples/tutorial/`, with `dart` on PATH:

```bash
mkdir -p output

dart predict -i reads.fq.gz -o output/predictions.gff --fasta-aa output/proteins.faa \
  --damage-index output/predictions.agd --allow-self-profile --decoy-every 10 -t 16

SEARCH=(--search-type 1 --min-length 12 -e 10.0 --min-seq-id 0.86 -c 0.65 --cov-mode 2
  --sub-mat data/VTML20.out --seed-sub-mat data/VTML20.out
  -s 2 -k 6 --spaced-kmer-pattern 11011101
  --format-output "query,target,fident,alnlen,mismatch,gapopen,qstart,qend,tstart,tend,evalue,bits,qlen,tlen,qaln,taln"
  --threads 16)
mmseqs easy-search output/proteins.faa ref_proteins.faa.gz output/hits.tsv output/tmp "${SEARCH[@]}"
mmseqs easy-search output/proteins.decoy.faa ref_proteins.faa.gz output/decoy_hits.tsv output/tmp "${SEARCH[@]}"

dart hits2emi -i output/hits.tsv -o output/hits.emi \
  --damage-index output/predictions.agd --decoy-hits output/decoy_hits.tsv \
  --decoy-fasta output/proteins.decoy.faa -t 16

dart emi-verify output/hits.emi

dart damage-annotate --emi output/hits.emi --damage-index output/predictions.agd \
  -o output/annotated.tsv --gene-summary output/gene_summary.tsv \
  --auto-calibrate-spurious --em-tape-dir output/em_tape -t 16
```

The EM runs on an `O_DIRECT` tape whether or not a null model is present, so `--em-tape-dir` (or `DART_EM_TAPE_DIR`) names a directory on node-local disk; the script defaults it to `output/em_tape`.

The search column order is required by `hits2emi`. Use `--fasta-aa-masked` instead of `--fasta-aa` when the intended search input should mask terminal damage stops as X.

## Inspecting results

Check `emi-verify` for `VERIFY: PASS`, then inspect the actual TSV headers. Read-level `posterior` and protein-level authentication are separate. The script's "Reads called damaged" line counts `is_damaged = 1` (posterior at least 0.7); it is a read count, not a count of authenticated proteins. Protein authentication is in `protein_summary.tsv` (`protein_auth_tier`, `auth_binom_call`).

A `library_not_authenticatable` warning means that the supplied or self-estimated profile lacks a usable library damage rate. Per-read scores can still be emitted. Supplying a library profile does not guarantee an ancient call; its state and evidence must pass the same checks.

Reference outputs in `expected/` belong to their recorded revision. Compare headers and provenance before comparing sorted rows; do not assume bitwise agreement with current main.
