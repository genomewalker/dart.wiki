# DART: Damage-Aware Read Translation

> Status as of 2026-10-26: checked against DART v2.0.1 (`82a84e4`, libtaph `933877c`): decoy null with the per-bin target-decoy FDR (`--null-fdr`, default 0.05; `null_q` column), sidecar version 2. Nextflow pipeline: [dart-nf](https://github.com/genomewalker/dart-nf).

DART predicts protein-coding ORFs from ancient DNA reads and annotates protein-search alignments with reference assignments and damage evidence.

## Workflow

1. `predict` reads FASTA/FASTQ and writes GFF3, protein FASTA and an AGD damage index.
2. MMseqs2 searches the proteins against a reference database.
3. `hits2emi` converts the fixed 16-column search TSV to EMI v7. For MMseqs2 database inputs, use `hits2emi-stream`.
4. `damage-annotate` resolves multi-mapping hits and writes read and protein summaries.
5. `ref-stats` optionally reports coverage for one library.

Damage-aware prediction uses `--library-profile FILE`, a binary TDM1 damage summary written by fqdup, or the explicit `--allow-self-profile` fallback. Prediction with `--no-damage` does not require a damage profile.

`--em-use-damage-mapping` opts into the joint damage E-step, including its mixture and ancient responsibilities. Loading damage scores into EMI does not enable that option automatically. Per-read damage scores and the protein-level authentication call are different outputs.

EM requires a null model or explicit `--no-null`. The null comes with the pipeline: `predict --fasta-aa` writes the reversed decoy peptides of every 10th read next to it by default (`--decoy-every N` changes N, `0` turns decoys off), `hits2emi --decoy-hits` fits them into `<emi>.null` (it requires `--decoy-fasta` or `--decoys-submitted`), and `damage-annotate` loads that file by itself (`--em-null-model` or a calibration model override it). EM runs on an `O_DIRECT` tape with or without a null model (only `--em-calib-model` and `--em-use-damage-mapping` run it in memory), so pass `--em-tape-dir` or set `DART_EM_TAPE_DIR` to node-local disk. Reads that the null flags as chance hits are left out of protein and gene abundance by default; `--keep-null-flagged` keeps them.

## Build and run

See the [repository README](https://github.com/genomewalker/dart#installation) for build dependencies and libtaph pinning. The bundled example is:

```bash
cd examples/tutorial
DART=../../build/dart DB=./ref_proteins.faa.gz bash run_tutorial.sh
```

Its counts and runtimes depend on the revision and input; the current CLI is documented in [[Command Reference]].

To run many samples, use [dart-nf](https://github.com/genomewalker/dart-nf): a Nextflow pipeline that runs the same steps and follows DART v2.0.1.

## Documentation

- [[Quick Start Tutorial]] — executable workflow and its explicit choices
- [[Command Reference]] — commands, flags and defaults
- [[Output Formats]] — output schemas
- [[Interpreting Results]] — assignment, damage and authentication fields
- [[File-Formats-and-Memory]] — storage and memory behavior
- [[Methods and Model]] — model boundaries and scoring
- [[Spurious-Hit-Filters]] — positional and coverage filters
- [[Benchmarks]] — evaluation scope and reporting requirements
