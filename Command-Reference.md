# Command Reference

Use `agp --help` for the top-level command list.

## Tutorial wrapper (`examples/tutorial/run_tutorial.sh`)

Fastest reproducible pipeline:

```bash
cd examples/tutorial
AGP=../../build/agp DB=./ref_proteins.faa.gz bash run_tutorial.sh
```

Useful environment variables:
- `AGP` path to AGP binary (default `agp`)
- `DB` protein FASTA or MMseqs2 DB (required)
- `MMSEQS` path to MMseqs2 binary (default `mmseqs`)
- `THREADS` thread count (default `8`)
- `VTML` optional VTML20 matrix path

## `agp predict`

Main gene prediction command.

```bash
agp predict -i reads.fq.gz -o predictions.gff [options]
```

Important options:

- `--fasta-aa FILE`
- `--fasta-aa-masked FILE`
- `--damage-index FILE`
- `--summary FILE`
- `--adaptive`
- `--domain {gtdb,fungi,plant,protozoa,invertebrate,viral}`
- `--threads N`

## `agp sample-damage`

Pass-1 sample damage profiling only.

```bash
agp sample-damage reads.fq.gz [options]
```

## `agp hits2emi`

Converts MMseqs2 TSV to EMI for annotation/EM.

```bash
agp hits2emi -i hits.tsv -o hits.emi [options]
```

Important options:

- `--damage-index predictions.agd`
- `--threads N`
- `--memory 4G`
- `--streaming`

## `agp damage-annotate`

Post-mapping damage evidence and Bayesian scoring.

```bash
agp damage-annotate --emi hits.emi [options]
```

Important options:

- `--damage-index FILE`
- `--gene-summary FILE`
- `--threshold 0.7`
- `--preset {loose,strict}`
- `--no-em` / `--em-iters` / `--em-min-prob`

## `agp damage-profile`

Terminal profile computation for mapped reads.

## `agp validate`

Validation against aMGSIM-style ground truth.

For exact/updated flags, always rely on `agp <command> --help` from your build.
