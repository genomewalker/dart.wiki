# Quick Start Tutorial

> **Status as of 2026-10-16** (DART `main`, commit 78d253b). Mirrors
> `examples/tutorial/run_tutorial.sh`; the outputs below are from a run on that commit and match
> `examples/tutorial/expected/` up to row order.

## Inputs

In `examples/tutorial/`:

- `reads.fq.gz`: 50,000 synthetic ancient DNA reads from an AT-rich community
- `ref_proteins.faa.gz`: the 13,681 reference proteins (of 149,276) these reads hit
- `data/VTML20.out`: substitution matrix for the search
- `expected/`: reference outputs

## Prerequisites

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j8
conda install -c bioconda mmseqs2
```

Building needs zlib, zstd, ISA-L and NASM (`apt install zlib1g-dev libzstd-dev libisal-dev nasm`,
or `brew install zstd isa-l nasm`). Without a local libtaph checkout, CMake fetches the pinned
libtaph revision from GitHub.

---

## One-command run

```bash
cd examples/tutorial
DART=../../build/dart DB=./ref_proteins.faa.gz bash run_tutorial.sh [output_dir]
```

About 50 s on 16 threads. Set `DART_EM_TAPE_DIR` to put the EM tape somewhere other than
`<output_dir>/em_tape` (it must support `O_DIRECT`, so not tmpfs).

### Choices the tutorial makes explicitly

`predict` and `damage-annotate` refuse to guess two things, so the script passes them:

| Flag | Why the tutorial uses it | Production instead |
|------|--------------------------|--------------------|
| `predict --allow-self-profile` | No library-level damage profile ships with the tutorial | `--library-profile` from fqdup |
| `damage-annotate --no-null` | The reference is exactly the proteins these reads hit, so nothing is absent | `--em-null-model` fitted from a decoy search |

See [[Command Reference]] for both.

---

## Step 1 — Gene prediction

```bash
dart predict -i reads.fq.gz -o output/predictions.gff --fasta-aa output/proteins.faa \
    --damage-index output/predictions.agd --allow-self-profile -t 16
```

```
Domain: meta
[Pass 1] Scanning for damage patterns...
  Reads: 50000 | 5' damage: 28.7% | 3' damage: 15.5% | 10.9 s
[Pass 2] Gene prediction...
  Damage index: 147871 records
  Sequences: 50000 | Genes: 147871 | 547 ms (91407 seq/s)
Done. Total runtime: 16.0 s
```

- **Pass 1** estimates the sample damage profile from the reads themselves (self-profile): 28.7% of
  5′ terminal cytosines read as T.
- **Pass 2** predicts 147,871 ORFs (about 3 per read: short reads give several candidate frames)
  and writes the `.agd` index used downstream.

## Step 2 — MMseqs2 search

```bash
mmseqs easy-search output/proteins.faa ref_proteins.faa.gz output/hits.tsv output/tmp \
  --search-type 1 --min-length 12 -e 10.0 --min-seq-id 0.86 -c 0.65 --cov-mode 2 \
  --sub-mat data/VTML20.out --seed-sub-mat data/VTML20.out \
  -s 2 -k 6 --spaced-kmer-pattern 11011101 \
  --format-output "query,target,fident,alnlen,mismatch,gapopen,qstart,qend,tstart,tend,evalue,bits,qlen,tlen,qaln,taln" \
  --threads 16
```

45,714 hits. VTML20 is a shallow matrix that gives more bits per aligned position than BLOSUM62,
which matters for ~23-residue peptides. The 16-column order is required by `hits2emi`; `qaln` and
`taln` carry the substitutions damage scoring needs.

## Step 3 — EMI index

```bash
dart hits2emi -i output/hits.tsv -o output/hits.emi --damage-index output/predictions.agd -t 16 -v
```

```
Lines: 45714 (scan: 19 ms), building dictionary...
  Embedded per-read damage scores from output/predictions.agd into EMI DAMAGE_SCORE
  Using AGD metadata for EMI header: d_max=0.287694 lambda=0.235341
  Dictionary: 69 ms (21904 reads, 13371 refs, 8 threads)
Parsed: 45714 rows, 21904 reads, 13371 refs in 172 ms (265779 rows/sec)
```

The output is EMI v7. `dart emi-verify output/hits.emi` should print `VERIFY: PASS`.

## Step 4 — Damage annotation

```bash
dart damage-annotate --emi output/hits.emi --damage-index output/predictions.agd \
    -o output/annotated.tsv --gene-summary output/gene_summary.tsv \
    --auto-calibrate-spurious --no-null --em-tape-dir output/em_tape -t 16 -v
```

```
EM reassignment:
  Converged in 8 iterations
  Unique mappers: 12702
  Multi-mappers: 9202
  EM keep filter (best-hit target): kept 21433/21904 (97.85%), kept multi 8731/9202
  Reassigned vs bitscore-best: 8.16%
  Mean EM margin (top1-top2): 0.8890
  Mean EM effective refs/read: 1.1718
Reads with mismatches: 8500
Reads with damage-consistent sites: 5905
Total damage-consistent sites: 6664
  C->T class: 2163
  G->A class: 4501
[libtaph gate] WARNING: library pi.state=3 has no usable pi — every protein fails the damage gate (library_not_authenticatable). ...
Auto-calibration (n=431 genes):
  min_positional_score: 0.7825
  min_terminal_ratio: 0.2000
Gene summary written to: output/gene_summary.tsv (345 genes)
Summary: assigned_reads=21433, mismatch_reads=8500, reads_with_damage_sites=5905
```

- **EM** resolves the 9,202 multi-mapping reads; 8.2% end on a different reference than their
  best bit-score hit. A mean margin of 0.89 means most assignments are clear-cut.
- **Damage sites:** 5,905 of the 8,500 reads with mismatches carry damage-consistent substitutions.
- **libtaph gate warning:** the self-profiled library ends in state 3 (UNDETERMINED), so no
  protein can be authenticated as ancient in this run. Per-read posteriors are unaffected.
- **Auto-calibration** sets the spurious-hit thresholds from 431 well-supported genes; 345 genes
  pass into `gene_summary.tsv`.

## Results

```
Predicted genes:          147871
MMseqs2 hits:             45714
Damage-annotated reads:   8500
Ancient (posterior≥0.5):  6704
```

How to read `annotated.tsv` and `gene_summary.tsv`: [[Interpreting Results]].

### Comparing with `expected/`

Thread scheduling changes row order, so compare sorted content:

```bash
diff <(sort output/annotated.tsv) <(zcat expected/annotated.tsv.gz | sort)
```

`gene_summary.tsv` is reproduced exactly. In `predictions.gff`, a handful of genes (19 of 147,871 in
our runs) differ in the third decimal of the coding score between runs.
