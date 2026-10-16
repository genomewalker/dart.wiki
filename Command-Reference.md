# Command Reference

> **Status as of 2026-10-16** (DART `main` after v1.1.0, commit 78d253b). Covers every registered
> subcommand. EMI files are **v7** throughout; `damage-annotate` and `ref-stats` read nothing else.
> `dart <command> --help` prints the built-in help; where it disagrees with this page (noted below),
> this page follows the code.

`dart --help` lists the commands:

| Command | Purpose |
|---------|---------|
| [`predict`](#dart-predict) | Gene prediction + damage index (`.agd`) from reads |
| [`profile`](#dart-profile) (alias `damage`) | Reference-free damage profile only (JSON) |
| [`hits2emi`](#dart-hits2emi) | MMseqs2 16-column TSV → EMI v7 |
| [`hits2emi-stream`](#dart-hits2emi-stream) | MMseqs2 result DBs → one EMI v7, streaming (production scale) |
| [`emi-merge`](#dart-emi-merge) | Union several EMI v7 files over the same reads for joint EM |
| [`emi-verify`](#dart-emi-verify) | Structural / invariant check of an EMI v7 |
| [`damage-annotate`](#dart-damage-annotate) | EM read assignment, damage scoring, protein authentication |
| [`ref-stats`](#dart-ref-stats) | Per-reference coverage / identity for one sample |
| [`damage-info`](#dart-damage-info) | Print the damage profile stored in an `.agd` |
| [`simulate`](#dart-simulate) | Synthetic aDNA reads (Briggs model) + truth TSV |
| [`eval`](#dart-eval) | Score `predict` output against `simulate` truth |
| [`fit-calib`](#dart-fit-calib) | Fit the coherent-LR EM calibration model from a labelled search |
| [`damage-profile`](#dart-damage-profile) | Terminal nucleotide profiles of protein-mapped reads |
| [`validate`](#dart-validate) | Validate predictions against aMGSIM ground truth |

---

## Pipelines

**Single library, TSV path** (tutorial scale, up to tens of millions of hits):

```
reads.fq.gz
  ├─ dart predict           → predictions.gff, proteins.faa, predictions.agd
  ├─ mmseqs easy-search     → hits.tsv          (16-column format, see hits2emi)
  ├─ dart hits2emi          → hits.emi          (EMI v7)
  ├─ dart damage-annotate   → annotated.tsv, gene_summary.tsv, protein_summary.tsv, ...
  └─ dart ref-stats         → <sample>.cov.tsv  (optional per-reference coverage)
```

**Production / joint path** (hundreds of GB of hits, several target databases):

```
mmseqs search per query chunk  → (queryDB, resultDB) pairs against one targetDB
  ├─ dart hits2emi-stream       → db1.emi            (one per target DB)
  ├─ dart emi-merge             → joint.emi          (same reads, union of targets)
  ├─ dart emi-verify            → PASS / FAIL gate before EM
  ├─ dart damage-annotate       → annotation, .dcx
  └─ dart ref-stats --emi       → per-library coverage
```

---

## `dart predict`

Gene prediction from FASTQ/FASTA reads with damage-aware frame selection.

```bash
dart predict -i reads.fq.gz -o predictions.gff --fasta-aa proteins.faa \
    --damage-index predictions.agd --library-profile lib.json -t 16
```

**Required choice — damage profile source.** `predict` refuses to run without one of:

| Flag | Use |
|------|-----|
| `--library-profile FILE` | Production: the library-level damage summary sidecar (binary, magic `TDM1`) that **fqdup** writes at merge/profile time. Its `d_max`, `lambda` and damaged-fraction prior become the authoritative damage gate. |
| `--allow-self-profile` | Standalone runs: estimate the profile from `-i` itself. Self-profiling is unreliable on deduplicated libraries, which is why it is opt-in. |

Neither flag appears in `predict --help` yet.

| Flag | Default | Description |
|------|---------|-------------|
| `-i, --input FILE` | required | Reads (FASTA/FASTQ, `.gz` supported) |
| `-o, --output FILE` | `predictions.gff` | GFF3 output |
| `--fasta-aa FILE` | — | Observed protein FASTA (stops as `*`); the search input |
| `--fasta-aa-masked FILE` | — | Search-optimised proteins: terminal damage stops as `X` |
| `--fasta-nt FILE` | — | Nucleotide FASTA |
| `--fasta-nt-corrected FILE` | — | Damage-corrected nucleotide FASTA |
| `--damage-index FILE` | — | Binary damage index (`.agd`), needed by `hits2emi` / `damage-annotate` |
| `--summary FILE` | — | Sample statistics (JSON) |
| `--profile-input FILE` | `-i` | FASTQ to profile damage on (e.g. merged pre-dedup reads); ORFs still come from `-i` |
| `--profile-sample N` | `0` (all) | Reads sampled for the self-profile adapter pre-scan |
| `--library-type ds\|ss\|auto` | `auto` | Force library type |
| `--domain NAME` | `meta` | Codon model: `meta`, `gtdb`, `fungi`, `plant`, `protozoa`, `invertebrate`, `mammal`, `vertebrate`, `viral` |
| `--min-length N` | `30` | Minimum read length (nt) |
| `--orf-min-aa N` | `10` | Minimum ORF length (aa) |
| `--no-adaptive` | — | Disable adaptive ORF selection (emit all 6 frames). Adaptive selection is the default; the old `--adaptive` flag was removed. |
| `--no-damage` | — | Disable damage detection |
| `--no-aggregate` | — | Disable two-pass damage aggregation |
| `--damage-only` | — | Damage detection only, no gene prediction |
| `-t, --threads N` | auto | Threads |
| `-v`, `-V` | — | Verbose / version |

ORF ids are `<read>_<strand>_<frame>_<ordinal>`; the ordinal makes every ORF of a read unique.

---

## `dart profile`

Reference-free damage profiling only (alias `dart damage`). Writes a JSON profile.

```bash
dart profile reads.fq.gz -o profile.json [--library-type ds|ss|auto] [-d gtdb] [-t N] [-v]
```

---

## `dart hits2emi`

Converts an MMseqs2 16-column TSV into an **EMI v7** index.

```bash
dart hits2emi -i hits.tsv[.gz] -o hits.emi --damage-index predictions.agd -t 16
```

The TSV must use exactly this column order:

```
query,target,fident,alnlen,mismatch,gapopen,qstart,qend,tstart,tend,evalue,bits,qlen,tlen,qaln,taln
```

| Flag | Default | Description |
|------|---------|-------------|
| `-i, --tsv FILE` | required | 16-column hits (`.tsv` or `.tsv.gz`) |
| `-o, --output FILE` | required | Output EMI v7 |
| `--damage-index FILE` | — | `.agd` from `predict`: embeds per-read damage scores and alignment damage likelihoods; `d_max`/`lambda` are taken from it unless set |
| `--d-max F`, `--lambda F` | AGD / `0.3` | Damage parameters stored in the header |
| `-t, --threads N` | all | Threads |
| `-m, --memory SIZE` | 10% of RAM | Budget for the TSV parse only (`K/M/G/T`, e.g. `4G`); it does not cap the v7 encode |
| `--streaming` | — | Force bounded-memory parsing (again the parse only) |
| `-v` | — | Verbose |

The parse writes a temporary `<out>.v6.tmp` next to the output, which is re-encoded as v7 and
removed. The v7 step holds every row in memory, about 450 bytes per hit (1 GB for 2.2 M hits), so
a billion-hit search would need hundreds of GB whatever `--memory` says. Use `hits2emi-stream` for
large libraries.
`aln_len` is stored as `max(q span, t span) + 1`, the same as `hits2emi-stream`.

---

## `dart hits2emi-stream`

Streams one or more MMseqs2 `(queryDB, resultDB)` pairs that share one target DB into a single
EMI v7, without converting to TSV. Peak memory does not grow with the number of hits.

```bash
dart hits2emi-stream <targetDB> <out.emi> <threads> <manifest> [d_max=0.0] [lambda=0.3] [ring=0]
```

- `manifest`: one `queryDB resultDB` pair per line (whitespace-separated); `<db>.lookup` files supply names.
- `d_max`, `lambda`: damage parameters for the per-alignment damage evidence.
- `ring`: reorder window in blocks (`0` = auto, `3 × threads + 4`).
- Per-read annotations are left empty; `damage-annotate` reads them from `--damage-index`.

Arguments are positional; there is no `--help` (running it without arguments prints the usage line
and exits 2).

---

## `dart emi-merge`

Unions several resolved EMI v7 files over the **same reads** (one per target database) into one EMI
for joint EM.

```bash
dart emi-merge <out.emi> <threads> <in1.emi> <in2.emi> [in3.emi ...]
```

Reads and references are unioned by name. Duplicate `(read, target)` pairs collapse to the best
bit score, so joint EM never double-counts a membership. Alignment payloads pass through unchanged.
Streaming, like `hits2emi-stream`. Positional arguments; no `--help`.

---

## `dart emi-verify`

Checks an EMI v7: degree CSR equals per-read row counts, totals match the header, footer magic is
present, no duplicate `(read, target)` pairs, and rows are in canonical per-read order
(bit score descending, reference ascending). Exits non-zero on any violation; use it to gate
`emi-merge` output before annotation.

```bash
dart emi-verify <in.emi> [threads=8]
```

`emi-verify --help` currently treats `--help` as a file name and aborts.

---

## `dart damage-annotate`

EM read-to-reference assignment, per-read damage scoring and per-protein authentication.

```bash
dart damage-annotate --emi hits.emi --damage-index predictions.agd \
    -o annotated.tsv --gene-summary gene_summary.tsv --protein-summary protein_summary.tsv \
    --em-null-model null.tsv --em-tape-dir /local/nvme/emtape -t 16
```

Column meanings for every output are in [[Interpreting Results]].

### Required choices

| Requirement | Flags |
|-------------|-------|
| **Null model.** EM refuses to run without one, because a flat targeted database can force-map reads from absent proteins onto their nearest homolog. | `--em-null-model FILE` (fit one with `--fit-null-from decoy_hits.tsv --null-out null.tsv`), or `--no-null` to accept the risk explicitly |
| **EM tape directory**, when EM runs on the streaming tape path: EM on (the default) with no `--em-null-model`, no `--em-calib-model`, no `--em-audit` and no `--em-use-damage-mapping` (`--no-null` runs therefore need it). The other configurations run EM in memory and need no tape. | `--em-tape-dir DIR` or `DART_EM_TAPE_DIR` (the flag wins). For production use fast node-local NVMe, not `/tmp` and not NFS; tmpfs does not support `O_DIRECT` at all. Small runs (the tutorial) work on ordinary disk. The run creates and removes a unique subdirectory. |

`--no-null` and the tape options are not all listed in `damage-annotate --help`.

### Input / output

| Flag | Description |
|------|-------------|
| `--emi, -i FILE` | EMI v7 (required; `--help` still says "v5") |
| `--damage-index FILE` | `.agd` from `predict` (per-read `p_read`, synonymous damage) |
| `-o FILE` | Per-read TSV (default: stdout) |
| `--gene-summary FILE` | Per-gene statistics |
| `--protein-summary FILE` | Per-protein damage + authentication |
| `--protein-filtered FILE` | Per-protein subset passing the filters |
| `--combined-output FILE` | Per-target protein + gene summary |
| `--blast8-unique FILE` | BLAST8-like hits for unique mappers |
| `--sites FILE` | Per-site damage calls |
| `--corrected FILE` | Reference-guided corrected proteins (FASTA) |
| `--dcx FILE` | Columnar `.dcx` interchange (grain A/B); replaces `--sites` + `-o` + `--protein-summary`. Requires EM. |
| `--library-label STR` | Library id stamped into the `.dcx` (default: `--dcx` basename) |
| `--emit-multimap` | `.dcx` soft multi-mapping: emit the top-K EM candidates per read instead of only the best |
| `--multimap-k N` / `--multimap-floor F` | Candidates kept per read (`5`) / minimum `gamma` (`0.05`) |
| `--analysis-prefix STR` | Writes `<STR>.reads.tsv`, `.protein.tsv`, `.blast8.unique.tsv`, `.categories.tsv` (with `--map`) |
| `--analysis-proteins/-blast8/-categories FILE` | Individual analysis outputs |

### EM reassignment

| Flag | Default | Description |
|------|---------|-------------|
| `--no-em` | — | Best hit only |
| `--em-iters N` | `100` | Max iterations |
| `--em-lambda F` | `ln 2 ≈ 0.693` | Bit-score temperature (bits → nats). `--help` still says 3.0. |
| `--em-tol F` | `1e-4` | Convergence tolerance |
| `--em-min-prob F` | `1e-6` | Minimum `gamma` to keep an assignment |
| `--em-min-margin F` | `0.5` | Minimum top1 − top2 `gamma` for a read to count as damage/auth evidence |
| `--em-max-neff F` | `2.0` | Maximum effective references per read for damage/auth evidence |
| `--em-use-damage-mapping` | off | Let damage likelihoods influence the mapping (off: mapping is damage-free; `gamma_ancient` is still computed afterwards) |
| `--em-streaming`, `-m/--em-max-memory MB` | off / `4096` | Low-memory EM; auto-switches when the estimate exceeds the limit |
| `--em-tape-dir DIR` | `DART_EM_TAPE_DIR` | See required choices |
| `--em-checkpoint FILE`, `--resume` | `<tape dir>/dart_emtape_<pid>.ckpt` | Checkpoint EM iterations; resume when the fingerprint matches |
| `--em-calib-model FILE` | — | Coherent-LR calibration from `fit-calib` (`f_true` + `f_0`) |
| `--em-calib-temperature F` | `1.0` | Misspecification correction for the calibration |

### Null model (spurious short-peptide rejection)

| Flag | Default | Description |
|------|---------|-------------|
| `--em-null-model FILE` | — | Empirical decoy Gumbel sidecar (`bin lo hi mu beta n`) |
| `--no-null` | — | Run EM without a null model |
| `--fit-null-from FILE` | — | Fit the null from a 16-column decoy hits TSV, write `--null-out`, exit |
| `--em-null-tau F` | `0.5` | Reject a read when `gamma_null > tau` |
| `--em-keep-llr F` | `0.5` | Keep when `log f_true − log f_0 ≥ F` |
| `--em-reject-llr F` | `-5.0` | Reject when the LLR is ≤ F; in between the read abstains (excluded, not counted as rejected) |
| `--em-null-fdr F` | off | Solve `tau` for a target FDR (needs a decoy pass) |
| `--em-audit FILE` | — | Dump every candidate read with its densities and decision |

### Damage model and per-read scoring

| Flag | Default | Description |
|------|---------|-------------|
| `--d-max F`, `--lambda F` | AGD header | Damage parameters |
| `--max-dist N` | `-1` (off) | Only count sites within N nt of the relevant terminus |
| `--library-type ss\|ds\|auto` | `auto` | Library type |
| `--threshold F` | `0.7` | `is_damaged = 1` when `posterior ≥ F` |
| `--no-identity` | — | Drop identity evidence |
| `--refine-damage` | off | Re-estimate `d_max` from EM assignments |
| `--prior-ancient F` / `--auto-prior-ancient` | `0.10` | Prior P(ancient) / estimate it from mean `p_read` |
| `--min-damage-sites N` | auto | Minimum susceptible positions for site evidence (`max(1, median qlen / 10)`) |
| `--ancient-threshold F` / `--modern-threshold F` | `0.60` / `0.25` | Posterior cut-offs for the read classes |
| `--terminal-threshold F` | `0.50` | Minimum `p_read` for terminal evidence |
| `--site-cap F` | `3.0` | Cap on \|logBF\| from site evidence |
| `--w0 F` | `0.30` | Absence-evidence tempering weight |

### Protein authentication (binomial provenance LR)

The primary per-protein ancient call. See [[Interpreting Results]].

| Flag | Default | Description |
|------|---------|-------------|
| `--modern-damage-rate F` (`--eps0`) | `0.02` | Damaged-read rate expected for modern DNA (H0) |
| `--auth-alpha F` | `0.05` | Level for the LR power gate and the ancient call |
| `--per-read-damage-threshold F` | `0.50` | `p_read` cut-off for counting a read as damaged |
| `--min-informative-reads N` | `3` | Minimum informative reads per protein |
| `--max-single-molecule-frac F` | `0.5` | Fail proteins whose evidence sits mostly on one molecule |

### Gene / protein filters

| Flag | Default | Description |
|------|---------|-------------|
| `--min-reads N` | `3` | Minimum reads |
| `--min-breadth F` | `0.10` | Minimum breadth |
| `--min-depth F` | `0.5` | Minimum mean depth |
| `--min-distinct-starts N` | `2` | Minimum distinct start positions when `n_reads ≥ 3` |
| `--min-positional-score F` | `0` | Read-start diversity score (0–1) |
| `--min-terminal-ratio F` | `0` | Terminal / middle coverage ratio |
| `--auto-calibrate-spurious` | off | Derive both from the 5th percentile of well-supported proteins (recommended for aDNA); see [[Spurious-Hit-Filters]] |
| `--preset loose` | — | min-reads 1, breadth 0, depth 0, min-damage-sites 1 |
| `--preset strict` | — | min-reads 5, breadth 0.2, depth 1.0, auto-calibrate-spurious, min-damage-sites 5 |

Flags after `--preset` override it.

### Coverage-aware EM (opt-in)

`--coverage-em` (off), `--coverage-em-iters 5`, `--coverage-em-tau 0.13`, `--coverage-em-bins 6`,
`--depth-gate-lo 8.0`, `--depth-gate-hi 20.0`, `--w-min 0.20`.

### Functional profiling (requires `--map`)

`--map FILE` (`gene_id<TAB>group`), `--functional-summary FILE`, `--anvio-ko FILE`,
`--annotation-source STR` (default `DART`).

### Alignment pre-filters and other

`--aln-min-identity F`, `--aln-min-bits F`, `--aln-max-evalue F` (all off by default),
`-t/--threads N`, `-v`.

---

## `dart ref-stats`

Per-reference coverage and identity for **one** sample. Run it once per library; it never pools.

```bash
dart ref-stats --emi hits.emi --sample SAMPLE --out SAMPLE.cov.tsv [--trim] [--threads N]
dart ref-stats --hits hits.tsv --sample SAMPLE --out SAMPLE.cov.tsv
```

| Flag | Default | Description |
|------|---------|-------------|
| `--hits FILE` | — | 16-column TSV (target length = column 14) |
| `--emi FILE` | — | EMI v7 for one library (alternative to `--hits`) |
| `--sample ID` | required | Written as the first column |
| `--out FILE` | required | Output TSV |
| `--min-breadth F` | `0` | Only emit references with breadth ≥ F |
| `--trim` | off | x-filter-comparable breadth: ignore `ceil(mean target span) + 10` positions at each end, still divide by the full length |
| `--threads N` | all | Threads for EMI block decoding |

Output columns are in [[Output Formats]]. With `--emi`, a background thread reads the file
sequentially to keep NFS readahead working; this fills the page cache with the whole file, so run
one large library per node.

---

## `dart damage-info`

```bash
dart damage-info predictions.agd [--json] [-o FILE]
```

Prints the damage profile stored in an `.agd` (human-readable or JSON).

---

## `dart simulate`

Synthetic ancient DNA reads from the Briggs (2007) damage model, with a ground-truth TSV.

```bash
dart simulate -n 100000 --library-type ds -o sim.fq --truth truth.tsv --seed 42
dart simulate --source-faa proteins.faa --cohort ancient -n 50000 -o sim.fq --truth truth.tsv
```

| Flag | Default | Description |
|------|---------|-------------|
| `-n, --n-reads N` | `1000` | Reads |
| `--length-file FILE` / `--read-length N` | built-in 34–191 bp | Length CDF (`length<TAB>cum_prob`) or fixed length |
| `--damage-fraction F` | `1.0` | Fraction of reads damaged |
| `--library-type ds\|ss` | `ds` | Library type |
| `--orf-fraction F`, `--min-orf-aa N` | `0.70`, `10` | Embedded ORF size |
| `--source-faa FILE` | — | Source reads from real proteins (they multi-map to homologs) |
| `--cohort ancient\|modern\|spurious` | `ancient` | Truth label (with `--source-faa`) |
| `--rc-fraction F` | `0.5` | Reverse-strand fraction |
| `--nv`, `--lambda`, `--delta-s`, `--delta-d` | `0.024`, `0.36`, `0.68`, `0.0097` | Briggs parameters (nick rate, overhang, ss / ds deamination) |
| `--seed N` | `42` | Random seed |
| `-o FILE`, `--truth FILE` | stdout / — | FASTQ and truth TSV |

---

## `dart eval`

Scores `predict` output against `simulate` truth.

```bash
dart eval --truth truth.tsv [--proteins proteins.faa] [--proteins-corrected corrected.faa] predictions.gff
```

Metrics: `acc` (top-1 strand + frame), `stp` (accuracy on damage-induced-stop reads), `rec` (correct
frame anywhere), `srec` (recall on damage-stop reads), `trl` (amino-acid accuracy, needs
`--proteins`), `trl_s` (ancestor accuracy at damage stops, needs `--proteins-corrected`).

---

## `dart fit-calib`

Fits the coherent-LR calibration model used by `damage-annotate --em-calib-model`: `f_true` is the
bit-score density of true-source hits per length bin, `f_0` a Gumbel of each query's best spurious
bit score per length bin.

```bash
dart fit-calib --hits search.m8 --truth truth.tsv --out calib.model
```

`--truth` is the TSV from `dart simulate --source-faa`. Options: `--min-true 100`, `--min-null 200`
(minimum per bin before pooling), `--bits-col 12`, `--alnlen-col 4`, `--nu 6` (Student-t dof for the
length-continuous `f_true`; ≤ 0 means Gaussian), `--legacy-bins` (discrete bins only).

---

## `dart damage-profile`

Terminal nucleotide profiles for protein-mapped reads.

```bash
dart damage-profile -i reads.fq.gz --hits hits.tsv -o profile.tsv.gz [--aggregate] [--min-reads 10] [--max-pos 20]
```

Per-protein columns: `target, n_reads, TC_ratio_0..N, AG_ratio_0..N`. Aggregate columns:
`position, T_5prime, C_5prime, TC_ratio, A_3prime, G_3prime, AG_ratio`.

---

## `dart validate`

```bash
dart validate reads.fq.gz aa-damage.tsv.gz predictions.gff [proteins.faa] [corrected.faa] [--csv details.csv]
```

Positional arguments: FASTQ, aMGSIM ground truth, DART or FragGeneScan GFF3, and optional protein
FASTAs for sequence identity.

---

## Tutorial wrapper

```bash
cd examples/tutorial
DART=../../build/dart DB=./ref_proteins.faa.gz bash run_tutorial.sh [output_dir]
```

Environment: `DART`, `DB` (required), `MMSEQS`, `THREADS`, `DART_EM_TAPE_DIR`
(default `<output_dir>/em_tape`). See [[Quick Start Tutorial]].
