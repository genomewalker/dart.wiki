# Command Reference

> Status as of 2026-10-25: checked against DART `6082565` on `best-defaults` (based on release/v2.0.0 `992deaa`, libtaph `c3b3a5d`): null-flagged reads are excluded from abundance by default; `--keep-null-flagged` keeps them.

EMI is v7. Flags removed in 2.0 are listed under [Removed in 2.0](#removed-in-20); using one is an error that names the replacement.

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
| [`null`](#dart-null) | Fit or pool the decoy null model (`.null`) shared by the runs of one database |
| [`damage-info`](#dart-damage-info) | Print the damage profile in an `.agd`, or a `.null` null model with its provenance |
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
  ├─ dart predict           → predictions.gff, proteins.faa, predictions.agd (+ proteins.decoy.faa by default with --fasta-aa)
  ├─ mmseqs easy-search     → hits.tsv, decoy_hits.tsv  (16-column format, see hits2emi)
  ├─ dart hits2emi          → hits.emi (EMI v7), hits.emi.null (null model from the decoy hits)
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
    --damage-index predictions.agd --library-profile library.tdmg -t 16
```

**Damage profile source.** With damage detection enabled, `predict` requires one of:

| Flag | Use |
|------|-----|
| `--library-profile FILE` | Production: the library-level damage summary sidecar (binary, magic `TDM1`) that fqdup writes at merge/profile time. Its `d_max`, `lambda` and damaged-fraction prior become the authoritative damage gate. |
| `--allow-self-profile` | Standalone runs: estimate the profile from `-i` itself. Self-profiling is unreliable on deduplicated libraries, which is why it is opt-in. |

| Flag | Default | Description |
|------|---------|-------------|
| `-i, --input FILE` | required | Reads (FASTA/FASTQ, `.gz` supported) |
| `-o, --output FILE` | `predictions.gff` | GFF3 output |
| `--fasta-aa FILE` | — | Observed protein FASTA (stops as `*`); the search input. Also writes decoys by default (`--decoy-every 10`; `0` disables): `.decoy` inserted before the extension (`proteins.decoy.faa`, `proteins.decoy.faa.gz`) |
| `--decoy-every N` | `10` with `--fasta-aa` | With `--fasta-aa`: the reversed proteins of every N-th input read go to the decoy file with the id prefix `DECOY_`; search it with the real search's options for `hits2emi --decoy-hits`. `0` opts out; an explicit N wins. `--fasta-aa-masked` alone does not enable decoys. All ORFs of each selected read are written, so the count need not equal ceil(total ORFs/N) |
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

Reference-free damage profiling (alias `dart damage`). It runs the libtaph library profiler,
the same code as `fqdup profile`, so both tools write byte-identical outputs for the same reads and
options. Profile the merged reads before deduplication.

```bash
dart profile -i merged.fq.gz -o profile.json --damage-summary library.tdmg -t 16
dart profile -1 R1.fq.gz -2 R2.fq.gz -o profile.json      # paired raw reads
```

| Flag | Default | Description |
|------|---------|-------------|
| `-i, --input FILE` (or the first positional argument) | — | Single-end or merged FASTQ, plain or gzipped |
| `-1 FILE -2 FILE` | — | Paired raw reads: R1 gives 5′ counts, R2 3′ counts. Can be combined with `-i` |
| `-o, --json FILE` | — | Damage profile JSON (the libtaph schema; see [[Output Formats]]) |
| `--json-level LEVEL` | `standard` | `summary`, `standard` or `full` |
| `--damage-summary FILE` | — | Library profile sidecar (`.tdmg`) for `predict --library-profile` |
| `--tsv FILE` | — | Per-position table |
| `--count-table-json FILE` | — | Stop-channel count tables (JSONL) |
| `--html FILE` | — | Interactive report |
| `-t, --threads N` | all cores | Worker threads. Output does not depend on it |
| `--library-type auto\|ds\|ss` | `auto` | Library type |
| `--length-bins SPEC` | `auto` | Length-stratified damage: `auto`, `off`, `N` or `e1,e2,...` |
| `--min-length N`, `--max-length N` | off | Length filters; below 30, `--min-length` also scores 16–29 bp reads |
| `--adapter-scan-reads N` | `1000000` | Reads scanned for adapter stubs (`0` = all) |
| `--mask-threshold F` | `0.05` | Damage mask cutoff |
| `--subst-in FILE[,FILE]` | — | fqdup merge `.bsubst` files |
| `--no-oxog` | off | Skip the 8-oxoG channels |

DART 2.0 replaced the old `dart profile` output: `--domain` and `-v` were removed, and the JSON
now has the libtaph layout (`identity`, `qc`, `library_call`, `channels`, `characterization`,
`diagnostics`).

---

## `dart hits2emi`

Converts an MMseqs2 16-column TSV into an EMI v7 index.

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
| `--decoy-hits FILE` | — | Hits of the decoy peptides `predict` wrote (`.tsv` or `.tsv.gz`): per decoy query the best bit score and its aligned length fit a Gumbel per length bin, written to `--null-out`. Requires `--decoy-fasta` or `--decoys-submitted N` (> 0). Rows whose query id lacks `DECOY_` are still taken as decoys when no row has it; the count taken is printed |
| `--decoy-fasta FILE` | — | The decoy FASTA that was searched (plain or `.gz`); its record count is stored as the decoys submitted, the denominator of `null_p` |
| `--decoys-submitted N` | — | Decoys submitted to the search; wins over `--decoy-fasta`. One of these two options is required with `--decoy-hits`; omitting both is an error |
| `--null-out FILE` | `<output>.null` | Where the null sidecar goes; `damage-annotate` looks for `<emi>.null` |
| `--db-label STR` | — | Database label recorded in the sidecar |
| `-t, --threads N` | all | Threads |
| `-m, --memory SIZE` | 10% of RAM | Budget for the TSV parse only (`K/M/G/T`, e.g. `4G`); it does not cap the v7 encode |
| `--streaming` | — | Force bounded-memory parsing (again the parse only) |
| `-v` | — | Verbose |

The parse writes a temporary `<out>.v6.tmp` next to the output, which is re-encoded as v7 and
removed. The v7 step materializes rows and alignment strings for sorting; neither `--memory` nor `--streaming` caps that allocation. Use `hits2emi-stream` for MMseqs2 database inputs.
`aln_len` is stored as `max(q span, t span) + 1`, the same as `hits2emi-stream`.

---

## `dart hits2emi-stream`

Streams one or more MMseqs2 `(queryDB, resultDB)` pairs that share one target DB into a single
EMI v7, without converting to TSV. Alignment payloads stream through a bounded reorder window; metadata still grows with distinct reads and references.

```bash
dart hits2emi-stream <targetDB> <out.emi> <threads> <manifest> [d_max=0.0] [lambda=0.3] [ring=0]
```

- `manifest`: one `queryDB resultDB` pair per line (whitespace-separated); `<db>.lookup` files supply names.
- `d_max`, `lambda`: damage parameters for the per-alignment damage evidence.
- `ring`: reorder window in blocks (`0` = auto, `3 × threads + 4`).
- Per-read annotations are left empty; `damage-annotate` reads them from `--damage-index`.

Arguments are positional; `--help` prints the usage (running it without arguments prints the usage
line and exits 2).

The stream writer takes no decoy hits. Fit the null for its EMI with `dart null -o out.emi.null decoy_hits.tsv`
(section `dart null`); `damage-annotate` then finds `out.emi.null` next to the EMI.

---

## `dart emi-merge`

Unions several resolved EMI v7 files over the same reads (one per target database) into one EMI
for joint EM.

```bash
dart emi-merge <out.emi> <threads> <in1.emi> <in2.emi> [in3.emi ...]
```

Reads and references are unioned by name. Duplicate `(read, target)` pairs collapse to the best
bit score, so joint EM never double-counts a membership. Alignment payloads pass through unchanged.
Streaming, like `hits2emi-stream`. Positional arguments; `--help` prints the usage.

---

## `dart emi-verify`

Checks an EMI v7: degree CSR equals per-read row counts, totals match the header, footer magic is
present, no duplicate `(read, target)` pairs, and rows are in canonical per-read order
(bit score descending, reference ascending). Exits non-zero on any violation; use it to gate
`emi-merge` output before annotation.

```bash
dart emi-verify <in.emi> [threads=8]
```

---

## `dart damage-annotate`

EM read-to-reference assignment, per-read damage scoring and per-protein authentication.

```bash
dart damage-annotate --emi hits.emi --damage-index predictions.agd \
    -o annotated.tsv --gene-summary gene_summary.tsv --protein-summary protein_summary.tsv \
    -t 16
```

With `hits.emi.null` next to the EMI (from `hits2emi --decoy-hits`) nothing else is needed; the
stderr line `Null model: ... (sidecar next to the EMI, k own, p pooled, u unfit of 6 bins; ...)` says which file was used.

Column meanings for every output are in [[Interpreting Results]].

### Required choices

| Requirement | Flags |
|-------------|-------|
| **Null choice**, when EM is on. Without a null, absent-source reads can be assigned to a homolog. | In order: `--em-calib-model FILE` (includes a null), `--em-null-model FILE`, `<emi>.null` next to the input EMI (written by `hits2emi --decoy-hits` or `dart null`), or explicit `--no-null`. |
| **EM tape directory**, when EM runs on the streaming tape path: EM on (the default) with no `--em-calib-model` and no `--em-use-damage-mapping`, with or without a null model (the null adds one double per read to the tape path). Only the calibrated and damage-in-mapping configurations run EM in memory and need no tape. | `--em-tape-dir DIR` or `DART_EM_TAPE_DIR` (the flag wins). Use node-local disk supporting `O_DIRECT`; filesystem support depends on the mount, not the directory name. The run creates and removes a unique subdirectory. |

`dart damage-annotate --help` lists the options most runs need. `--help-all` lists every supported option. The tables below follow `--help-all`.

### Input / output

| Flag | Description |
|------|-------------|
| `--emi, -i FILE` | EMI v7 (required) |
| `--damage-index FILE` | `.agd` from `predict` (per-read `p_damaged`, library damage parameters and library type) |
| `--library-type ss\|ds\|auto` | Default `auto`: use the type stored in the damage index, and guess from the 3′/5′ damage ratio only when the index says unknown |
| `-o FILE` | Per-read TSV (default: stdout) |
| `--protein-summary FILE` | Per-protein damage and authentication |
| `--gene-summary FILE` | Per-gene statistics |
| `--dcx FILE` | Columnar `.dcx` output (grain A/B); replaces `--sites` + `-o` + `--protein-summary`. Requires EM. |
| `--library-label STR` | Library id stamped into the `.dcx` (default: `--dcx` basename) |
| `--sites FILE` | Per-site damage calls |
| `--emit-multimap` | Emit the top EM candidates per read in the per-read outputs; protein and gene summaries already use candidate-weighted EM credit without this flag |
| `--multimap-k N` / `--multimap-floor F` | Retained EM candidate pool per read (`5`) / minimum `gamma` (`0.05`); these limits also affect summary credit without `--emit-multimap` |
| `-t, --threads N`, `-v` | Threads, verbose log |

### EM

| Flag | Default | Description |
|------|---------|-------------|
| `--no-em` | — | Use the best hit of each read, no EM |
| `--em-use-damage-mapping` | off | Let the damage likelihoods take part in the mapping (π and `gamma_ancient` are fitted with the weights). Off: the mapping uses alignment scores only, and `gamma_ancient` is computed afterwards as `gamma` × the read's `p_damaged` from the damage index. That happens only when the damage index reports the library as π DETECTED; otherwise `gamma_ancient` is left empty |
| `--em-min-prob F` | `1e-6` | Minimum `gamma` to keep an assignment |
| `--em-tape-dir DIR` | `DART_EM_TAPE_DIR` | See required choices |
| `--em-checkpoint FILE`, `--resume` | `<tape dir>/dart_emtape_<pid>.ckpt` | Checkpoint EM iterations; resume when the fingerprint matches |

The EM uses fixed settings: at most 100 iterations, tolerance 1e-4, bit-score temperature ln 2. A read counts as damage and authentication evidence only when its top-two `gamma` margin is at least 0.5 and it has at most 2 effective references.

### Null model (spurious short-peptide rejection)

| Flag | Default | Description |
|------|---------|-------------|
| `--em-null-model FILE` | `<emi>.null` when present | Decoy null model: the binary `.null` sidecar (see [[File Formats and Memory]]), or the deprecated `bin lo hi mu beta n` TSV with a warning. The binary model is on the raw bit scale and is scaled by the EM's bit temperature (ln 2) at load |
| `--em-calib-model FILE` | — | Calibrated true-hit and null densities from `fit-calib` |
| `--no-null` | — | Run EM without a null model, also when `<emi>.null` exists |
| `--null-fdr Q` | `0.05` | Default reject rule: flag a read (bit `1`) when its per-bin target-decoy q-value `null_q` exceeds `Q`. Uncalibrated null only |
| `--keep-null-flagged` | off | Restore null-reject bit `0x1` reads to protein/gene abundance, assignment counts, coverage and summary inputs. By default they are excluded whenever a null rule ran, including an auto-discovered model. Harmless without a null model |
| `--null-queries N` | damage index records | Queries searched, the scale of the FDR. Give it when the searched set differs from the predicted proteins |
| `--null-p-max P` | — | Instead of `--null-fdr`: flag a read when `null_p`, the chance that a decoy query gets a best hit in the same aligned-length bin scoring at least as high, exceeds `P`. Exclusive with `--null-fdr` |
| `--em-null-tau F` | `0.5` | Calibrated null column only (`--em-calib-model`): reject a read when `gamma_null > tau` |

A sidecar in which no bin is fitted (fewer than two decoy queries with hits; a database too small
for chance hits) is reported as such and runs EM with the null coordinate off, the same as
`--no-null`. `--fit-null-from` and `--null-out` were removed in 2.0: use `hits2emi --decoy-hits`
or `dart null`.

Default exclusion does not change the per-read TSV, `.dcx`, the modern-baseline pool,
library-wide damage statistics or `null reject:` lines. Bits `0x2`, `0x4` and `0x8` alone
retain their existing treatment. When active, it reports
`null drop: <reads> reads, <eff> eff_reads removed from abundance` on stderr. The opt-out
instead prints `null drop: off (--keep-null-flagged)`. These are
the reads and EM credit actually removed, not all reads marked by any ambiguity bit.
In the known-content calibration, 52.8% of true 10-12 aa hits were null-flagged: excluding
chance hits also loses about half those short true hits. This is a sensitivity tradeoff,
not a universal error-rate estimate.

The stderr `Null model:` line names the rule and its basis, e.g. `reject per-bin target-decoy q > 0.05`
or `reject null_p > 0.05`, per submitted decoy or per decoy with a hit when the sidecar lacks the
submitted count. At the end one line per bin reports `null reject: bin 10-12 reads=N flagged=K (f%)`,
then under the FDR rule `chance=C bits at null_fdr=0.05: B`, where `C` is the chance best hits
expected in the bin and `B` the lowest kept bit score (`NA` when nothing is flagged), or under
`--null-p-max` `bits at null_p=0.05: S*`, the score below which the bin flags (`NA` when the bin
never flags). A total line counts the flagged reads that have no mismatch and therefore no table
row.

With `--em-calib-model`, a read is kept when `log f_true − log f_0 ≥ 0.5`, rejected when it is ≤ −5, and abstains in between (excluded, not counted as rejected).

### Damage model and per-read scoring

| Flag | Default | Description |
|------|---------|-------------|
| `--d-max F` | damage index | Damage level; needed only without `--damage-index` |
| `--lambda F` | damage index / EMI / `0.3` | Decay constant (default: from the damage index; 0.3 if absent). Without a damage index the EMI header is used before the fallback; an explicit value wins |
| `--refine-damage` | off | Re-estimate `d_max` from EM assignments |
| `--prior-ancient F` / `--auto-prior-ancient` | library π if DETECTED, else `0.10` | Read prior P(ancient) / estimate it from mean `p_read` |

Model parameters. Their defaults set the output columns, so change them only with a reason:

| Flag | Default | Description |
|------|---------|-------------|
| `--ancient-threshold F` / `--modern-threshold F` | `0.60` / `0.25` | Posterior cut-offs for the read classes |
| `--terminal-threshold F` | `0.50` | Minimum `p_read` for terminal evidence |
| `--min-damage-sites N` | auto | Minimum susceptible positions for site evidence (`max(1, median qlen / 10)`) |
| `--site-cap F` | `3.0` | Cap on \|logBF\| from site evidence |
| `--w0 F` | `0.30` | Absence-evidence tempering weight |

`is_damaged` is 1 when `posterior ≥ 0.7`. Identity evidence is always on.

### Protein authentication (binomial provenance LR)

The primary per-protein ancient call. See [[Interpreting Results]].

| Flag | Default | Description |
|------|---------|-------------|
| `--modern-damage-rate F` (`--eps0`) | `0.02` | Damaged-read rate expected for modern DNA (H0) |
| `--auth-alpha F` | `0.05` | Level for the LR power gate and the ancient call |
| `--per-read-damage-threshold F` | `0.50` | Count a read as damaged when `p_read > F` (strict inequality) |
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
| `--auto-calibrate-spurious` | off | Derive the last two from the 5th percentile of well-supported proteins (needs enough qualifying references); see [[Spurious-Hit-Filters]] |

### Functional profiling (requires `--map`)

`--map FILE` (`gene_id<TAB>group`), `--functional-summary FILE`, `--anvio-ko FILE`,
`--annotation-source STR` (default `DART`).

### Removed in 2.0

These flags stop the run with `Error: <flag> was removed` (exit 1). Drop them from old command lines; the behaviour you got without them is unchanged.

- No effect on the EM solver: `--em-streaming`, `--em-max-memory` / `-m`, `--em-null-fdr`, `--coverage-em`, `--coverage-em-iters`, `--coverage-em-tau`, `--coverage-em-bins`, `--depth-gate-lo`, `--depth-gate-hi`, `--w-min`.
- Fixed EM settings: `--em-iters`, `--em-lambda`, `--em-tol`, `--em-min-margin`, `--em-max-neff`, `--em-keep-llr`, `--em-reject-llr`, `--em-calib-temperature`, `--em-audit`.
- Extra outputs: `--protein-filtered`, `--combined-output`, `--blast8-unique`, `--corrected`, `--analysis-prefix`, `--analysis-proteins`, `--analysis-blast8`, `--analysis-categories`.
- Scoring and filter switches: `--max-dist`, `--threshold`, `--use-identity`, `--no-identity`, `--aln-min-identity`, `--aln-min-bits`, `--aln-max-evalue`, `--preset`.
- Null fitting moved out of `damage-annotate`: `--fit-null-from`, `--null-out`. Use `hits2emi --decoy-hits` or `dart null`; the error names them.

`--no-coverage-em` and `--em` are still accepted and do nothing, so scripts that pass them keep working.

---

## `dart ref-stats`

Per-reference coverage and identity for one sample. Run it once per library; it never pools.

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
dart damage-info hits.emi.null
```

Prints the damage profile stored in an `.agd` (human-readable or JSON), or a `.null` null model:
its fitted bins and provenance (dart version, creation time, decoy query and hit counts, database
label, input files with size and mtime).

---

## `dart null`

```bash
dart null [-o db.null] [--db-label STR] [--decoys-submitted N] INPUT...
```

Fits the decoy null model from any mix of 16-column decoy hits TSVs (plain or `.gz`) and `.null`
sidecars and writes one `.null`. In a hits TSV the rows whose query id starts with `DECOY_` are the
decoys; a file without such rows is taken as all-decoy, and the count taken is printed. Sidecars
are pooled exactly from their stored per-bin moments, so pooling sidecars equals fitting the
concatenated hits. `-o` defaults to `<INPUT>.null` with a single input and is required with more.
The deprecated TSV sidecar carries no moments and is refused; refit it from its decoy hits.
Pooled sidecars sum their decoys-submitted counts; the result is unknown if any input lacks one
(hits TSVs always do). `--decoys-submitted N` sets it explicitly.

Use it for one null per database and search configuration: fit from a few samples of a batch,
then pass `--em-null-model db.null` to every `damage-annotate` of that batch. Refit when the
database, the search options, the library type or the read length range changes.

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

Fits the coherent-LR calibration model used by `damage-annotate --em-calib-model`: `f_true` models true-source bit scores and `f_0` spurious-hit scores. The default fit includes a length-continuous Student-t model; `--legacy-bins` retains the discrete-bin form.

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

Environment: `DART`, `DB` (required), `MMSEQS`, `THREADS`. See [[Quick Start Tutorial]].
