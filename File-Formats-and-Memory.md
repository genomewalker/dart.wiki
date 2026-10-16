# File Formats and Memory Usage

> **Status as of 2026-10-16** (DART `main`, commit 78d253b). EMI is **v7**; the v5/v6 layout that
> used to be described here is no longer read by `damage-annotate` or `ref-stats`. Column-level
> output schemas are in [[Output Formats]]; their meaning in [[Interpreting Results]].

---

## Input formats

| Format | Extension | Compressed | Used by |
|--------|-----------|-----------|---------|
| FASTQ / FASTA reads | `.fq`, `.fastq`, `.fa` | `.gz` | `predict`, `profile`, `simulate` output |
| MMseqs2 hits, 16 columns | `.tsv` | `.gz` | `hits2emi`, `ref-stats --hits` |
| MMseqs2 query / result / target DBs | — | — | `hits2emi-stream` |
| fqdup damage summary (`TDM1`) | — | — | `predict --library-profile` |
| Null model sidecar (`bin lo hi mu beta n`) | `.tsv` | — | `damage-annotate --em-null-model` |
| Calibration model | — | — | `damage-annotate --em-calib-model` (from `fit-calib`) |

The 16-column hits order is fixed:
`query,target,fident,alnlen,mismatch,gapopen,qstart,qend,tstart,tend,evalue,bits,qlen,tlen,qaln,taln`.
gzip input is decompressed in process (rapidgzip with ISA-L); there is no pigz/zcat dependency.

---

## `dart predict` outputs

| File | Flag | Content |
|------|------|---------|
| GFF3 | `-o` | One `CDS` line per ORF with `damage_pct`, `p_damaged`, `aa_corr`, `stop_fix` |
| Protein FASTA | `--fasta-aa` | ORF id `<read>_<strand>_<frame>_<ordinal>` plus damage attributes in the header |
| Masked proteins | `--fasta-aa-masked` | Terminal damage stops as `X` (search input) |
| AGD damage index | `--damage-index` | Binary, one record per ORF: length, frame, strand, `p_read`, terminal codon context; header holds `d_max`, `lambda` and the library damage state. `dart damage-info` prints it. |
| JSON summary | `--summary` | Sample damage profile and run statistics, including the libtaph SHA |

---

## EMI v7 (`hits2emi`, `hits2emi-stream`, `emi-merge`)

Magic `AGPEMI02`, version 7, little-endian.

```
header (256 B: counts, flags, d_max, lambda, block target, section table)
block directory      one entry per block: start row, rows, first/last read, chunk offset
read degree          u16 per read + u32 escape array for degrees ≥ 65535
read → block         u32 per read
read annotations     fixed-size per-read record (empty when written by hits2emi / hits2emi-stream)
block chunks         per block, one ZSTD chunk per column (hot columns first, then cold)
read-name dictionary front-coded, ZSTD
ref-name dictionary  front-coded, ZSTD
footer               trailing magic (detects truncation)
```

Rows are in total order: read, then bit score descending, then reference, then original order.
Blocks target 65,536 rows but never split a read. Per-row fields are listed in
[[Output Formats]]. Coordinates and lengths are 16-bit.

Three writers produce identical rows for the same alignments:

| Writer | Input | Memory |
|--------|-------|--------|
| `hits2emi` | 16-column TSV | Parses with a bounded budget (`--memory`), then holds all rows in RAM for the v7 sort (≈1 GB for 2.2 M rows) |
| `hits2emi-stream` | MMseqs2 DBs | Independent of the number of hits: reference map, block table and a bounded reorder ring |
| `emi-merge` | Several v7 files | Streaming; global read/ref dictionaries plus a reorder ring |

`dart emi-verify` checks the invariants (degree CSR, totals, no duplicate `(read, target)`, per-read
order, footer).

---

## `dart damage-annotate` outputs

| File | Flag | Rows |
|------|------|------|
| Per-read TSV | `-o` | One per assigned read (EM columns appended by default) |
| Gene summary | `--gene-summary` | One per reference passing the filters (28 columns) |
| Protein summary | `--protein-summary` | One per reference (75 columns, including authentication) |
| Filtered proteins | `--protein-filtered` | Protein summary rows that pass the filters |
| Combined | `--combined-output` | Protein + gene summary per target |
| Unique BLAST8 | `--blast8-unique` | Unique mappers only |
| Sites | `--sites` | Per-site damage calls |
| Corrected proteins | `--corrected` | Reference-guided corrected FASTA |
| `.dcx` | `--dcx` | Columnar interchange (grain A reads, grain B sites); replaces `--sites`, `-o`, `--protein-summary` |
| Analysis bundle | `--analysis-prefix P` | `P.reads.tsv`, `P.protein.tsv`, `P.blast8.unique.tsv`, `P.categories.tsv` |
| Functional summary | `--functional-summary` (with `--map`) | One per group: `db function_id level n_genes n_reads n_ancient n_modern n_undetermined ancient_frac ci_low ci_high mean_posterior n_damaged_genes damaged_gene_frac damage_enrichment` |

## `dart ref-stats` output

One TSV per sample: `sample_id ref_id ref_length n_reads n_alns breadth depth_mean avg_identity`.

---

## Memory and I/O

### `dart predict`

Read-by-read; peak memory is the read buffer plus the damage-profile cache. Typically 2–8 GB.

### `dart hits2emi`

Bounded parse (`--memory`, default 10% of RAM), then all rows in RAM for the v7 encode: about
450 bytes per hit (1.0 GB peak for 2.2 M hits). `--memory` and `--streaming` do not cap that
second step. Use `hits2emi-stream` for searches with hundreds of millions of hits.

### `dart damage-annotate`

The EMI is memory-mapped, and block chunks are read with `pread` (safe on NFS under many threads).
The EM streams its hot columns from an `O_DIRECT` tape in `--em-tape-dir` / `DART_EM_TAPE_DIR`, so
per-alignment EM state is not held in RAM; per-read state is about 68 bytes per read. Put the tape
on node-local NVMe for large libraries.

The older planning rule (about 3 × EMI size in-memory, 1.5 × streaming, `--em-max-memory`
auto-switch at 4096 MB) was measured on the pre-tape EM of v1.1.0 and has not been re-measured for
the tape path.

### `dart ref-stats`

One bitset per covered reference plus running sums. With `--emi`, a background thread reads the
file sequentially, which keeps NFS readahead working and fills the page cache with the whole file.
Measured on 2026-10-16, 32 threads, cold NFS:

| EMI size | Alignments | References | Wall | RSS |
|----------|-----------|-----------|------|-----|
| 47 GB | 3.9 B | 48 M | 1 min 48 s | 7.6 GB |
| 189 GB | 15.4 B | 52 M | 3 min 39 s | 11.6 GB |

For EMI files of 47–453 GB, RSS stayed between 7 and 13 GB. Run one large library per node.

---

## Format version history

| Format | Version | Key change |
|--------|---------|------------|
| AGD | v1–v3 | Hash table; terminal codon arrays; two-channel validation fields |
| AGD | v5+ | Library damage state in the header (`255` = older index without it) |
| EMI | v1–v5 | Flat, then columnar row groups; damage evidence columns in v5 |
| EMI | v6 | Last row-group format, written by `hits2emi` until commit c57e0b0 |
| EMI | v7 | Read-aligned blocks, degree CSR, front-coded name dictionaries, footer magic; the only version read since cbb5944 |
