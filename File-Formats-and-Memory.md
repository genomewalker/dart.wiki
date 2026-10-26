# File Formats and Memory Usage

## Inputs and prediction products

| Input | Consumer |
|---|---|
| FASTA/FASTQ, optionally gzip-compressed | `predict`, `profile` |
| Fixed 16-column search TSV | `hits2emi`, `ref-stats --hits` |
| MMseqs2 query/result/target databases | `hits2emi-stream` |
| fqdup binary TDM1 library damage summary | `predict --library-profile` |
| Null or calibration sidecar | `damage-annotate --em-null-model/--em-calib-model` |

The search order is `query,target,fident,alnlen,mismatch,gapopen,qstart,qend,tstart,tend,evalue,bits,qlen,tlen,qaln,taln`. `hits2emi` supports gzip TSV input; use the documented input form for each other command.

Prediction writes GFF3 and optional observed, corrected or masked protein FASTAs, nucleotide FASTAs, a JSON summary and an AGD damage index. AGD contains per-ORF data and the library profile; it is not the same format as TDM1. See [[Output Formats]] for schemas.

## EMI v7

The header magic is `AGPEMI02` and the version is 7. `damage-annotate` and `ref-stats --emi` reject other versions; rebuild an old index with `hits2emi`.

Sections include the header, block directory, per-read degree and block mapping, read annotations, compressed column chunks, read/reference name dictionaries and footer. Rows are ordered by read, descending bit score and reference. Blocks target 65,536 rows and do not split a read. Column chunks are compressed with ZSTD or LZ4, as recorded in the header.

Dense read/reference IDs are 32-bit; alignment totals are 64-bit. Coordinates and per-row lengths are 16-bit, so positions past 65,535 cannot be stored.

`hits2emi` can store per-row damage values from an AGD, and `hits2emi-stream` takes damage parameters as positional arguments. Neither writes read annotations, so keep the AGD from `predict` for `damage-annotate`.

`emi-merge` unions read and reference names and keeps the best-bit-score row for duplicate (read, target) pairs. It renumbers IDs and removes duplicate memberships, so its output is not byte-identical to another writer's. `emi-verify` checks the structure, row counts, ordering and duplicate memberships, not the biology.

## Null model sidecar `.null`

`hits2emi --decoy-hits` and `dart null` write it; `damage-annotate` loads `<emi>.null` next to the
EMI (or `--em-null-model FILE`) and `damage-info FILE.null` prints it. Little-endian, fixed
header, length-prefixed strings (u32 length + bytes), trailing magic so truncation is caught.

```
magic        char[4]  "DNUL"
version      u16      2 (version 1 has no n_decoy_submitted and still loads)
flags        u16      0
n_bins       u16      6
edges        u16[n_bins+1]   4 7 10 13 17 25 65535 (aligned length, must match the build)
per bin (n_bins times):
  mu         f64      Gumbel location, raw bit scale (unfit bin: 0)
  beta       f64      Gumbel scale    (unfit bin: 0)
  n          u32      decoy queries in the bin
  sum        f64      sum of the best decoy bit score over the bin's queries  (for pooling)
  sum_sq     f64      sum of squares
provenance:
  dart_version    str
  created_utc     u64   unix seconds
  n_decoy_queries u64   queries with at least one hit
  n_decoy_hits    u64   rows read
  n_decoy_submitted u64 decoys submitted to the search, 0 = unknown (version 2 only)
  db_label        str   from --db-label, else empty
  n_inputs        u16
  inputs          n_inputs x { path str, size u64, mtime u64 }
magic_end    char[4]  "LUND"
```

A bin with fewer than 200 queries uses the fit pooled over all bins. If the pool gives no finite
Gumbel (fewer than two queries, or zero variance), no bin is fitted and `damage-annotate` runs
as with `--no-null`. Both commands print the result as `k own, p pooled, u unfit of 6 bins`.
Bad magic, a truncated file, an unknown version or bin edges that differ from the build are
errors. The deprecated TSV sidecar (`bin lo hi mu beta n`, already on the ln 2 scale) still loads
through `--em-null-model` with a warning; `dart null` refuses it because it carries no moments.

## Memory and I/O

**predict** reads in batches. Its memory depends on the batch size and on the profiling and
training buffers; measure it on a representative library.

**hits2emi** sorts every row and alignment string in memory to write the EMI, so its memory grows
with the number of alignments. `--memory` only limits TSV parsing, and `--streaming` does not
bound the whole command. For MMseqs2 database input, `hits2emi-stream` avoids holding every
alignment but still keeps metadata and name dictionaries that grow with the number of distinct
reads and references. `emi-merge` behaves the same way.

**damage-annotate** writes the EM input to a tape file opened with `O_DIRECT`, unless it runs
with `--em-calib-model` or `--em-use-damage-mapping`. Point `--em-tape-dir` or
`DART_EM_TAPE_DIR` at a local disk whose file system supports `O_DIRECT` (tmpfs does not). The
null model adds one double per read. Memory still grows with the number of alignments, reads and
references, and there is no option to cap it.

With `--dcx`, records are sorted by target before they are written. They stay in memory up to
8 GiB; past that, sorted chunks spill to the tape directory, and the run stops if none is set.
The largest single target is always held in memory, because blocks never split a target. With
`--emit-multimap --dcx`, peak memory was about 0.7× the EMI size (150 GiB for a 204 GiB EMI).
`--dcx` requires EM, and its multi-map output is separate from the usual one-row-per-read TSV.

**profile** (`dart profile`, `fqdup profile`) keeps one shared set of count tables (about 80 MB)
and a small buffer per thread, so memory barely grows with `-t`: 50,000 reads took 0.15 GB at 4
threads and 0.9 GB at 96.

**ref-stats --emi** keeps coverage, identities and read counts per reference, so its memory
scales with the number and length of references. A prefetch thread reads the file sequentially,
which fills the page cache with it.

The annotation outputs are listed in [[Output Formats]].
