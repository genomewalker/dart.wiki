# File Formats and Memory Usage

> Status as of 2026-10-25: checked against DART v2.0.1 (`82a84e4`, libtaph `933877c`): decoy null with the per-bin target-decoy FDR (`--null-fdr`, default 0.05; `null_q` column), sidecar version 2.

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

The header magic is `AGPEMI02` and the version is 7. `damage-annotate` and `ref-stats --emi` reject older versions. Rebuild an old index with a current writer.

Sections include the header, block directory, per-read degree and block mapping, read annotations, compressed column chunks, read/reference name dictionaries and footer. Rows are ordered by read, descending bit score and reference. Blocks target 65,536 rows and do not split a read. Hot columns can use ZSTD or LZ4 as recorded in the header; cold columns and dictionaries use the format's compression rules.

Dense read/reference IDs are 32-bit; alignment totals are 64-bit. Coordinates and per-row lengths are 16-bit. Do not assume longer references can be represented without loss merely because the total alignment count is large.

`hits2emi` and `hits2emi-stream` currently write empty read-annotation arrays. The former can store per-row damage values from AGD; the latter takes damage parameters as positional arguments. Keep the corresponding AGD for annotation rather than assuming the EMI is self-contained.

`emi-merge` unions read and reference names and keeps the best-bit-score row for duplicate (read, target) pairs. It changes IDs and removes duplicate memberships; it does not promise a byte-identical file to another writer. `emi-verify` checks structural integrity, row counts, ordering and duplicate memberships; it does not validate biological correctness or authenticate the sample.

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
  n_decoy_submitted u64 decoys submitted to the search, 0 = unknown (version 2 only; hits2emi now requires it, so 0 appears only in older sidecars)
  db_label        str   from --db-label, else empty
  n_inputs        u16
  inputs          n_inputs x { path str, size u64, mtime u64 }
magic_end    char[4]  "LUND"
```

A bin with fewer than 200 queries takes the fit pooled over every bin; when the pool gives no
finite Gumbel (fewer than two queries, or zero variance) no bin is fitted and `damage-annotate`
keeps the null coordinate off: the output equals `--no-null`, on the same tape path. Both
commands print the count as `k own, p pooled, u unfit of 6 bins`.
Bad magic, a truncated file, a version above 1 or bin edges that differ from the build are
errors. The deprecated TSV sidecar (`bin lo hi mu beta n`, already on the ln 2 scale) still loads
through `--em-null-model` with a warning; `dart null` refuses it because it carries no moments.

## Memory and I/O

`predict` processes reads in batches and can retain profiling/training data. Its memory grows with the batch size and the profiling and training buffers it keeps; measure it on a representative library.

`hits2emi --memory` controls TSV parsing, not the full v7 encode. That encode materializes rows and alignment strings for sorting. `--streaming` does not make this whole command bounded-memory. For MMseqs2 database input use `hits2emi-stream`; it avoids retaining every alignment but still holds metadata and name dictionaries whose size grows with distinct reads/references. The same qualification applies to `emi-merge`.

For `damage-annotate`, every EM run without `--em-calib-model` and without `--em-use-damage-mapping` uses an `O_DIRECT` tape, with or without a null model: the null costs one double per read (its best null log-density, gathered while the tape is written), never one record per alignment. Supply `--em-tape-dir` or `DART_EM_TAPE_DIR`. All supported configurations call the compact EM solver. There is no RAM-cap option: `--em-streaming`, `--em-max-memory` and `-m` were removed and are rejected. Tape input and transient final responsibilities do not make the whole operation independent of alignment count.

With `--dcx`, records are sorted by target before writing. DART keeps them in memory when they fit in an 8 GiB budget; a larger library spills sorted chunks to the EM tape directory, so give it `--em-tape-dir` or `DART_EM_TAPE_DIR`; the EM tape and the `.dcx` spill share that directory. Without one, such a run stops and says so. The largest single target is always held in memory, because blocks never split a target. With `--emit-multimap --dcx`, measured peak memory is about 0.7× the EMI size (a 204 GiB EMI peaked at 150 GiB).

`dart profile` and `fqdup profile` keep one shared set of OxoG and length-stratified count tables per run (about 80 MB) and a small buffer per worker, so memory hardly grows with `-t`: 50k reads took 0.15 GB at 4 threads and 0.9 GB at 96. Memory includes compact alignment and per-read/per-reference state. Use storage supporting `O_DIRECT`; a pathname such as /tmp does not by itself establish filesystem support.

`ref-stats --emi` decodes blocks and accumulates reference coverage, identities and read counts. A sequential prefetch thread can populate the file in page cache. Size the allocation from distinct references, reference lengths and actual measurements; old per-library timings are not general memory or throughput bounds.

The annotation outputs are listed in [[Output Formats]]. `--dcx` selects the columnar interchange path and requires EM. Its optional multi-map output is separate from the ordinary one-assignment-per-read TSV.
