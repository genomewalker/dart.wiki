# File Formats and Memory Usage

This page documents every file format produced or consumed by dart, the data each file contains, and how to estimate memory and compute requirements for each subcommand.

---

## Input Formats

dart reads standard sequence files. No special pre-processing is required.

| Format | Extension | Compressed | Notes |
|--------|-----------|-----------|-------|
| FASTA | `.fa`, `.fasta` | `.gz` | Protein or nucleotide |
| FASTQ | `.fq`, `.fastq` | `.gz` | Nucleotide only |

Gzip decompression uses `pigz` when available, falling back to `zcat`. Files are read in a single streaming pass; peak memory from I/O is bounded by the read buffer, not file size.

---

## dart predict — Outputs

`dart predict` reads FASTQ/FASTA and writes three output files.

### GFF3 Gene Predictions (`.gff`)

Standard GFF3. Column 9 carries dart-specific attributes:

| Attribute | Type | Description |
|-----------|------|-------------|
| `ID` | string | Unique gene identifier (`gene<N>`) |
| `frame` | int | Best reading frame (0, 1, or 2) |
| `conf` | float | Overall coding confidence (0–1) |
| `frame_pmax` | float | Posterior probability of the best frame |
| `frame_margin` | float | Gap between best and second-best frame posteriors |
| `damage_signal` | float | Damage consistency score (0.5 = baseline) |
| `damage_pct` | float | Per-read damage percentage (0–100) |
| `p_damaged` | float | Bayesian probability the read carries real damage (0–1) |
| `log_lr` | float | Log likelihood ratio: damage vs. modern model |
| `aa_corr` | int | Amino acid positions corrected by Bayesian stop repair |
| `stop_fix` | int | Stop codons repaired |
| `int_stops` | int | Remaining internal stop codons |

Coordinates are 1-based (GFF3 standard). Score column (col 6) carries the coding confidence.

### Protein FASTA (`.faa`)

One entry per predicted gene containing the **original** translated protein sequence. The corrected sequence (after Bayesian stop repair) is intentionally not written here — it is metadata, not a biological measurement.

### AGD Damage Index (`.agd`)

A binary hash table written alongside predictions. Required as input to `dart hits2emi` when damage-aware EM is desired.

**Magic:** `"AGD\x01"` (4 bytes, little-endian `0x01444741`)
**Current version:** 3
**Lookup:** O(1) by read name using FNV-1a hash with open chaining.

**File layout:**

```
[64-byte header]
  magic           u32
  version         u32
  num_records     u64   total reads stored
  num_buckets     u64   hash table capacity
  d_max           f32   sample-level maximum damage rate
  lambda          f32   damage decay rate (typically 0.3 aa⁻¹)
  library_type    u8    0=unknown, 1=single-stranded, 2=double-stranded
  damage_validated u8   (v3) both channels agree on real damage
  damage_artifact  u8   (v3) Channel A fired but Channel B flat
  channel_b_valid  u8   (v3) sufficient stop-codon data for Channel B
  stop_decay_llr  f32   (v3) log-likelihood ratio for stop-codon excess
  terminal_shift  f32   (v3) measured 5′ T/(T+C) elevation
  _reserved[20]
[Hash table buckets: num_buckets × 4 bytes]
[Records: num_records × 32 bytes]
[Chain pointers: num_records × 4 bytes]
```

**Per-read record (32 bytes):**

| Field | Type | Description |
|-------|------|-------------|
| `id_hash` | `u64` | FNV-1a hash of the read name |
| `seq_len` | `u16` | DNA sequence length (bp) |
| `frame_strand` | `u8` | bits[1:0] = frame (0–2); bit[7] = reverse strand |
| `damage_pct_q` | `u8` | `damage_pct × 2`, resolution 0.5%, max 127.5% |
| `p_damaged_q` | `u8` | `p_read_damaged × 255`, quantised to 8 bits |
| `n_5prime` | `u8` | Number of 5′ terminal codons stored (0–5) |
| `n_3prime` | `u8` | Number of 3′ terminal codons stored (0–5) |
| `codons_5prime[5]` | `u8[5]` | Codon indices from 5′ end (TCAG encoding, 0–63) |
| `codons_3prime[5]` | `u8[5]` | Codon indices from 3′ end |
| `nt_5prime[3]` | `u8[3]` | 12 nucleotides from 5′ terminus, 2 bits each (T=0 C=1 A=2 G=3) |
| `nt_3prime[3]` | `u8[3]` | 12 nucleotides from 3′ terminus |

AGD file size scales as approximately **40 bytes × number of predicted genes**.

---

## dart hits2emi — Outputs

`dart hits2emi` converts MMseqs2 tabular output into the EMI v5 columnar index, optionally embedding per-read damage scores from an AGD file.

### EMI v5 Columnar Index (`.emi`)

**Magic:** `"AGPEMI02"` (8 bytes, little-endian `0x3230494D45504741`)
**Current version:** 5
**Layout:** Columnar, Parquet-inspired. Rows are partitioned into **row groups** of 64 K alignments. Each column is stored as an independent compressed chunk within its row group, enabling parallel I/O and predicate pushdown.

**File structure:**

```
[128-byte header]
  magic                       u64
  version                     u32   (must be 5)
  flags                       u32   bit 0 = sorted by (read, score desc)
                                    bit 1 = has alignment strings
                                    bit 2 = has row-group read index
  num_alignments              u64
  num_reads                   u32
  num_refs                    u32
  num_row_groups              u32
  row_group_size              u32   fixed at 65536
  row_group_dir_offset        u64   → row group directory
  string_dict_offset          u64   → read/ref name dictionaries
  csr_offsets_offset          u64   → CSR read→alignment index
  d_max                       f32   sample-level damage
  lambda                      f32   decay rate
  _reserved[36]

[Row group directory: num_row_groups × RowGroupMeta]
  Each RowGroupMeta = {
    num_rows: u32,  first_read_idx: u32,
    columns[21]: ColumnChunk  (offset u64, sizes u32, codec u8, stats)
  }

[String dictionaries]
  read names: count u32, offsets u32[], data bytes (null-separated)
  ref  names: count u32, offsets u32[], data bytes

[Row group data — 21 column types per group]

[Optional row-group read index]
[CSR read offsets: (num_reads+1) × u64]
```

**Columns stored per alignment:**

| Column | Type | Description |
|--------|------|-------------|
| `READ_IDX` | `u32` | Read index (into string dictionary) |
| `REF_IDX` | `u32` | Reference/protein index |
| `BIT_SCORE` | `f32` | MMseqs2 bit score |
| `DAMAGE_SCORE` | `f32` | Per-read $p_{\text{damaged}}$ prior from AGD (0 if no AGD) |
| `EVALUE_LOG10` | `f32` | $\log_{10}(E\text{-value})$ |
| `IDENTITY_Q` | `u16` | Fractional identity × 65535 |
| `ALN_LEN` | `u16` | Alignment length (amino acids) |
| `QSTART`, `QEND` | `u16` | Query start/end (1-based) |
| `TSTART`, `TEND` | `u16` | Target start/end (1-based) |
| `TLEN` | `u16` | Target (reference protein) length |
| `QLEN` | `u16` | Query read length |
| `MISMATCH`, `GAPOPEN` | `u16` | Alignment statistics |
| `QALN`, `TALN` | `var` | Query/target alignment strings (optional) |
| `DMG_K` | `u16` | Damage-consistent hits among opportunities |
| `DMG_M` | `u16` | Total damage opportunities in aligned columns |
| `DMG_LL_A` | `f32` | $\log P(\text{evidence} \mid \text{ancient})$ |
| `DMG_LL_M` | `f32` | $\log P(\text{evidence} \mid \text{modern})$ |

Compression per column chunk is selectable (none, LZ4, or zstd). EMI files are typically 60–70% of the uncompressed size of the equivalent BLAST tabular output.

---

## dart damage-annotate — Outputs

All outputs share a common `--analysis-prefix <PATH>` prefix.

### reads.tsv

One row per alignment. Key columns:

| Column | Description |
|--------|-------------|
| `query_id` | AGP read name (encodes strand and frame, e.g. `READ_+_1`) |
| `target_id` | Reference protein identifier |
| `evalue`, `bits`, `fident`, `alnlen` | Alignment statistics |
| `damage_consistent`, `non_damage` | Counts of C→T / G→A hits in opportune vs. non-opportune positions |
| `p_damaged`, `posterior` | Per-alignment Bayesian damage probability |
| `is_damaged` | Binary classification (`.` if not damage-informative) |
| `gamma` | EM assignment weight (0–1); 1.0 for best hit when not multi-mapping |
| `gamma_ancient` | EM-weighted ancient probability |
| `em_keep` | Whether the alignment is retained after EM filtering |
| `tier`, `damage_class` | Confidence tier and damage class label |

### protein.tsv

One row per reference protein that passes mapping filters. 47 columns covering:

- **Counts:** `n_reads`, `eff_reads` (EM-weighted), `n_damage_reads`, `n_damaged`
- **Damage statistics:** `max_p_damaged`, `mean_p_damaged`, `frac_damaged`, `p_protein_damaged`, `log_bf`, `delta_mle`, confidence interval
- **Coverage:** `breadth`, `abundance`, `depth_evenness`, `coverage_deviance`, `completeness_fhat`
- **Positional filters:** `positional_score`, `terminal_middle_ratio`, `n_unique_starts`, `start_diversity`, `start_span`
- **EM assignments:** `assign_n_reads`, `assign_ancient_frac`, `assign_ci_low`, `assign_ci_high`
- **Filter outcome:** `pass_mapping_filter`, `filter_fail` (reason string if failed)

### genes.tsv (`--gene-summary`)

One row per reference passing all filters. 28 columns — a subset of protein.tsv focused on abundance and damage:

`target_id`, `n_reads`, `eff_reads`, `n_damage_reads`, `eff_damage_reads`, `n_ancient`, `n_modern`, `n_undetermined`, `ancient_frac`, `ci_low`, `ci_high`, `mean_posterior`, `mean_identity`, `breadth`, `abundance`, `depth_std`, `depth_evenness`, `n_unique_starts`, `start_diversity`, `start_span`, `positional_score`, `terminal_middle_ratio`, `avg_aln_len`, `std_aln_len`, `coverage_deviance`, `completeness_fhat`, `coverage_weight`, `abundance_adjusted`.

### functional.tsv (`--functional-summary`)

One row per functional group (KO, CAZy family, etc.) from a `--map gene→group` file. 15 columns:

`db`, `function_id`, `level`, `n_genes`, `n_reads`, `n_ancient`, `n_modern`, `n_undetermined`, `ancient_frac`, `ci_low`, `ci_high`, `mean_posterior`, `n_damaged_genes`, `damaged_gene_frac`, `damage_enrichment`.

`damage_enrichment` is the ratio of this group's `damaged_gene_frac` to the global baseline.

---

## Memory Usage

### dart predict

Memory scales with **read length and read count** processed simultaneously. The frame selector and scoring model operate read-by-read; peak usage is dominated by the read buffer and the damage model profile cache (keyed on sequence length). Typical usage: **2–8 GB** regardless of total dataset size.

### dart hits2emi

Reads the AGD hash table entirely into RAM, then streams the MMseqs2 TSV. Peak usage is dominated by the in-memory string dictionary for read and reference names. Typical usage: **4–16 GB** for databases up to 10 million reference proteins.

### dart damage-annotate

This is the memory-intensive step. The EMI file is memory-mapped (`mmap MAP_PRIVATE`), so its pages are backed by the OS file cache. On top of this, the EM solver materialises flat columnar arrays in heap memory.

**In-memory EM mode** (default when data fits within `--em-max-memory`):

$$M_{\text{total}} \approx M_{\text{EMI}} + N_{\text{aln}} \times 48 \;\text{bytes} + N_{\text{reads}} \times 8 \;\text{bytes}$$

where $M_{\text{EMI}}$ is the EMI file size (OS page cache), $N_{\text{aln}}$ is the number of alignments, and the 48 bytes/alignment covers six 4-byte columnar arrays plus two 8-byte `double` gamma accumulators per SQUAREM iteration.

For a 70 GB EMI file with 1.2 billion alignments and 46 million reads:

$$M_{\text{total}} \approx 70\;\text{GB} + 1.2 \times 10^9 \times 48\;\text{B} + 4.6 \times 10^7 \times 8\;\text{B} \approx 70 + 58 + 0.4 \approx 128\;\text{GB}$$

**Streaming EM mode** (enabled automatically when the estimate exceeds `--em-max-memory`):

$$M_{\text{total}} \approx M_{\text{EMI}} + N_{\text{refs}} \times 40 \;\text{bytes}$$

The full gamma array is never materialised; computation happens within each 64 K-row row-group scan. Runtime increases approximately 2.5× compared to in-memory mode.

**The `--em-max-memory` / `-m` flag** (default: 4096 MB) sets the threshold at which dart automatically switches to streaming. The switch is transparent: dart estimates required memory before loading data and streams if the estimate exceeds the limit.

To force streaming unconditionally: `--em-streaming`.

---

### Memory Planning Table

For cluster jobs, allocate based on EMI file size. The rule of thumb is **3× EMI file size** for in-memory mode (comfortable headroom). Use 1.5× for streaming mode.

| EMI file size | In-memory allocation | Streaming allocation | Auto-streams at `-m` |
|---------------|---------------------|---------------------|----------------------|
| 5 GB | 16 GB | 8 GB | ≤ 3 GB |
| 15 GB | 48 GB | 24 GB | ≤ 9 GB |
| 30 GB | 96 GB | 48 GB | ≤ 18 GB |
| 50 GB | 160 GB | 80 GB | ≤ 30 GB |
| 70 GB | 220 GB | 110 GB | ≤ 42 GB |
| 100 GB | 310 GB | 155 GB | ≤ 60 GB |

**Snakemake/SLURM resource function** (scales dynamically per-sample):

```python
resources:
    mem_mb = lambda wc, input: max(32000, int(os.path.getsize(input.emi) / 1e6) * 3),
    runtime = 0
params:
    em_memory = lambda wc, input: max(8000, int(os.path.getsize(input.emi) / 1e6))
shell:
    "dart damage-annotate --emi {input.emi} -m {params.em_memory} ..."
```

This gives dart a comfortable EM memory cap (1× file size) within a 3× SLURM allocation, with streaming as automatic fallback for any sample that exceeds the cap.

---

## Format Version History

| Format | Version | Key change |
|--------|---------|------------|
| AGD | v1 | Initial flat hash table |
| AGD | v2 | Added codon terminal arrays |
| AGD | v3 | Added two-channel validation fields (`damage_validated`, `stop_decay_llr`, …) |
| EMI | v1 (`AGPEMI01`) | Flat record layout, 32 bytes/alignment |
| EMI | v2 (`AGPEMI02`) | Columnar row-group layout, row group read index |
| EMI | v3 | Row-group read index for fast seeking |
| EMI | v4 | Added `QSTART`, `QEND`, `MISMATCH`, `GAPOPEN` columns |
| EMI | v5 | Added `DMG_K`, `DMG_M`, `DMG_LL_A`, `DMG_LL_M` (damage evidence columns) |
