# Command Reference

Use `dart --help` for the top-level command list. All flags listed here can also be viewed with `dart <command> --help`.

---

## Tutorial wrapper

```bash
cd examples/tutorial
DART=../../build/dart DB=./ref_proteins.faa.gz bash run_tutorial.sh
```

Environment variables: `DART`, `DB` (required), `MMSEQS`, `THREADS`, `VTML`.

---

## `dart predict`

Gene prediction from FASTQ/FASTA reads.

```bash
dart predict -i reads.fq.gz -o predictions.gff [options]
```

| Flag | Default | Description |
|------|---------|-------------|
| `-i / --input FILE` | required | Input reads (FASTQ/FASTA, gzip supported) |
| `-o FILE` | required | Output GFF3 file |
| `--fasta-aa FILE` | — | Write predicted protein sequences (FASTA) |
| `--fasta-aa-masked FILE` | — | Write masked protein sequences (FASTA) |
| `--damage-index FILE` | — | Write binary damage index (.agd) for downstream use |
| `--summary FILE` | — | Write JSON summary of damage profile and run stats |
| `--adaptive` | off | Adaptive frame selection (slower, higher sensitivity) |
| `--domain` | `gtdb` | Reference domain: `gtdb`, `fungi`, `plant`, `protozoa`, `invertebrate`, `viral` |
| `--threads N` | runtime | Number of OpenMP threads |

---

## `dart sample-damage`

Pass-1 damage profiling only — estimates $d_{\max}$ and $\lambda$ without gene prediction.

```bash
dart sample-damage reads.fq.gz [options]
```

Outputs a JSON damage profile. Use `--output FILE` to write it to disk instead of stdout.

---

## `dart hits2emi`

Converts MMseqs2 TSV alignments to EMI v5 format for EM reassignment and damage annotation.

```bash
dart hits2emi -i hits.tsv -o hits.emi [options]
```

| Flag | Default | Description |
|------|---------|-------------|
| `-i FILE` | required | MMseqs2 TSV (m8 format) |
| `-o FILE` | required | Output EMI file |
| `--damage-index FILE` | — | AGD index from `dart predict`; embeds per-read damage scores |
| `--threads N` | runtime | Threads for building the EMI index |
| `--memory SIZE` | `4G` | Memory budget (e.g. `4G`, `16G`) |
| `--streaming` | off | Low-memory streaming mode (~2× slower) |

---

## `dart damage-annotate`

Post-mapping damage annotation with EM multi-mapping resolution and Bayesian damage scoring.

```bash
dart damage-annotate --emi hits.emi [options]
```

### Input / output

| Flag | Description |
|------|-------------|
| `--emi / -i FILE` | EMI v5 index (required) |
| `-o FILE` | Per-read damage summary TSV (default: stdout) |
| `--protein-summary FILE` | Per-protein aggregated damage TSV |
| `--protein-filtered FILE` | Per-protein filtered subset TSV |
| `--gene-summary FILE` | Per-gene statistics TSV |
| `--combined-output FILE` | Per-target combined protein+gene summary TSV |
| `--blast8-unique FILE` | BLAST8-like hits for unique mappers only |
| `--sites FILE` | Per-site damage calls TSV |
| `--corrected FILE` | Reference-guided corrected proteins FASTA |
| `--analysis-prefix STR` | Output prefix: generates `.reads.tsv`, `.protein.tsv`, `.blast8.unique.tsv`, `.categories.tsv` |
| `--analysis-proteins FILE` | Proteins output (alternative to prefix) |
| `--analysis-blast8 FILE` | Unique BLAST8 output (alternative to prefix) |
| `--analysis-categories FILE` | Categories output (alternative to prefix) |

### Damage model

| Flag | Default | Description |
|------|---------|-------------|
| `--damage-index FILE` | — | Binary AGD index from `dart predict`; enables synonymous damage detection |
| `--d-max RATE` | auto | Override sample damage rate |
| `--lambda FLOAT` | `0.3` | Decay constant |
| `--max-dist INT` | `-1` (off) | Positional filter: max nt from terminus |
| `--library-type TYPE` | `auto` | Library type: `ss`, `ds`, or `auto` |
| `--threshold FLOAT` | `0.7` | Posterior classification threshold; adds `is_damaged` column |
| `--no-identity` | — | Disable identity evidence (enabled by default) |
| `--refine-damage` | off | Re-estimate d_max via gamma-weighted MLE after EM converges (anchors d_max to EM-identified ancient reads) |

### Bayesian scoring

| Flag | Default | Description |
|------|---------|-------------|
| `--prior-ancient FLOAT` | `0.10` | Prior P(ancient) |
| `--auto-prior-ancient` | off | Auto-calibrate prior from mean p_read distribution (requires `--damage-index`) |
| `--min-damage-sites INT` | auto | Min susceptible AA positions to use site evidence (default: max(1, median_qlen/10)) |

### Decision-layer thresholds

These flags expose the scoring constants as tunable parameters. Defaults match the published benchmark values; adjust only if you have domain-specific reasons.

| Flag | Default | Description |
|------|---------|-------------|
| `--ancient-threshold FLOAT` | `0.60` | Posterior cutoff for `damage_class = ancient`; reads above this are classified as ancient-confident |
| `--modern-threshold FLOAT` | `0.25` | Posterior cutoff for `damage_class = modern`; reads below this are classified as modern |
| `--terminal-threshold FLOAT` | `0.50` | Minimum $p_\text{read}$ for a read to contribute terminal Bayes factor evidence |
| `--site-cap FLOAT` | `3.0` | Maximum $\|\log BF_\text{sites}\|$ per protein (caps extreme site evidence) |
| `--w0 FLOAT` | `0.30` | Absence-evidence tempering weight for $\log BF_\text{sites}^{-}$ (0 = disable absence term) |

### Gene summary filters

| Flag | Default | Description |
|------|---------|-------------|
| `--min-reads INT` | `3` | Minimum read count |
| `--min-breadth FLOAT` | `0.10` | Minimum breadth of coverage |
| `--min-depth FLOAT` | `0.5` | Minimum mean depth |

### Spurious-hit filters

See [[Spurious-Hit-Filters]] for full documentation, diagrams, and aDNA recommendations.

| Flag | Default | Description |
|------|---------|-------------|
| `--min-positional-score FLOAT` | `0` (off) | Min read-start diversity score (range 0–1) |
| `--min-terminal-ratio FLOAT` | `0` (off) | Min normalised terminal/middle coverage ratio |
| `--auto-calibrate-spurious` | off | Auto-derive both thresholds from data (5th percentile of well-supported proteins). If `--min-terminal-ratio` is explicitly provided, its value is preserved and only the positional score is auto-calibrated. |

**Recommended for aDNA:** `--auto-calibrate-spurious`

### Presets

Presets are applied immediately; individual flags placed **after** `--preset` override them.

| Preset | Effect |
|--------|--------|
| `--preset loose` | min-reads=1, breadth=0, depth=0, min-damage-sites=1 |
| `--preset strict` | min-reads=5, breadth=0.20, depth=1.0, auto-calibrate-spurious, min-damage-sites=5 |

### EM reassignment

| Flag | Default | Description |
|------|---------|-------------|
| `--no-em` | — | Disable EM; use best-hit only |
| `--em-iters INT` | `100` | Max EM iterations |
| `--em-lambda FLOAT` | `3.0` | Temperature parameter |
| `--em-tol FLOAT` | `1e-4` | Convergence tolerance |
| `--em-min-prob FLOAT` | `1e-6` | Min EM posterior to keep alignment |
| `--em-streaming` | off | Low-memory streaming EM (~2.5× slower) |
| `--em-max-memory / -m MB` | `4096` | Max EM memory; auto-switches to streaming if exceeded |

### Coverage-aware EM (opt-in)

| Flag | Default | Description |
|------|---------|-------------|
| `--coverage-em` | off | Enable coverage-aware outer EM loop |
| `--coverage-em-iters INT` | `5` | Max outer EM iterations |
| `--coverage-em-tau FLOAT` | `0.13` | KL penalty temperature |
| `--coverage-em-bins INT` | `6` | Coverage bins per protein |
| `--depth-gate-lo FLOAT` | `8.0` | Effective read count below which no coverage penalty is applied |
| `--depth-gate-hi FLOAT` | `20.0` | Effective read count above which full penalty is applied (linear gate between lo and hi) |
| `--w-min FLOAT` | `0.20` | Minimum coverage weight floor (proteins at or below this floor are fully penalised) |

### Functional profiling

Requires `--map`.

| Flag | Description |
|------|-------------|
| `--map FILE` | Gene-to-group mapping TSV (`gene_id<TAB>group`) |
| `--functional-summary FILE` | Per-function stats TSV |
| `--anvio-ko FILE` | Gene-level group abundance for anvi-estimate-metabolism |
| `--annotation-source STR` | Source label for anvi output (default: `DART`) |

### Alignment pre-filters

Applied before any processing.

| Flag | Default | Description |
|------|---------|-------------|
| `--aln-min-identity FLOAT` | `0` (off) | Min identity fraction |
| `--aln-min-bits FLOAT` | `0` (off) | Min bit score |
| `--aln-max-evalue FLOAT` | `1e10` (off) | Max e-value |

### Other

| Flag | Default | Description |
|------|---------|-------------|
| `--threads / -t INT` | runtime | OpenMP threads for EMI scans |
| `-v` | off | Verbose output |

---

## `dart damage-profile`

Terminal profile computation for mapped reads (BAM/SAM input).

```bash
dart damage-profile -i aligned.bam -o profile.json [options]
```

---

## `dart validate`

Validation against aMGSIM-style ground truth.

```bash
dart validate -i predictions.gff -g ground_truth.tsv [options]
```

---

## Pipeline order

```
reads.fq.gz
    │
    ├─ dart predict          → predictions.gff + predictions.agd
    │
    ├─ mmseqs search         → hits.tsv
    │
    ├─ dart hits2emi         → hits.emi
    │
    └─ dart damage-annotate  → damage_annotated.tsv + protein_summary.tsv
```
