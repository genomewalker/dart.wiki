# Spurious-Hit Filters

Two optional filters reject proteins whose read-coverage pattern is inconsistent with random fragmentation of a real gene. Both default to 0 (off).

- [`--min-positional-score`](#positional-score----min-positional-score) — reads clustered at one spot on the protein
- [`--min-terminal-ratio`](#terminal-ratio----min-terminal-ratio) — reads avoiding one or both ends of the protein
- [`--auto-calibrate-spurious`](#auto-calibration----auto-calibrate-spurious) — derive both thresholds from the data automatically

---

## Positional score (`--min-positional-score`)

When many reads align to a short conserved sequence motif rather than a full gene, they all pile up at the same position on the reference protein. The positional score detects this by measuring how spread out read start positions are:

$$s_{\mathrm{pos}} = \sqrt{d_{\mathrm{uniq}} \cdot w_{\mathrm{span}}}$$

$$d_{\mathrm{uniq}} = \frac{|\mathcal{S}|}{\min(n,\; L)} \qquad w_{\mathrm{span}} = \frac{p_{\max} - p_{\min} + 1}{L}$$

$|\mathcal{S}|$ is the number of distinct alignment start positions, $n$ is the read count, $L$ is the reference protein length in amino acids, and $p_{\max}, p_{\min}$ are the outermost and innermost observed start positions. $d_{\mathrm{uniq}}$ measures how many distinct start positions are used relative to the maximum possible. $w_{\mathrm{span}}$ measures how far apart the outermost starts are relative to the protein length. The geometric mean requires **both** to be simultaneously high.

```
  reference protein (100 aa)
  |<-------- 0-50 aa -------->|<-------- 50-100 aa ------->|

Spurious (motif hit) - all reads pile up in one region:

  coverage
  10 |          ████████████████
   8 |          ████████████████
   6 |          ████████████████
   4 |          ████████████████
   2 |          ████████████████
     |---+------+------+------+-
     0  10     40     70    100

  w_span = 0.12,  d_uniq = 0.55,  s_pos = 0.26   FAIL

Authentic (real gene) - reads start across the full length:

  coverage
   6 | █  ██  █  █   █  ██  █ █
   4 | █  ██  █  █   █  ██  █ █
   2 | ██ ██ ██  ██ ██  ██ ██ █
     |---+------+------+------+-
     0  10     40     70    100

  w_span = 0.88,  d_uniq = 1.00,  s_pos = 0.94   PASS
```

**aDNA robustness: high.** The positional score measures read start diversity, not depth, and is unaffected by damage or differential preservation. It is the preferred filter for ancient DNA.

---

## Terminal ratio (`--min-terminal-ratio`)

A conserved internal domain attracts reads that align only to the middle of a reference protein, leaving the terminal regions uncovered. The terminal ratio compares mean coverage depth in the outermost 10% of the protein at each end against the interior:

$$\rho = \frac{\min(\bar{c}_{\mathrm{left}},\; \bar{c}_{\mathrm{right}})}{\bar{c}_{\mathrm{mid}}}$$

where the terminal zone width is $e = \mathrm{clamp}(\lfloor L/10 \rfloor,\; 1,\; \lfloor L/2 \rfloor)$ residues at each end. Using the **minimum** of the two terminal means catches one-sided domain hits: if reads cover only the N-terminal half, $\bar{c}_{\mathrm{right}} \approx 0$ so $\rho \approx 0$ regardless of left-end coverage.

The raw ratio is **normalised** by the theoretically expected ratio for a real gene given mean read alignment length $R$. Without this, short reads (15–50 aa) systematically under-cover terminal positions, making the raw ratio 0.5–0.7 even for authentic genes. After normalisation, $\rho \approx 1.0$ for real genes regardless of protein or read length, and $\rho \ll 1$ for any hit that leaves one or both ends uncovered.

```
  reference protein (100 aa)
  |<- 10aa ->|<-------------- middle (80 aa) -------------->|<- 10aa ->|

Case 1 — interior domain hit (conserved internal domain, ends uncovered):

  coverage
  10 |          ████████████████████████████████████████
   8 |          ████████████████████████████████████████
   6 |          ████████████████████████████████████████
   4 |          ████████████████████████████████████████
   2 |          ████████████████████████████████████████
     |---+------+-------------------------------+------+-
     0  10     20                              80     100

  left ~ 0   right ~ 0   c_mid ~ 8   rho_norm ~ 0.06   FAIL ✓

Case 2 — N-terminal domain hit (left end covered, right end bare):

  coverage
  10 | ████████████████████████
   8 | ████████████████████████
   6 | ████████████████████████
   4 | ████████████████████████
   2 | ████████████████████████
     |---+------+-------------------------------+------+-
     0  10     20                              80     100

  left ~ 8   right ~ 0   c_mid ~ 1   rho_norm ~ 0.0    FAIL ✓

Case 3 — C-terminal domain hit (right end covered, left end bare):

  coverage
  10 |                              ████████████████████████
   8 |                              ████████████████████████
   6 |                              ████████████████████████
   4 |                              ████████████████████████
   2 |                              ████████████████████████
     |---+------+-------------------------------+------+-
     0  10     20                              80     100

  left ~ 0   right ~ 8   c_mid ~ 1   rho_norm ~ 0.0    FAIL ✓

Case 4 — authentic gene (reads spread across full length):

  coverage
  10 | ██  █ ██ █  ██  █ ██ █  ██  █ ██ █  ██  █ ██ █  ██  █ ██
   8 | ██  █ ██ █  ██  █ ██ █  ██  █ ██ █  ██  █ ██ █  ██  █ ██
   6 | ██ ██ ██ ██ ██ ██ ██ ██ ██ ██ ██ ██ ██ ██ ██ ██ ██ ██ ██
     |---+------+-------------------------------+------+-
     0  10     20                              80     100

  left ~ 7   right ~ 7   c_mid ~ 9   rho_norm ~ 0.78   PASS ✓
```

**aDNA robustness: moderate.** The normalisation corrects for read-length geometry but cannot correct for **differential preservation**:

- AT-rich genomic regions degrade faster, so terminal codons may have fewer reads — not because the hit is spurious, but because that region survived poorly.
- Very short aDNA reads (30–60 bp) leave more reads entirely interior, depressing the normalised ratio even for real full-length genes.
- Adapter ligation artefacts create systematic biases at read termini.

As a result, `--auto-calibrate-spurious` can derive a terminal ratio threshold that rejects real ancient genes in highly degraded or AT-rich samples. See [recommendations below](#recommendations-for-adna).

---

## Auto-calibration (`--auto-calibrate-spurious`)

Instead of setting thresholds manually, `--auto-calibrate-spurious` derives them empirically from the data itself:

1. Collect all well-supported proteins (≥10 reads, ≥3 distinct alignment start positions).
2. Compute the positional score and normalised terminal ratio for each.
3. Set each threshold to the **5th percentile** of the observed distribution.
4. Apply a floor of **0.20** to the terminal ratio threshold (prevents collapse to near zero).

Because the calibration uses proteins from the same sample, it automatically adapts to sample-specific properties — fragment length distribution, sequencing depth, and database composition.

**Important:** `--auto-calibrate-spurious` calibrates **both** thresholds. If you explicitly pass `--min-terminal-ratio 0`, auto-calibration will **not** override it — the explicit value is preserved. This allows you to auto-calibrate the positional score only:

```bash
dart damage-annotate --emi hits.emi \
    --auto-calibrate-spurious \
    --min-terminal-ratio 0        # disables terminal filter; positional score still auto-calibrated
```

---

## Recommendations for aDNA

| Scenario | Recommendation |
|----------|----------------|
| General aDNA (moderate degradation) | `--auto-calibrate-spurious` — safe, adapts to your sample |
| Highly degraded (d_max > 30%) | `--auto-calibrate-spurious --min-terminal-ratio 0` — auto-calibrate positional score only |
| AT-rich community (e.g. many Firmicutes) | Same as above — AT-rich genomes degrade asymmetrically; terminal ratio is unreliable |
| Modern DNA or low damage | Both filters are reliable; `--auto-calibrate-spurious` or `--preset strict` work well |
| Uncertain | `--preset loose --auto-calibrate-spurious` — terminal ratio disabled, positional score auto-calibrated |

The positional score has no dependence on depth or preservation, making it inherently more robust for aDNA. When in doubt, rely on it alone.

---

## Presets

| Preset | min-reads | min-breadth | min-depth | auto-calibrate-spurious | min-terminal-ratio |
|--------|-----------|-------------|-----------|-------------------------|--------------------|
| `--preset loose` | 1 | 0 | 0 | no | 0 |
| `--preset strict` | 5 | 0.20 | 1.0 | yes | (auto-calibrated) |

---

## Filter comparison

| Filter | Detects | Spurious pattern | aDNA robustness |
|--------|---------|------------------|-----------------|
| `--min-positional-score` | Reads clustered at one spot | Short conserved motif hit | **High** — read start diversity, not depth |
| `--min-terminal-ratio` | Reads avoiding one or both ends | Interior conserved domain | **Moderate** — depth-based; vulnerable to differential preservation |

The two filters are complementary: the positional score catches any pileup at a single location; the terminal ratio catches hits that leave at least one end uncovered. For aDNA, the positional score alone is often sufficient.
