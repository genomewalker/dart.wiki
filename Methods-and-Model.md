# Methods and Model

### Damage model

Post-mortem deamination hydrolytically removes the amine group from cytosine, converting it to uracil (read as thymine) [Lindahl 1993]. This reaction preferentially affects single-stranded overhangs at fragment termini, producing a characteristic gradient of C→T substitutions at 5′ ends and, in double-stranded libraries, complementary G→A substitutions at 3′ ends [Briggs et al. 2007]. The rate follows exponential decay from the terminus:

$$\delta(p) = d_{\max} \cdot e^{-\lambda p}$$

$d_{\max}$ is the substitution rate at the outermost position, reflecting both the age of the sample and preservation conditions. $\lambda$ is the decay constant (typically 0.2–0.5 nats/position), controlling how deep into the read the damage signal extends. The characteristic half-life is $t_{1/2} = \ln(2) / \lambda$, roughly 1.4 to 3.5 positions. DART estimates both parameters from the data in Pass 1, fitting the observed T/(T+C) profile to this model via maximum likelihood.

Single-stranded library preparation (e.g. uracil-tolerant protocols, without UDG treatment) typically shows the full 5′ C→T gradient independently on both strands. Double-stranded protocols show a mirror-image pattern: 5′ C→T and 3′ G→A, though the exact profile depends on UDG treatment and ligation chemistry.

### Two-channel damage validation

Reference-free damage detection faces a fundamental ambiguity: elevated terminal T/(T+C) can result from either genuine C→T deamination **or** a high baseline T content in the organism's genome (compositional confounding). DART resolves this with two independent channels that respond differently to each cause.

**Channel A: nucleotide frequency enrichment**

Channel A measures the ratio of T to total pyrimidines at each terminal position $p$:

$$r_A(p) = \frac{T_p}{T_p + C_p}$$

Under the damage model, the expected value is:

$$\mathbb{E}[r_A(p)] = b_T + (1 - b_T) \cdot d_{\max} \cdot e^{-\lambda p}$$

where $b_T$ is the organism's genomic T/(T+C) baseline measured from read interiors. Channel A fires when the terminal profile is significantly elevated above $b_T$ with exponential shape (measured by a log-likelihood ratio test, $\Delta \text{LLR}_A$).

*Limitation:* An AT-rich organism will have a naturally high $b_T$, and any additional damage-driven enrichment sits on top of a noisy baseline. Channel A alone cannot distinguish the two.

**Channel B: stop codon conversion**

Channel B exploits the fact that only three sense codons contain a C that, when converted to T, produces a stop codon: CAA→TAA (Gln→ochre), CAG→TAG (Gln→amber), and CGA→TGA (Arg→opal). These are the **preimage** of the stop set under C→T substitution. The conversion rate at position $p$ is:

$$r_B(p) = \frac{\text{stops}_p}{\text{stops}_p + \text{preimage}_p}$$

where $\text{stops}_p$ counts in-frame stop codons observed at codon position $p$ from the terminus and $\text{preimage}_p$ counts the surviving CAA/CAG/CGA codons at that position. If C→T damage is present, $r_B$ will be elevated at terminal positions relative to interior positions (a positive $\Delta \text{LLR}_B$). Crucially, Channel B is not elevated by genomic T-richness: a high-T genome has fewer C residues in CAA/CAG/CGA, but this equally depletes both numerator and denominator, leaving $r_B$ unchanged. It can, however, be affected by very low coverage of convertible codons, alternative genetic codes, or terminal sequencing artifacts, so Channel B reports a confidence flag (`channel_b_valid`) alongside the LLR.

**Joint decision**

| Channel A | Channel B | Interpretation |
|-----------|-----------|----------------|
| Fires | Fires | Validated damage ($d_{\max}$ reported) |
| Fires | Flat or negative | Compositional artifact ($d_{\max} = 0$) |
| Silent | n/a | No detectable damage ($d_{\max} = 0$) |

This design substantially reduces false positives from AT-rich organisms (the most common failure mode of reference-free damage detection) while retaining sensitivity in validated samples.

### Per-read damage scoring

Each read receives an individual damage probability $p_{\text{read}}$ that quantifies the likelihood of observing its terminal nucleotide composition given the sample-wide damage model. This is computed as a log-likelihood ratio (LLR) summed over terminal positions:

$$\text{LLR} = \sum_{i \in \text{terminal}} \log \frac{P(B_i \mid \text{damage}, \delta(i))}{P(B_i \mid \text{no damage}, b_T)}$$

where $B_i$ is the observed base at position $i$, $P(B_i \mid \text{damage}) = (1 - \delta(i)) \cdot b_T + \delta(i)$ for T observations (a T could be original or damage-converted), and $P(B_i \mid \text{no damage}) = b_T$. The LLR is converted to a posterior via a Bayesian update starting from the sample-level prior $\pi_0$:

$$p_{\text{read}} = \gamma_B \cdot \sigma\!\left(\text{logit}(\pi_0) + \text{LLR}\right)$$

The modulation factor $\gamma_B \in \{0, 0.5, 1\}$ suppresses per-read scores for samples where Channel B validation failed (no real damage) or is inconclusive, preventing the score from conveying false confidence when the sample-level signal is absent.

### Bayesian damage score

After alignment, each detected protein accumulates evidence from all its covering reads. A Bayesian log-odds fusion combines three statistically independent evidence sources:

$$\text{logit}(P_{\text{posterior}}) = \text{logit}(\pi) + \log BF_{\text{terminal}} + \log BF_{\text{sites}} + \log BF_{\text{identity}}$$

**Terminal evidence ($BF_{\text{terminal}}$):** Derived from $p_{\text{read}}$ for all reads covering the protein. The Bayes factor converts the terminal nucleotide signal into a likelihood ratio relative to the sample-level prior:

$$\log BF_{\text{terminal}} = \text{logit}(p_{\text{read}}) - \text{logit}(\pi_0)$$

**Site evidence ($BF_{\text{sites}}$):** Counts damage-consistent amino acid substitutions in the alignment (those caused by C→T: R→W, H→Y, Q→\*, S→L; and by G→A: E→K, D→N) and compares their rate to a background mismatch rate $q_0$:

$$\log BF_{\text{sites}} = k \cdot \log\frac{0.5 \cdot 0.30 \cdot d_{\max} + q_0}{q_0}$$

where $k$ is the count of damage-consistent mismatches, $q_0 = 0.005$ is the baseline rate of such substitutions in modern proteins, and the factor 0.30 converts the nucleotide-level $d_{\max}$ to the amino acid level (only ~30% of C→T events in a codon are non-synonymous). This term is particularly valuable for GC-rich organisms where Channel A alone is weak.

**Identity evidence ($BF_{\text{identity}}$):** In the KapK benchmark, ancient proteins aligned at higher identity to reference databases than spurious matches (mean 93.3% vs 90.5%), likely because genuine ancient reads come from organisms closely related to sequenced reference genomes. The Bayes factor is:

$$\log BF_{\text{identity}} = 20 \times (\text{fident} - 0.90), \quad \text{capped at} \pm 5$$

calibrated so that a 93.3% identity alignment (mean ancient) contributes $+\log BF \approx +0.66$ nats relative to 90.5% (mean modern/spurious), and proteins below 90% identity are penalised.

Additive fusion in log-odds space assumes the three Bayes factors are conditionally independent given damage status. Terminal patterns, alignment column composition, and overall identity are driven by different physical processes, making this a reasonable working assumption, though residual correlations (e.g. from reference database biases) are possible.

### EM multi-mapping resolution

In complex metagenomes, short reads often align equally well to multiple reference proteins. DART uses Expectation-Maximisation (EM) [Dempster et al. 1977] to redistribute ambiguous reads based on reference abundance.

**E-step:** Compute soft assignments (responsibilities) for each read $i$ to reference $j$:

$$\gamma_{ij} = \frac{\phi_j \cdot L(i,j)}{\sum_{k \in \mathcal{R}_i} \phi_k \cdot L(i,k)}$$

The likelihood $L(i,j) = \exp(\beta \cdot S_{ij})$ is an exponential weighting of the alignment bit score $S_{ij}$ by inverse-temperature $\beta$ (default 1.0); larger $\beta$ sharpens assignment towards the best hit, smaller $\beta$ spreads weight more uniformly. The set $\mathcal{R}_i$ contains all references that read $i$ aligns to within the score window.

**M-step:** Update reference abundances with a Dirichlet prior $\alpha_0$ for regularisation:

$$\phi_j = \frac{\alpha_0 + \sum_i \gamma_{ij}}{J \cdot \alpha_0 + N}$$

where $J$ is the number of references and $N$ the total read count. The prior prevents zero-count collapse and smooths abundance estimates for low-coverage references.

Convergence is assessed by the relative change in log-likelihood between iterations; SQUAREM acceleration [Varadhan & Roland 2008] is applied to speed convergence. In practice, 5–15 iterations suffice. Reads with final responsibility $\gamma_{ij} < \epsilon$ (default $\epsilon = 10^{-6}$, `--em-min-prob`) are pruned, reducing memory and noise in downstream damage annotation.

### Frame scoring

DART evaluates all six reading frames for each read and selects the frame with the highest composite coding score. The score is a weighted product of signals:

| Signal | Weight | Description |
|--------|--------|-------------|
| Codon usage bias | 0.15 | Log-likelihood of codon frequencies vs null |
| Stop codon penalty | 0.28 | Multiplicative: 1.0 (no stops) → 0.2 (one stop) → 0.05 (multiple) |
| Dicodon/hexamer patterns | 0.13 | Adjacent codon pair frequencies |
| Amino acid composition | 0.10 | Global AA frequency match |
| GC3 content | 0.05 | GC at third codon position (coding bias indicator) |
| Damage-frame consistency | variable | Bonus when damage sites align with predicted frame |

The stop codon penalty is multiplicative (not additive) to prevent a single downstream stop from completely masking an otherwise well-supported long ORF. In damage-aware mode, each in-frame stop codon is weighted by $(1 - P_{\text{damage}}(p))$ where $P_{\text{damage}}(p) = d_{\max} \cdot e^{-\lambda p}$ at codon position $p$. A stop codon near the 5′ end of a highly damaged read contributes very little penalty; the model accepts it as likely a damage artefact rather than a true stop.

### Coverage quality filters

Two optional filters (`--min-positional-score` and `--min-terminal-ratio`) reject proteins whose read coverage pattern is inconsistent with random fragmentation of a real gene. Both default to 0 (off).

**Auto-calibration (`--auto-calibrate-spurious`)**

Instead of setting thresholds manually, `--auto-calibrate-spurious` derives them empirically from the data itself:

1. Collect all well-supported proteins (≥10 reads, ≥3 distinct alignment start positions).
2. Compute the positional score and normalised terminal ratio for each.
3. Set the threshold for each filter to the **5th percentile** of the observed distribution.
4. Apply a floor of **0.20** to the terminal ratio threshold (in normalised units, where 1.0 = expected for a real gene). This prevents the threshold from collapsing to near zero in samples where even spurious hits happen to have moderate terminal coverage.

Because the calibration uses proteins from the same sample, it automatically adapts to sample-specific properties — fragment length distribution, sequencing depth, and database composition — without requiring any manual tuning.

**Should you use `--auto-calibrate-spurious` with ancient DNA?**

`--auto-calibrate-spurious` calibrates **both** `--min-positional-score` and `--min-terminal-ratio` from the same 5th-percentile calculation.

The positional score calibration is **safe and recommended** for aDNA. It measures read start diversity, which is not affected by damage or differential preservation.

The terminal ratio calibration requires more care — the derived threshold may be too aggressive for highly degraded or AT-rich samples. See below.

**Positional score (`--min-positional-score`)**

When many reads align to a short conserved sequence motif rather than a full gene, they all pile up at the same position on the reference protein. The positional score detects this by measuring how spread out read start positions are:

$$s_{\mathrm{pos}} = \sqrt{d_{\mathrm{uniq}} \cdot w_{\mathrm{span}}}$$

$$d_{\mathrm{uniq}} = \frac{|\mathcal{S}|}{\min(n,\; L)} \qquad w_{\mathrm{span}} = \frac{p_{\max} - p_{\min} + 1}{L}$$

$|\mathcal{S}|$ is the number of distinct alignment start positions, $n$ is the read count, $L$ is the reference protein length in amino acids, and $p_{\max}, p_{\min}$ are the outermost and innermost observed start positions. $d_{\mathrm{uniq}}$ measures how many distinct start positions are used relative to the maximum possible. $w_{\mathrm{span}}$ measures how far apart the outermost starts are relative to the protein length. The geometric mean requires both to be simultaneously high.

```
              reference protein (100 aa)
              |------------------------------------------|

Spurious      ^^^^^^^^^^^
(motif hit)   reads pile up near one position
              w_span = 0.12,  d_uniq = 0.55
              s_pos = sqrt(0.12 * 0.55) = 0.26   FAIL

Authentic     ^   ^  ^    ^   ^    ^   ^   ^  ^    ^
(real gene)   reads start at many positions across protein
              w_span = 0.88,  d_uniq = 1.00
              s_pos = sqrt(0.88 * 1.00) = 0.94   PASS
```

**Terminal ratio (`--min-terminal-ratio`)**

A conserved internal domain attracts reads that align only to the middle of a reference, leaving the terminal regions uncovered. The terminal ratio compares mean coverage depth in the outermost 10% of the protein at each end against the interior:

$$\rho = \frac{\bar{c}_{\mathrm{term}}}{\bar{c}_{\mathrm{mid}}}$$

where the terminal zone width is $e = \mathrm{clamp}(\lfloor L/10 \rfloor,\; 1,\; \lfloor L/2 \rfloor)$ residues at each end. Rather than averaging both terminal zones, the formula uses the **minimum** of the left and right terminal means:

$$\rho = \frac{\min(\bar{c}_{\mathrm{left}},\; \bar{c}_{\mathrm{right}})}{\bar{c}_{\mathrm{mid}}}$$

This catches one-sided domain hits: if reads cover only the N-terminal half, $\bar{c}_{\mathrm{right}} \approx 0$ so $\rho \approx 0$ regardless of how well the left terminus is covered. For authentic full-length genes, $\bar{c}_{\mathrm{left}} \approx \bar{c}_{\mathrm{right}}$ so $\min \approx \text{average}$ and the behaviour is unchanged.

The raw ratio is **normalised** by the theoretically expected ratio for a real gene given the observed mean read alignment length $R$. Without this, short reads (15–50 aa) systematically under-cover terminal positions — a read can only reach position $p$ if it starts within $p$ residues of the terminus — making the raw ratio $0.5$–$0.7$ even for authentic genes. The normalisation is derived assuming symmetric coverage (left $\approx$ right), which holds for authentic genes and for the expected model by symmetry. After normalisation, $\rho \approx 1.0$ for real genes regardless of protein length or read length, and $\rho \ll 1$ for any hit (interior or one-sided domain) that leaves one or both ends uncovered.

```
     reference protein (100 aa)
     |<- edge ->|<-------------- middle -------------->|<- edge ->|

Case 1 — interior domain hit (reads avoid both ends):

  depth
   12 .                    ###                         .
   10 .                 ########                       .
    8 .               ############                     .
    6 .             ##################                 .
    4 .           ########################             .
    2 .  #       ############################   #      .
    0 +--+------+----------------------------+--+------+
       left ~ 0   right ~ 0    c_mid ~ 8    rho_norm ~ 0.06   FAIL ✓

  min(0, 0) = 0 → term_mean = 0. Correctly rejected.

Case 2 — N-terminal domain hit (reads only at left end):

  depth
   12 .######                                          .
   10 .##########                                      .
    8 .##############    #                             .
    6 .################## ##                           .
    4 .####################### ###                     .
    2 .########################### ####   #            .
    0 +--+------+----------------------------+--+------+
       left ~ 8   right ~ 0    c_mid ~ 1    rho_norm ~ 0.0   FAIL ✓

  min(8, 0) = 0 → term_mean = 0. Correctly rejected.

Case 3 — C-terminal domain hit (reads only at right end):

  depth
   12 .                                          ######.
   10 .                                      ##########.
    8 .                             #    ##############.
    6 .                           ####  ################.
    4 .                      ### ########################.
    2 .            #   ####  #############################.
    0 +--+------+----------------------------+--+------+
       left ~ 0   right ~ 8    c_mid ~ 1    rho_norm ~ 0.0   FAIL ✓

  min(0, 8) = 0 → term_mean = 0. Correctly rejected.

Case 4 — authentic gene (reads cover uniformly):

  depth
   12 .  #      #   #      ##    #       ##   #        .
   10 . ###  ## ###  ##  #####  ###  ##  ###  ##        .
    8 .###########################################      .
    6 .###########################################      .
    4 .###########################################      .
    0 +-------------------------------------------+----+
       left ~ 7   right ~ 7    c_mid ~ 9    rho_norm ~ 0.78   PASS ✓

  min(7, 7) ≈ average. Symmetric coverage → ratio unaffected by min.
```

**Key insight:** using `min(left_mean, right_mean)` the terminal ratio now catches all three spurious patterns — interior domain hits (Case 1), N-terminal domain hits (Case 2), and C-terminal domain hits (Case 3). For authentic full-length genes (Case 4), coverage is symmetric so min ≈ average and the normalised ratio remains ~1.

The two filters are still complementary for mixed patterns: the positional score additionally catches reads piled at any single location on the protein (e.g. a short conserved motif), while the terminal ratio catches any hit that leaves at least one end uncovered.

| Filter | Detects | Spurious pattern | aDNA robustness |
|--------|---------|------------------|-----------------|
| `--min-positional-score` | Reads clustered at one spot | Short conserved motif hit | **High** — measures read start diversity, not depth |
| `--min-terminal-ratio` | Reads avoiding both ends | Interior conserved domain | **Moderate** — depth-based; vulnerable to differential preservation |

**`--min-terminal-ratio` and ancient DNA**

The terminal ratio normalisation corrects for read-length geometry (the fact that short reads cannot reach the very ends of long proteins) but it cannot correct for **differential preservation**, which is the main confound in aDNA data:

- AT-rich genomic regions degrade faster than GC-rich regions, so terminal codons in AT-rich areas of a real gene may simply have fewer reads covering them — not because the gene is a spurious hit, but because that region of the genome survived poorly.
- Fragment length distributions in aDNA are skewed toward very short reads (30–60 bp). More reads than expected fall entirely within the interior of the alignment, leaving the normalised terminal ratio depressed even for real full-length genes.
- Adapter ligation and end-repair artefacts create systematic biases at read termini that affect which positions reads can start at.

The consequence is that the **calibrated terminal ratio threshold from `--auto-calibrate-spurious` can still reject real ancient genes** in highly degraded or AT-rich samples. The auto-derived threshold reflects the best available estimate from the data, but if preservation is non-uniform, the 5th percentile of well-supported proteins may already be biased low.

**Practical recommendations for aDNA:**

| Scenario | Recommendation |
|----------|---------------|
| General aDNA (moderate degradation) | `--auto-calibrate-spurious` — safe, the calibrated threshold adapts to your sample |
| Highly degraded (d_max > 30%) | Use `--auto-calibrate-spurious` for positional score only; set `--min-terminal-ratio 0` explicitly to disable it |
| AT-rich community (e.g. many Firmicutes) | Same as above — AT-rich genomes degrade asymmetrically; terminal ratio is unreliable |
| Modern DNA or low damage | Both filters are reliable; `--auto-calibrate-spurious` or `--preset strict` work well |

The `--preset strict` setting uses auto-calibrated values for both filters. If you are uncertain, use `--preset loose` (terminal ratio disabled) and rely on `--min-positional-score` alone as the spurious-hit filter. The positional score has no dependence on depth or preservation, making it inherently more robust for aDNA.

### Domain-specific models

| Domain | Source | CDS sequences | Description |
|--------|--------|---------------|-------------|
| gtdb | GTDB r220 | 405 M | Bacteria and archaea (default) |
| fungi | RefSeq | 6.8 M | Fungal eukaryotes |
| plant | RefSeq | 9.2 M | Land plants |
| protozoa | RefSeq | 1.2 M | Single-celled eukaryotes |
| invertebrate | RefSeq | 12.9 M | Invertebrate animals |
| vertebrate_mammalian | RefSeq | 12.9 M | Mammals |
| vertebrate_other | RefSeq | 21.3 M | Non-mammalian vertebrates |
| viral | RefSeq | 0.7 M | Viruses |

---

