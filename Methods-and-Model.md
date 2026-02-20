# Methods and Model

### Damage model

Post-mortem deamination hydrolytically removes the amine group from cytosine, converting it to uracil (read as thymine) [Lindahl 1993]. This reaction preferentially affects single-stranded overhangs at fragment termini, producing a characteristic gradient of C→T substitutions at 5′ ends and, in double-stranded libraries, complementary G→A substitutions at 3′ ends [Briggs et al. 2007]. The rate follows exponential decay from the terminus:

$$\delta(p) = d_{\max} \cdot e^{-\lambda p}$$

$d_{\max}$ is the substitution rate at the outermost position, reflecting both the age of the sample and preservation conditions. $\lambda$ is the decay constant (typically 0.2–0.5 nats/position), controlling how deep into the read the damage signal extends. The characteristic half-life is $t_{1/2} = \ln(2) / \lambda$, roughly 1.4 to 3.5 positions. DART estimates both parameters from the data in Pass 1, fitting the observed T/(T+C) profile to this model via maximum likelihood. The optional `--refine-damage` flag reruns d_max estimation after EM converges, using a gamma-weighted MLE that weights each read by its EM-posterior ancient responsibility $\gamma^a_r$:

$$\hat{d}_{\max} = \frac{\displaystyle\sum_r \gamma^a_r \cdot k_r}{\displaystyle\sum_r \gamma^a_r \cdot \sum_{p \in r} e^{-\lambda d_p}}$$

where $k_r$ is the count of damage-consistent amino-acid substitutions observed in read $r$, and $\sum_{p \in r} e^{-\lambda d_p}$ sums the positional exponential weights over all susceptible AA positions in read $r$ at distance $d_p$ from the read terminus. This is the exact MLE under the per-position Bernoulli model $P(\text{hit at } p \mid \text{ancient}) = d_{\max} e^{-\lambda d_p}$. Reads with zero mismatches still contribute to the denominator, preventing upward bias. This produces a damage estimate anchored to reads the EM identifies as ancient, reducing bias from modern contamination.

Single-stranded library preparation (e.g. uracil-tolerant protocols, without UDG treatment) typically shows the full 5′ C→T gradient independently on both strands. Double-stranded protocols show a mirror-image pattern: 5′ C→T and 3′ G→A, though the exact profile depends on UDG treatment and ligation chemistry.

### Two-channel damage validation

Reference-free damage detection faces a fundamental ambiguity: elevated terminal T/(T+C) can result from either genuine C→T deamination **or** a high baseline T content in the organism's genome (compositional confounding). DART resolves this with two independent channels that respond differently to each cause.

**Channel A: nucleotide frequency enrichment**

Channel A measures the ratio of T to total pyrimidines at each terminal position $p$:

$$r_A(p) = \frac{T_p}{T_p + C_p}$$

Under the damage model, the expected value is:

$$\mathrm{E}[r_A(p)] = b_T + (1 - b_T) \cdot d_{\max} \cdot e^{-\lambda p}$$

where $b_T$ is the organism's genomic T/(T+C) baseline measured from read interiors. Channel A fires when the terminal profile is significantly elevated above $b_T$ with exponential shape (measured by a log-likelihood ratio test, $\Delta \text{LLR}_A$).

*Limitation:* An AT-rich organism will have a naturally high $b_T$, and any additional damage-driven enrichment sits on top of a noisy baseline. Channel A alone cannot distinguish the two.

**Channel B: stop codon conversion**

Channel B exploits the fact that only three sense codons contain a C that, when converted to T, produces a stop codon: CAA→TAA (Gln→ochre), CAG→TAG (Gln→amber), and CGA→TGA (Arg→opal). These are the **preimage** of the stop set under C→T substitution. The conversion rate at position $p$ is:

$$r_B(p) = \frac{\text{stops}_p}{\text{stops}_p + \text{preimage}_p}$$

where $\text{stops}_p$ counts in-frame stop codons observed at codon position $p$ from the terminus and $\text{preimage}_p$ counts the surviving CAA/CAG/CGA codons at that position. If C→T damage is present, $r_B$ will be elevated at terminal positions relative to interior positions (a positive $\Delta \text{LLR}_B$). Channel B is not elevated by genomic T-richness: a high-T genome has fewer C residues in CAA/CAG/CGA, but this equally depletes both numerator and denominator, leaving $r_B$ unchanged. It can, however, be affected by very low coverage of convertible codons, alternative genetic codes, or terminal sequencing artifacts, so Channel B reports a confidence flag (`channel_b_valid`) alongside the LLR.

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

**Terminal evidence ($BF_{\text{terminal}}$):** Derived from $p_{\text{read}}$ for all reads covering the protein. The Bayes factor converts the terminal nucleotide signal into a likelihood ratio relative to the sample-level prior, attenuated by a continuous sample-level detectability score $\delta \in [0,1]$:

$$\log BF_{\text{terminal}} = \delta \cdot \bigl(\text{logit}(p_{\text{read}}) - \text{logit}(\pi_0)\bigr)$$

$\delta$ (`damage_detectability`) is derived from the AGD damage index header: $\delta = 1$ when Channel B validates real damage, $\delta = 0$ when damage is flagged as a compositional artifact or Channel B is invalid, and intermediate values reflect partial confidence. This replaces the previous binary gate with proportional attenuation — samples near the detectability boundary receive downweighted rather than zeroed terminal evidence. In the per-read and per-protein output columns, the flag `informative` (or `damage_informative`) corresponds to $\delta > 0$.

**Site evidence ($BF_{\text{sites}}$):** Counts damage-consistent amino acid substitutions in the alignment (those caused by C→T: R→W, H→Y, Q→\*, S→L; and by G→A: E→K, D→N) and compares their rate to a modern baseline:

$$q_A = 0.30 \cdot d_{\max} \cdot w + q_{\text{modern}}, \qquad
w = \frac{1}{m}\sum_{u=1}^{m}\exp(-\lambda\,d_u)$$

$$\log BF_{\text{sites}}^{+} = k \cdot \log\frac{q_A}{q_{\text{modern}}}$$

where $k$ is the count of damage-consistent substitutions, $m$ is the number of susceptible opportunities, and $d_u$ is the read-end distance for opportunity $u$. The factor 0.30 converts nucleotide-level damage to an amino-acid-scale expected substitution rate. Unlike a fixed baseline, $q_{\text{modern}}$ is estimated empirically from low-$p_{\text{read}}$ reads using a Beta-Binomial posterior (default prior mean 0.005, then clamped to a safe range).

When Channel B validates sample-level damage, a tempered absence term is also applied:

$$\log BF_{\text{sites}}^{-} = w_0 (m-k)\log\frac{1-q_A}{1-q_{\text{modern}}}$$

and the final site contribution is $\log BF_{\text{sites}} = \text{clip}(\log BF_{\text{sites}}^{+} + \log BF_{\text{sites}}^{-}, [-\text{site\_cap}, +\text{site\_cap}])$.

**Identity evidence ($BF_{\text{identity}}$):** In the KapK benchmark, ancient proteins aligned at higher identity to reference databases than spurious matches (mean 93.3% vs 90.5%), likely because genuine ancient reads come from organisms closely related to sequenced reference genomes. The Bayes factor is:

$$\log BF_{\text{identity}} = 20 \times (\text{fident} - 0.90), \quad \text{capped at} \pm 5$$

calibrated so that a 93.3% identity alignment (mean ancient) contributes $+\log BF \approx +0.66$ nats relative to 90.5% (mean modern/spurious), and proteins below 90% identity are penalised.

Additive fusion in log-odds space assumes the three Bayes factors are conditionally independent given damage status. Terminal patterns, alignment column composition, and overall identity are driven by different physical processes, making this a reasonable working assumption, though residual correlations (e.g. from reference database biases) are possible.

### EM multi-mapping resolution

In complex metagenomes, short reads often align equally well to multiple reference proteins. DART uses Expectation-Maximisation (EM) [Dempster et al. 1977] to redistribute ambiguous reads based on reference abundance. Two variants are implemented: a plain EM and a damage-aware EM that jointly resolves multi-mapping and ancient/modern read classification.

#### Likelihood model

For read $i$ aligned to reference $j$, the unnormalised log-weight is:

$$\log \tilde{s}_{ij} = \log \phi_j - \tfrac{1}{2}\log L_j + \beta S_{ij}$$

where $\phi_j$ is the current reference abundance, $L_j$ is the protein length, $\beta$ is the inverse-temperature (`--em-lambda`, default 3.0), and $S_{ij}$ is the bit score. The length term $-\frac{1}{2}\log L_j$ corrects for the fact that longer proteins attract more fragment alignments by chance under Poisson fragmentation.

**E-step:** Responsibilities are computed via logsumexp for numerical stability. Let $\mathcal{R}_i$ be the set of references read $i$ aligns to:

$$\gamma_{ij} = \frac{\exp(\log \tilde{s}_{ij})}{\sum_{k \in \mathcal{R}_i} \exp(\log \tilde{s}_{ik})}$$

**MAP M-step:** Reference abundances are updated under a symmetric Dirichlet $(\alpha_0)$ prior. The MAP estimate is:

$$\phi_j \;\propto\; \max\!\left(\phi_{\min},\; (\alpha_0 - 1) + \sum_i \gamma_{ij}\right)$$

then renormalised to sum to 1. For $\alpha_0 = 1$ this is MLE; for $\alpha_0 > 1$ it shrinks toward uniform (default 1.001).

The observed log-likelihood is tracked for convergence and SQUAREM safeguarding:

$$\mathcal{L} = \sum_i \log \sum_{j \in \mathcal{R}_i} \exp(\log \tilde{s}_{ij})$$

#### Damage-aware E-step

When the EMI index contains per-read damage scores (embedded by `dart hits2emi --damage-index`), the damage-aware E-step is enabled automatically. Each alignment is treated as a mixture of ancient ($a$) and modern ($m$) hypotheses. The per-read damage probability $p_i$ from Pass 1 and per-alignment log-likelihoods $\ell^a_{ij}$, $\ell^m_{ij}$ from the damage index enter the E-step:

$$\log s^a_{ij} = \log \phi_j - \tfrac{1}{2}\log L_j + \beta S_{ij} + \log p_i + \ell^a_{ij}$$

$$\log s^m_{ij} = \log \phi_j - \tfrac{1}{2}\log L_j + \beta S_{ij} + \log(1 - p_i) + \ell^m_{ij}$$

The logsumexp denominator runs over all references and both components simultaneously:

$$Z_i = \log \sum_{k \in \mathcal{R}_i} \Bigl[\exp(s^a_{ik}) + \exp(s^m_{ik})\Bigr]$$

Responsibilities split into total and ancient fractions:

$$\gamma_{ij} = \gamma^a_{ij} + \gamma^m_{ij}, \qquad \gamma^a_{ij} = \exp(s^a_{ij} - Z_i)$$

The ancient fraction $\gamma^a_{ij}$ feeds into damage annotation downstream. The M-step uses the total $\gamma_{ij}$ unchanged.

#### SQUAREM acceleration

Standard EM converges at a linear rate governed by the fraction of missing information. SQUAREM [Varadhan & Roland 2008] converts two EM steps into a quadratically extrapolated update without additional likelihood evaluations.

**Algorithm** (one SQUAREM iteration starting from $\theta^0 = \phi^{(t)}$):

1. Two standard EM steps: $\theta^1 = M(E(\theta^0))$, $\theta^2 = M(E(\theta^1))$
2. Residuals: $r = \theta^1 - \theta^0$, $\quad v = (\theta^2 - \theta^1) - r$
3. Squared norms: $\|r\|^2 = \sum_j r_j^2$, $\;\|v\|^2 = \sum_j v_j^2$, $\;r \cdot v = \sum_j r_j v_j$
4. Step length (method 3, fixed):

$$\alpha = \sqrt{\|r\|^2 / \|v\|^2}$$

   (Methods 1 and 2 use $\alpha = -(r \cdot v)/\|v\|^2$ and $\alpha = -\|r\|^2/(r \cdot v)$ respectively.)
   Clamp: $\alpha \leftarrow \text{clamp}(\alpha, \alpha_{\min}, \alpha_{\max})$, with $\alpha_{\max}$ growing geometrically each successful step.

5. Extrapolate and project to simplex:

$$\theta^{\text{acc}} = \Pi_\Delta\!\left(\theta^0 + 2\alpha r + \alpha^2 v\right)$$

   (negative entries clamped to $\phi_{\min}$ before renormalising).

6. **Stabilisation step** (always applied): $\theta^{\text{stab}} = M(E(\theta^{\text{acc}}))$. This one extra EM step restores monotonicity and is the canonical form of SQUAREM for EM on the probability simplex.

7. **Monotonicity safeguard**: if the condition below holds, the accelerated step is rejected and the algorithm falls back to $\theta^2$ (the two-step EM point). If rejection occurred at the upper step bound, $\alpha_{\max}$ is shrunk adaptively toward its base value.

$$\mathcal{L}(\theta^{\text{stab}}) < \mathcal{L}_{\text{prev}} - \delta_{\text{obj}}$$

Each SQUAREM outer step requires 3–4 E+M evaluations but advances the solution by $O(\alpha^2)$, reducing iterations from $O(50)$ to $O(5\text{-}15)$ in typical metagenomes.

Convergence is declared when the relative change in log-likelihood between outer steps falls below `--em-tol` (default $10^{-6}$). Reads with final $\gamma_{ij} < \epsilon$ (`--em-min-prob`, default $10^{-6}$) are pruned.

#### Coverage-aware EM

Plain EM can inflate abundances for proteins that attract reads from unrelated organisms (homologous decoys) because such reads align sporadically across the protein rather than with the positionally coherent pattern expected from random fragmentation of a real gene. The coverage-aware EM (`--coverage-em`) adds an outer loop that penalises non-uniform positional coverage.

**Coverage statistics** (accumulated after each inner EM):

Each protein $j$ accumulates gamma-weighted read counts into $B$ positional bins $\{x_b\}$ (observed) and expected uniform counts $\{q_b\}$ (proportional to the fraction of the protein covered by each alignment).

Effective read count (inverse-Simpson):

$$n_{\text{eff},j} = \frac{\left(\sum_i \gamma_{ij}\right)^2}{\sum_i \gamma_{ij}^2}$$

KL divergence from uniformity (Jeffreys-smoothed):

$$D_j = \sum_{b=1}^{B} \hat{p}_b \log \frac{\hat{p}_b}{\hat{q}_b}, \qquad \hat{p}_b = \frac{x_b + \tfrac{1}{2B}}{\sum x_b + \tfrac{1}{2}}$$

Coverage deviance:

$$G_j = 2\, n_{\text{eff},j}\, D_j \;\sim\; \chi^2(B-1) \text{ under } H_0$$

**Coverage weight** (null-corrected Gaussian penalty):

$$w_j = \exp\!\left(-\frac{\tau \cdot g(n_{\text{eff},j}) \cdot \max(0,\; G_j - (B-1))}{2}\right)$$

where $g(n)$ is a linear gate from 0 to 1 over $[n_{\text{lo}}, n_{\text{hi}}]$ — proteins with fewer than $n_{\text{lo}}$ effective reads receive no penalty because the coverage signal is too noisy. Excess deviance above the $\chi^2$ null mean $(B-1)$ drives the penalty; proteins with genuinely uniform coverage (small $G_j$) get $w_j \approx 1$.

**Blended weight update** (geometric interpolation, outer step $t \to t+1$):

$$\log \tilde{\phi}_j^{(t+1)} = (1 - \eta)\,\log \phi_j^{(t)} + \eta\,\log(n_j \cdot w_j + \epsilon)$$

then renormalised. The blend speed $\eta = 0.5$ is fixed internally; $\eta = 1$ would apply full coverage reweighting immediately.

Outer convergence is declared when:

$$\max_j \frac{\left|\tilde{\phi}_j^{(t+1)} - \tilde{\phi}_j^{(t)}\right|}{\tilde{\phi}_j^{(t)}} < \delta_{\text{outer}}$$

After convergence, one final inner EM is run at the coverage-adjusted weights so the returned state is self-consistent.

#### Which mode to use

Three EM modes are available, composable in any combination:

| Mode | Flag | Cost | When to use |
|------|------|------|-------------|
| Plain EM + SQUAREM | (default) | ~5–15 inner iterations | Modern DNA; quick runs; abundance estimation without damage weighting |
| Damage-aware EM | automatic when EMI has damage scores | ~2× per iteration | **Recommended for aDNA** — enabled automatically when `hits2emi --damage-index` was used |
| Coverage-aware outer loop | `--coverage-em` | 3–5× total (outer × inner) | Complex databases with many paralogs or conserved domains; when false positives from homologous decoys are a concern |

**Why damage-aware EM matters for aDNA:** Without damage weighting, a multi-mapping read aligns equally well to two references and the EM splits its weight by abundance alone. When damage scores are present in the EMI, a read with strong 5′ C→T damage gets higher responsibility $\gamma^a_{ij}$ for the reference where its damage pattern is positionally consistent with the gene model. This systematically favours authentic ancient assignments over modern contaminants that happen to share a conserved region.

**Why coverage-aware EM matters for complex databases:** A spurious hit to a conserved catalytic domain attracts many reads to the same 20 aa pocket, producing a sharp pileup. Plain EM has no way to penalise this — it only sees total read counts, not their positional distribution. Coverage-aware EM down-weights the reference proportional to how non-uniform its pileup is, diverting those reads to references with more coherent coverage. The effect is largest in databases with many homologs (e.g. KEGG with thousands of enzyme families sharing active-site residues).

**Recommended defaults for aDNA metagenomics:**
```bash
dart damage-annotate --emi hits.emi \
    --coverage-em \
    --auto-prior-ancient \
    --auto-calibrate-spurious \
    --threads 8 -v
```

`--auto-calibrate-spurious` estimates the `--min-terminal-ratio` floor from the data; do not also pass `--min-terminal-ratio 0` as it overrides the calibration and disables the floor entirely.

Damage-aware EM is enabled automatically when the EMI contains damage scores (i.e. `hits2emi` was run with `--damage-index`).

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

Two optional filters (`--min-positional-score` and `--min-terminal-ratio`) reject proteins whose read coverage pattern is inconsistent with random fragmentation of a real gene. See [[Spurious-Hit-Filters]] for full documentation, mathematical definitions, diagrams, and aDNA recommendations.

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
