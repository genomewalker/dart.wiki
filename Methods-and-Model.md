# Methods and Model

> Status as of 2026-10-25: checked line by line against DART release/v2.0.0 at the read-prior, null-floor and refine-damage fixes (libtaph pinned then as now to the same source); defaults and the chance-hit section re-checked against DART v2.0.1 (`82a84e4`, libtaph `933877c`), including the per-bin target-decoy FDR and the default null drop from abundance.

## Damage model

The terminal deamination model describes excess C→T observations at the 5′ end and the library-type-specific channel at the 3′ end. A per-end amplitude and decay constant give

$$\delta_e(p)=A_e\exp(-\lambda_e p).$$

Here $p$ is distance from that end in nucleotides. These parameters describe a fitted signal, not sample age. Amplitude, fraction of damaged reads and the confidence state are distinct quantities.

For a terminal pyrimidine fraction with interior baseline $b_e$, the expected observed ratio is

$$q_e(p)=b_e+(1-b_e)A_e\exp(-\lambda_e p).$$

DART obtains the reference-free library profile from libtaph. `predict --library-profile FILE` reads fqdup's binary TDM1 summary and applies its fields to the profile used for prediction and the AGD header. `--allow-self-profile` explicitly permits fitting the prediction input, or `--profile-input`. A supplied sidecar still applies when `--no-aggregate` skips the profiling pass. `--no-damage` disables damage detection and does not require a profile.

The optional `damage-annotate --refine-damage` performs this weighted ratio update of its annotation-level damage amplitude:

$$\widehat d_{\max}=
\operatorname{clip}_{[0,1]}
\frac{\sum_r w_r k_r-q_M\sum_r w_r m_r}{0.30\sum_r w_r\sum_{u\in r}\exp(-\lambda d_u)}.$$

$k_r$ counts damage-consistent amino-acid substitutions, $m_r$ the susceptible opportunities, and the inner sum their decay. It matches the gamma-weighted expected and observed hits under the site scorer's model $q(u)=q_M+0.30\,d_{\max}e^{-\lambda d_u}$, so the estimate is on the scorer's scale. All three sums run over the same reads: every read with opportunities, reads without a mismatch contributing $k=0$. The weight is `gamma_ancient` when that evidence is active, otherwise total `gamma`. The update runs only with EM on. Insufficient weighted evidence leaves the previous amplitude unchanged. This is a moment estimator, not the exact Bernoulli MLE (which has no closed form here). The amino-acid-observable rate it measures need not equal the terminal nucleotide rate of the profile. It does not rewrite the original fqdup sidecar.

Implementation: `src/main.cpp`, `include/dart/theta_d_coordinator.hpp`, `src/cli/cmd_damage_annotate.cpp`; libtaph `profile_reads` and terminal-decay fitting.

## Two-channel damage validation

Terminal composition and stop-codon conversion provide complementary checks. They are not guaranteed independent measurements.

### Channel A: terminal nucleotide enrichment

At the 5′ end the observed ratio is

$$r_A(p)=\frac{T_p}{T_p+C_p}.$$

The fitted background-plus-decay model above separates a terminal excess from the interior baseline. A high raw T fraction alone does not establish deamination. The 3′ channel is G→A for double-stranded libraries and C→T for single-stranded libraries.

### Channel B: stop-codon conversion

A C→T substitution can convert CAA→TAA, CAG→TAG or CGA→TGA. The corresponding observed rate is

$$r_B(p)=\frac{\mathrm{stop}_p}{\mathrm{stop}_p+\mathrm{preimage}_p},$$

where the preimage comprises the convertible sense codons. libtaph compares terminal patterns with an interior baseline and records conversion evidence and validity flags. Low convertible-codon coverage can make the check uninformative; sequence composition and technical artifacts still require controls.

### Joint interpretation

A terminal enrichment accompanied by compatible conversion evidence supports deamination. Conflicting or insufficient evidence can produce artifact or abstain states. The live libtaph gate also uses strand/shape, co-occurrence and codon-control evidence; its `pi.state` is not determined by a two-row “both channels fired” rule.

The profile carries `damage_validated`, `damage_artifact`, `channel_b_valid` and the confidence state separately. DART's annotation detectability function returns zero for nonpositive amplitude or artifact flags, attenuates a positive but Channel-B-invalid signal, and combines shift, decay evidence and amplitude when validation succeeds. Thus an invalid Channel B is not universally equivalent to zeroing every downstream score.

Implementation: pinned libtaph `damage_estimation_finalize_decay.cpp` and `read_ancient_llr.cpp`; DART `include/dart/bayesian_damage_score.hpp`.

## Per-read damage scoring

Prediction builds terminal observations from the read itself. At the 5′ end C/T are eligible observations; the 3′ end uses G/A for ds and C/T for ss. The current DART adapter skips position zero at the 3′ end to match the fitting domain.

For an eligible site with damage-allele indicator $x_p$, libtaph accumulates

$$\ell_e=\sum_p\left[
x_p\log\frac{q_{a,e}(p)}{q_{m,e}}+
(1-x_p)\log\frac{1-q_{a,e}(p)}{1-q_{m,e}}
\right],$$

with $q_{m,e}=b_e$ and $q_{a,e}(p)=b_e+(1-b_e)A\exp(-\lambda_e p)$, clamped away from zero and one. Each end uses its own fitted shape when available. The ranking amplitude uses the library's fitted end/co-occurrence amplitudes; its fallback scale is not a reported prevalence.

The combined score is $\ell=\ell_{5'}+\rho\ell_{3'}$, with $\rho=1$ for ds and $\rho=0.5$ for ss in the current kernel. The ss factor is an approximation for dependent ends, not a joint two-end model.

For a DETECTED library with prior $\pi$, libtaph supplies

$$p_{\mathrm{read}}=\sigma(\ell+\operatorname{logit}\pi).$$

When that posterior is withheld, DART stores $\sigma(\ell)$ as a finite ranking score. That fallback must not be read as a calibrated ancient-read probability. The AGD stores a quantized per-read value; annotation later uses the library state to interpret it. There is no current multiplicative `gamma_B` rule.

Implementation: `include/dart/libtaph_damage.hpp`, `src/damage_index_writer.cpp`; pinned libtaph `read_ancient_llr.hpp` and `read_ancient_llr.cpp`.

## Bayesian damage score after alignment

This score is computed per reported read/alignment, not directly as a protein authentication posterior:

$$\operatorname{logit}P=
\operatorname{logit}\pi+
\log BF_{\mathrm{terminal}}+
\log BF_{\mathrm{sites}}+
\log BF_{\mathrm{identity}}.$$

The read prior $\pi$ is the library's own $\pi$ (libtaph `pi.point`) when the library's $\pi$ is DETECTED, and 0.10 otherwise; `--prior-ancient` or `--auto-prior-ancient` replace it. The additive model does not make its evidence terms independent by construction.

### Terminal evidence

$$\log BF_{\mathrm{terminal}}=
D\left(\operatorname{logit}p_{\mathrm{read}}-\operatorname{logit}\pi_0\right).$$

$D$ is the library detectability score. The implementation uses this term only when $D>0$ and $p_{\mathrm{read}}>0.01$. $p_{\mathrm{read}}$ is libtaph's per-read posterior: $\sigma(\ell+\operatorname{logit}\pi_{\mathrm{lib}})$ when the library's $\pi$ is DETECTED, the prior-free $\sigma(\ell)$ otherwise. $\pi_0$ is exactly that prior ($\pi_{\mathrm{lib}}$, else 0.5), so the term is $D\,\ell$, the read's own damage log-likelihood ratio scaled by detectability, and the prior enters the posterior once, through $\operatorname{logit}\pi$.

### Substitution-site evidence

For $m$ susceptible opportunities and $k$ damage-consistent substitutions, define the mean decay weight $\bar w=m^{-1}\sum_u\exp(-\lambda d_u)$. In the active amplitude branch,

$$q_A=\operatorname{clip}\left(q_M+0.30\,d_{\max}\bar w\right)\quad\text{if }0.30\,d_{\max}>q_M,\ \text{else } q_A=q_M.$$

The decay weight of a position is $\max(e^{-\lambda d_5},e^{-\lambda d_3})$, taken from the end that matches the substitution's susceptibility class. When the decay is missing, $\bar w=0.12$.

The positive contribution is $k\log(q_A/q_M)$. If Channel B is valid, absence evidence contributes

$$w_0(m-k)\log\frac{1-q_A}{1-q_M}.$$

The sum is capped at $\pm s_c$, with defaults $w_0=0.30$ and $s_c=3.0$. Site evidence requires enough susceptible positions. The code also defines a missing-decay fallback and a stored position-weighted-hit fallback when the amplitude branch is unavailable. The modern baseline $q_M$ is the posterior mean of a Beta(1, 199) prior updated with pooled $(k, m)$ from two sets of reads, clamped to $[10^{-4}, 0.02]$: reads with a mismatch whose `p_read` is at or below the library's 20% quantile (the cut clamped to 0.02-0.35, widened to the 35% quantile if empty), and reads whose best hit has no mismatch. The zero-mismatch reads are taken only if EM kept them and they are not EM-ambiguous; the `null_p` chance flag does not remove them (it would move $q_M$ and every other read's posterior). It is estimated per run.

### Identity evidence

$$\log BF_{\mathrm{identity}}=
\operatorname{clip}_{[-5,5]}\left(20(\mathrm{fident}-0.90)\right).$$

It is always on. This is a scoring assumption, not a general relationship between sequence identity and ancient origin.

`is_damaged` uses a fixed cut-off of 0.7. Ancient/modern read-class thresholds are 0.60/0.25. When library damage is uninformative, `is_damaged` is `.` even if a numeric score is emitted.

Implementation: `include/dart/bayesian_damage_score.hpp` and `src/cli/cmd_damage_annotate.cpp`.

## EM multi-mapping resolution

### Objective: a genuine EM on a surrogate, not a likelihood

Read assignment runs EM, with SQUAREM acceleration, on a surrogate mixture objective. Each plain E/M step is the exact EM (minorise-maximise) step for that objective and does not decrease it. The objective is not a normalised likelihood: its real-reference terms are tempered bit-score weights, $2^{S}/\sqrt L$, not densities over $S$. So the responsibilities $\gamma$, and above all the null responsibility $\gamma_{\mathrm{null}}$, are relative assignment weights, not calibrated probabilities. They become close to a normalised two-class mixture only with `--em-calib-model`, which replaces the real term with a fitted true-hit density. That is why the uncalibrated null rejects reads by the separate chance probability `null_p`, below, and not by $\gamma_{\mathrm{null}}$.

The objective is

$$F(\phi)=\sum_i\log\Big[\sum_{j\in\mathcal R_i}\phi_j e^{c_{ij}}+\phi_{\mathrm{null}}e^{\ell_i}\Big],$$

with $c_{ij}$ and $\ell_i$ defined below. The uncalibrated real-reference score has abundance $\phi_j$, reference length $L_j$, bit score $S_{ij}$ and bit-to-natural-log factor $\beta$:

$$b_{ij}=\log\phi_j-\tfrac12\log L_j+\beta S_{ij}.$$

so $c_{ij}=b_{ij}-\log\phi_j$. The CLI sets $\beta=\ln2$ (fixed, not estimated), forces the $-\tfrac12\log L_j$ length term on, and sets maximum iterations 100 and convergence tolerance $10^{-4}$. These override internal struct defaults. Per-query score normalisation is off when a null model is used.

A calibration model replaces the raw-bit real term with $T\log f_{\mathrm{true}}(S\mid L)$. A null model adds a competing spurious-hit column whose score is

$$\ell_i=\lambda_{\mathrm{null}}\max_{j}\log\mathrm{Gumbel}\big(\beta S_{ij}\mid \mu_b,\beta_b\big),\qquad b=\mathrm{bin}(L^{\mathrm{aln}}_{ij}),\ \lambda_{\mathrm{null}}=1:$$

the best null log-density over the read's alignments, not the density at the best hit. The Gumbel is fitted per aligned-length bin (edges 4, 7, 10, 13, 17, 25; shorter alignments fall in the first bin) by the method of moments ($\beta_b=\sqrt6\,s/\pi$, $\mu_b=\bar x-0.5772\,\beta_b$, sample variance with $n-1$) to the best decoy bit score per decoy query. A bin with fewer than 200 decoy queries uses the fit pooled over all bins. The decoys are the reversed proteins of every N-th read (`predict --decoy-every N`), searched with the real search's options (`hits2emi --decoy-hits`, sidecar `<emi>.null`, raw bit scale, multiplied by $\beta$ at load). Reversal keeps length and composition, which the chance-score distribution depends on. With neither loaded, EM requires explicit `--no-null`.

For real scores $b_{ij}$, the reference-only normalization is

$$\gamma_{ij}=\frac{\exp b_{ij}}{\sum_{k\in\mathcal R_i}\exp b_{ik}},$$

with the null score included in the denominator when enabled.

The M-step uses

$$\phi_j\propto\max\left(\phi_{\min},\alpha_0-1+\sum_i\gamma_{ij}\right),$$

followed by normalization including the null coordinate when present. Current defaults are $\alpha_0=1$ and $\phi_{\min}=10^{-10}$. The null coordinate has its own Dirichlet parameter $\alpha_{\mathrm{null}}=2$, so its update is $\phi_{\mathrm{null}}\propto\max(\phi_{\min},\,1+\sum_i\gamma_{i,\mathrm{null}})$ and the null weight cannot collapse to zero; it starts at 0.096. The iteration therefore maximises $F+(\alpha_{\mathrm{null}}-1)\log\phi_{\mathrm{null}}$, a MAP objective in the null coordinate only, and the SQUAREM safeguard and stopping rule use that objective. The compact implementation reduces fixed read lanes in deterministic order.

### Chance-hit rule and outputs after the EM

With an uncalibrated null, each best hit gets `null_p`, the chance that a decoy query gets a best hit in the same aligned-length bin scoring at least as high: $w_b\,(1-\exp(-e^{-z}))$ with $z=(S-\mu_b)/\beta_b$ and $w_b$ the share of submitted decoys whose best hit fell in bin $b$. By default reject bit `1` comes from a per-bin target-decoy FDR: with $Q$ queries searched, $Q\cdot$`null_p` is the expected number of chance best hits at or above score $S$ in the bin; dividing by the reads in the bin at or above $S$ and taking the running minimum from below gives the read's q-value `null_q`, and a read with $q>$ `--null-fdr` (0.05) is flagged. `--null-p-max P` instead flags `null_p > P`. Either rule flags the read (ambiguous for authentication) but does not change `em_keep` or the EM. By default a flagged read is then left out of protein and gene abundance; `--keep-null-flagged` keeps it. See [[Spurious-Hit-Filters]]. With `--em-calib-model`, the call is on the log-likelihood ratio instead: reject at LLR ≤ −5, abstain below 0.5. With damage mapping off and a DETECTED library, `gamma_ancient` is computed after the EM as $\gamma\cdot p_{\mathrm{read}}$ against the fixed weights. `--em-checkpoint`/`--resume` restart from a saved fixed point.

### Damage-aware E-step and the mapping flag

`--em-use-damage-mapping` is opt-in; a damage field in EMI does not enable that CLI option automatically. The configured alignment-likelihood mixture has weights

$$s^a_{ij}=b_{ij}+\log p_i+\ell^a_{ij},\qquad
s^m_{ij}=b_{ij}+\log(1-p_i)+\ell^m_{ij}.$$

Normalization across references and both components gives $\gamma_{ij}=\gamma^a_{ij}+\gamma^m_{ij}$. If a damage factor is constant across candidates for a read, it cannot discriminate their reference assignments. The CLI checks within-read damage variation when alignment likelihood columns are unavailable.

The option controls the joint damage E-step's mixture handling and ancient responsibilities. Read assignment, ancient responsibility and downstream protein authentication are distinct outputs; interpret each using its documented evidence and library-state gates.

Implementation: `src/cli/cmd_damage_annotate.cpp`, `src/em_reassign.cpp` and `include/dart/em_reassign.hpp`. `src/em_index.cpp` contains an older indexed solver but is not the solver called by this CLI path.

### SQUAREM acceleration

SQUAREM remains inside both `compact_em_map` and `tape_em_core`. Extracting or replacing the older `squarem_em` entry point did not remove acceleration.

Let $M$ denote an E/M update. After plain-EM warm-up, form

$$\theta_1=M(\theta_0),\quad\theta_2=M(\theta_1),\quad
r=\theta_1-\theta_0,\quad v=\theta_2-2\theta_1+\theta_0.$$

The default method uses $\alpha=\sqrt{\lVert r\rVert^2/\lVert v\rVert^2}$ within adaptive bounds, then extrapolates

$$\theta_{\mathrm{acc}}=
\Pi_\Delta(\theta_0+2\alpha r+\alpha^2v).$$

The step-length bounds start at [1, 1], so the first accelerated step is exactly $\theta_2$; the upper bound grows fourfold whenever $\alpha$ reaches it. An E/M stabilization step and an objective evaluation follow. The implementation falls back to $\theta_2$ when the objective drops by more than 1.0 nat; it does not use the original page's $\theta_1$ fallback. Accelerated steps can therefore lower $F$ by up to 1 nat, so the accelerated sequence is not strictly monotone even though each plain EM step is.

Warm-up defaults to four iterations. The run stops when at least 8 iterations are done, the relative objective change is $\le 10^{-4}$ and $\lVert\Delta\phi_{\mathrm{real}}\rVert_2\le 0.01$ ($\sqrt{\text{tol}}$; the null coordinate is excluded); otherwise at 100 iterations. No fixed iteration-count speedup is guaranteed.

Implementation: `src/em_reassign.cpp` and `include/dart/em_reassign.hpp`.

### Available CLI configurations

| Configuration | Current behavior |
|---|---|
| Default mapping flag off | Does not opt into the joint damage E-step |
| `--em-use-damage-mapping` | Enables joint damage-mixture handling and ancient responsibilities when suitable evidence is available |
| `--em-null-model` | Adds the empirical null component |
| `--em-calib-model` | Uses calibrated true/null score densities |
| Tape configuration: no `--em-calib-model`, no `--em-use-damage-mapping`, with or without a null | `O_DIRECT` input tape and `tape_em_core` (the null column scored from one per-read density) |
| Other supported EM configurations | `compact_em_map` |
| `--em-streaming` | Rejected by the parser |
| `--coverage-em` | Rejected before solving |

The coverage-aware outer-loop functions still exist in `src/coverage_em.cpp`, where they call the older `squarem_em`, but the CLI refuses this configuration. Coverage quality filters below remain available.

## Frame scoring

Prediction evaluates six strand/frame hypotheses and can emit multiple ORF fragments. It does not use the old table of fixed codon, stop, hexamer, amino-acid-composition and GC3 percentage weights.

The codon scorer marginalizes over possible ancestral codons:

$$P(c_{\mathrm{observed}}\mid H)=
\sum_{c_{\mathrm{ancestor}}}P(c_{\mathrm{ancestor}}\mid H)
P(c_{\mathrm{observed}}\mid c_{\mathrm{ancestor}},\delta).$$

Damage parameters come from the library profile. The coding score uses codon/hexamer evidence; the rank also includes contrast against a wrong-frame null. Current stop handling uses a mixture cost,

$$C_{\mathrm{stop}}=-\log\left[p_{\mathrm{stop}}e^{-0.15}+
(1-p_{\mathrm{stop}})e^{-3.0}\right],$$

rather than the old multiplicative penalty table. Stop probabilities combine profile and per-read evidence with the implementation's floor and cap. Rescued codons contribute ancestral coding evidence, and masked search proteins can cross a rescued stop while observed proteins retain their observed form.

For an ORF, the implementation combines average coding evidence, a $\log(\mathrm{length}+1)$ bonus and stop-related costs. `rank_score` includes the contrastive bonus; it drives ordering and the GFF coding-score transformation. It is not the protein's ancient probability.

Adaptive selection is on by default. It retains strand alternatives, admits additional close-scoring frames and can fall back to all frames on low-complexity input. `--no-adaptive` requests best available ORFs across all six frames. Output products distinguish observed, corrected and masked sequences.

Implementation: `src/frame_selector.cpp`, `include/dart/unified_codon_scorer.hpp`, `include/dart/wrong_frame_null.hpp` and `src/main.cpp`.

## Coverage quality filters

These are filters on reference support, not the rejected coverage-aware EM outer loop.

The positional score is

$$s_{\mathrm{pos}}=\sqrt{d_{\mathrm{start}}\,w_{\mathrm{span}}},$$

where the accumulators measure distinct starts or start pairs and their span relative to reference length.

The terminal ratio compares the smaller mean coverage at either protein end with the middle, with an expected read-length geometry correction. An internal-domain match can lower it, but so can incomplete sampling; neither score proves authenticity.

`--min-positional-score` and `--min-terminal-ratio` default to zero. `--auto-calibrate-spurious` uses references with at least 10 reads and three distinct starts, and needs at least 100 qualifying references. It raises thresholds from the sorted fifth-percentile index, with a terminal floor of 0.20; an explicitly supplied terminal ratio is preserved. See [[Spurious-Hit-Filters]].

Implementation: coverage accumulators and calibration in `src/cli/cmd_damage_annotate.cpp`.

## Protein authentication

The primary call uses eligible integer read counts, not gamma-weighted damage probabilities. For damaged count $k$ (reads with `p_read > 0.5`), eligible count $n$, library damaged-read rate $\pi$ and modern background $\epsilon_0$,

$$\log LR=k\log(\pi/\epsilon_0)+(n-k)\log((1-\pi)/(1-\epsilon_0)).$$

Defaults are $\epsilon_0=0.02$, alpha=0.05 and a strict damaged-read test `p_read > 0.5`. The call is the binomial tail test against $\epsilon_0$ combined with a coverage requirement (enough reads for 80% power); the log-LR is reported but does not decide the call. $\pi$ and $\epsilon_0$ are nominal rates: the observed rate of `p_read > 0.5` among truly ancient reads is $\pi$ times the classifier's sensitivity plus its false positives, so the test is calibrated only as far as that classifier is. When the test does not reject $\epsilon_0$, `auth_binom_call` says `modern`; read that as "not shown to be ancient", not as evidence of modern origin. Read scores, `protein_auth_tier`, filtering and `auth_binom_call` must be interpreted together. The secondary `p_protein_damaged` and its heuristic band are separate from this test.

Implementation: `src/cli/cmd_damage_annotate.cpp`. Field meanings are in [[Interpreting Results]].

## Domain-specific models

| CLI name | Model use |
|---|---|
| `meta` | Mixed-community prediction default |
| `gtdb` | Bacterial/archaeal coding tables; standalone profile default |
| `fungi` | Fungal coding tables |
| `plant` | Plant coding tables |
| `protozoa` | Protozoan coding tables |
| `invertebrate` | Invertebrate coding tables |
| `mammal` | Mammalian coding tables |
| `vertebrate` | Other vertebrate coding tables |
| `viral` | Viral coding tables |

These are accepted model selectors, not inferred sample taxonomy. The old `vertebrate_mammalian` and `vertebrate_other` labels are not the documented CLI spellings.

Implementation: `src/cli/args.cpp`, `src/cli/args.hpp` and `src/main.cpp`.
