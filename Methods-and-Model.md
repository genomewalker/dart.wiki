# Methods and Model

This page documents the model behind AGP's three stages:

1. Pass 1: sample-level damage estimation (`sample-damage`)
2. Pass 2: damage-aware translation (`predict`)
3. Pass 3: Bayesian damage scoring (`damage-annotate`)

## 1) Damage process model

Ancient DNA damage is dominated by C->T (and complementary G->A) deamination near fragment termini. AGP models terminal damage as an exponential decay from read ends:

`delta(p) = d_max * exp(-lambda * p)`

- `d_max`: maximum terminal damage rate
- `lambda`: decay constant controlling how quickly damage falls toward the interior
- `p`: position from read terminus

## 2) Two-channel sample validation

Reference-free terminal enrichment alone is confounded by sequence composition (for example AT-rich organisms). AGP therefore requires agreement between two independent channels.

### Channel A: terminal nucleotide enrichment

At each terminal position:

`r_A(p) = T_p / (T_p + C_p)`

Channel A detects exponential terminal enrichment above interior baseline.

### Channel B: stop-codon conversion enrichment

Channel B tracks codons one mutation away from stop codons:
- CAA -> TAA
- CAG -> TAG
- CGA -> TGA

Rate:

`r_B(p) = stops_p / (stops_p + preimage_p)`

Real deamination increases terminal stop-conversion rate relative to interior positions.

### Joint decision rule

| Channel A | Channel B | Decision |
|-----------|-----------|----------|
| fires | fires | validated damage (`d_max > 0`) |
| fires | flat/negative | compositional artifact (`d_max = 0`) |
| silent | n/a | no detectable damage (`d_max = 0`) |

This prevents false positives in compositionally biased samples.

## 3) Per-read posterior (`p_read`)

Each read receives a posterior probability of damage based on terminal evidence and the sample prior:

`LLR = sum_i log(P(B_i | damage) / P(B_i | no_damage))`

`p_read = gamma_B * sigmoid(logit(pi_0) + LLR)`

- `pi_0`: sample-level damage prior
- `gamma_B`: Channel-B reliability gate (`0`, `0.5`, or `1`)

When Channel B fails, per-read confidence is suppressed.

## 4) Bayesian fusion in `damage-annotate`

Protein-level posterior combines independent evidence in log-odds space:

`logit(P_posterior) = logit(pi) + log BF_terminal + log BF_sites + log BF_identity`

Evidence terms:
- `BF_terminal`: aggregated read-level terminal signal (`p_read`)
- `BF_sites`: damage-consistent amino acid substitutions (for example R->W, H->Y, Q->*, E->K, D->N, R->K)
- `BF_identity`: alignment identity evidence (high identity mildly increases evidence)

## 5) EM for multi-mapping reads

Reads that map to multiple proteins are reassigned with Expectation-Maximisation.

E-step:

`gamma_ij = (phi_j * L(i,j)) / sum_k(phi_k * L(i,k))`

M-step:

`phi_j = (alpha_0 + sum_i gamma_ij) / (J * alpha_0 + N)`

Convergence is typically reached in 5-15 iterations.

## 6) Damage-aware frame selection

`predict` scores all six frames. Stop codons near termini are down-weighted when the damage model predicts high C->T probability at that position. This allows AGP to recover reads where naive translation would truncate the ORF.

If requested, damage-like stops are masked as `X` in `--fasta-aa-masked` for more robust MMseqs2 matching.

## 7) Optional spurious-hit filters

`damage-annotate` can filter proteins with suspicious coverage geometry:
- `--min-positional-score`: rejects pileups at one conserved motif position
- `--min-terminal-ratio`: rejects alignments that avoid both termini

`--auto-calibrate-spurious` derives conservative thresholds from high-support proteins in the sample.

## Related pages

- [[Quick Start Tutorial]]
- [[Command Reference]]
- [[Benchmarks]]
