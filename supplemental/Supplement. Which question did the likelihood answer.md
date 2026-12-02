# Supplement to “Which Question Did the Likelihood Ratio Answer? Stating the Scope of a DNA Report”

Monte Miller, PhD  
Forensic DNA Experts LLC

## S1. Scope and conventions

This Supplement provides the inputs and calculations for the article’s constructed examples, the source registers and coding supporting its documentary findings, and the proposed scope-review materials. Established methods are cited; calculation details are supplied where needed to reproduce the reported numerical examples.

| Material | Location |
|---|---|
| Constructed models, inputs, calculations and numerical results | §S2 |
| Conditions for relation (2), genotype weights and observation reduction | §S3 |
| Reporting instruments and public laboratory materials | §S4 |
| *Johnston* source conventions and claim-to-record links | §S5 |
| Computational availability | §S6 |
| Scope-review form, completion guidance, worked situations and model wording | §S7 |
| Selected public-record corpus | §S8 |
| Supplementary references | §S9 |

The examples use hypothetical inputs and do not reconstruct any stain in *Johnston*. Values are rounded unless marked exact. Continuous-model integrations are numerical. The component methods are established results cited where used; Buckleton et al. (2016) provides a general reference.

### S1.1 Persons and comparisons

V is the complainant and the compared person in the household comparisons, not a victim assumed to contribute under both propositions. Mo is assumed present under both propositions throughout; D is also assumed present under both propositions except in Joint. The reference genotypes of the assumed contributors are conditioned on.

At masked loci, Mo has genotype $(1,4)$, D has $(2,3)$ and V has $(1,2)$. V is Mo’s child by a man unrelated to Mo and D. C is an untyped child of Mo and D; the article’s $\mathrm{C}_1$ and $\mathrm{C}_2$ are not distinguished in the construction.

HB is an untyped child of Mo by a second man, distinct from V’s father and unrelated to him and to every typed person. HB is V’s maternal half-sibling. $\mathrm{HS}_{\mathrm V}$ is an untyped half-sibling of V specified through that relationship alone. HB’s genotype distribution is derived through Mo’s reference; $\mathrm{HS}_{\mathrm V}$’s is derived through V’s genotype and the relationship alone.

On the separate two-person stain, A has genotype $(2,3)$, K has $(1,4)$ and B is A’s full sibling. U denotes an unknown unrelated to every typed person and, where several unknowns occur, to the other unknowns.

Comparison labels are:

- **Sub-U, Sub-HS, Sub-HB and Sub-C:** Mo + D + V versus Mo + D plus the labeled substitute for V.
- **Add-U, Add-HB and Add-C:** Mo + D + V versus that configuration plus the labeled additional contributor.
- **Joint:** Mo + D + V versus Mo + U + U.
- **2P-U:** A + U versus U + U.
- **2P-K:** A + K versus U + K.
- **2P-B:** A + U versus B + U.

The suffix -ph identifies the one-locus peak-height comparisons in §S2.8.

### S1.2 Models and notation

A locus is *masked* when all of the compared person’s alleles lie within the assumed contributors’ allele union; otherwise it is *unmasked*. The fully masked profile is a limiting configuration used to isolate compatibility with an allele set from discrimination among contributors.

Following Kelly et al. (2014) and Steele and Balding (2014), a *binary* model records allele presence or absence, a *semi-continuous* model adds dropout and drop-in probabilities, and a *continuous* model uses peak heights. Unless stated otherwise, the binary calculations use the unrestricted allele-set model of Weir et al. (1997), without dropout, drop-in or peak-height rules. Slooten and Egeland (2016) and Slooten (2016) use “binary” for the dropout-and-drop-in model called semi-continuous here.

A fixed contributor order means labeled contributor positions (Taylor et al. 2014c). Reference genotypes and other conditioning information form part of $I$; $E$ denotes the mixture observation.

| Symbol | Meaning |
|---|---|
| $H_1$, $H_2$, $I$ | Propositions and background information |
| $E$ | Observed allele set, or censored channel heights in §S2.8 |
| $p_a$ | Population frequency of allele $a$ |
| $\ell$ | Locus index |
| $s=\sum_{a=1}^4p_a$ | Frequency sum of the four observed alleles at a masked locus |
| $s^{+}=s+p_5$ | Frequency sum in the five-allele unmasked variant |
| $s_{\mathrm{obs}}$ | $s$ at a masked locus and $s^{+}$ at an unmasked locus |
| $\mathrm{PI}_\ell=s_\ell^2$ | Locus probability of inclusion at $\theta=0$ |
| $\mathrm{CPI}=\prod_\ell s_\ell^2$ | Combined probability of inclusion across independent loci |
| $t$, $g$ | Compared genotype; a generic genotype in the designated position |
| $f(t)$ | Hardy–Weinberg population probability of genotype $t$ at $\theta=0$ |
| $f_{\mathrm{alt}}(t)$ | Prior genotype distribution in the designated position under $H_2$ |
| $L_t$ | Observation likelihood when genotype $t$ occupies that position |
| $L_{\mathrm{alt}}=\sum_gL_gf_{\mathrm{alt}}(g)$ | Likelihood under $H_2$ |
| $\gamma(t)=L_tf_{\mathrm{alt}}(t)/L_{\mathrm{alt}}$ | Genotype posterior in that position under $H_2$ |
| $w_t=L_t/\sum_gL_g$ | Normalized likelihood; a posterior under a flat genotype prior |
| $\theta$ | Coancestry coefficient |
| $(\kappa_0,\kappa_1,\kappa_2)$ | Probabilities of sharing 0, 1 or 2 alleles identical by descent for non-inbred persons |
| $N$ | Number of contributors |

$\Pr(\cdot)$ denotes a probability or, for continuous observations, a probability density. Likelihoods may be written with contributor lists, for example $L(\mathrm{Mo{+}D{+}V})$, or with person subscripts, such as $L_{\mathrm{AU}}$. An italic subscript denotes a genotype, except that $L_{\kappa_1}$ denotes the one-IBD component in §S2.5.

PI means probability of inclusion, not paternity index. Further notation is defined locally.

## S2. Constructed models and calculations

### S2.1 Assumptions and hypothetical loci

Unless stated otherwise, calculations use:

- Twenty-one hypothetical loci in Hardy–Weinberg and linkage equilibrium, treated as independent.
- Population genotype probabilities with $\theta=0$.
- Unknowns unrelated to typed persons and to one another.
- A binary observation model without dropout, drop-in or mutation.
- Fixed contributor positions.
- Standard non-inbred IBD coefficients for relatives.
- The same conditional observation model under both propositions, so that fixing the designated genotype under the alternative reproduces the numerator likelihood.

At masked loci, the observed set is $\{1,2,3,4\}$. Mo and D are heterozygous and disjoint at all twenty-one loci. Frequencies not displayed in Table S1 form a residual class. In the unmasked variant, allele 5 is split from that class with $p_5=0.05$.

The printed frequencies are the calculation inputs. The twenty-one-locus count matches the count reported on page 20 of the *Johnston* opinion; the frequencies are hypothetical.

**Table S1. Hypothetical allele frequencies and their sum**

| Locus | $p_1$ | $p_2$ | $p_3$ | $p_4$ | $s$ |
|---:|---:|---:|---:|---:|---:|
| 1 | 0.070 | 0.080 | 0.090 | 0.100 | 0.340 |
| 2 | 0.175 | 0.046 | 0.126 | 0.191 | 0.538 |
| 3 | 0.194 | 0.070 | 0.061 | 0.136 | 0.461 |
| 4 | 0.041 | 0.196 | 0.081 | 0.133 | 0.451 |
| 5 | 0.162 | 0.187 | 0.149 | 0.079 | 0.577 |
| 6 | 0.183 | 0.077 | 0.210 | 0.173 | 0.643 |
| 7 | 0.134 | 0.174 | 0.143 | 0.181 | 0.632 |
| 8 | 0.112 | 0.081 | 0.169 | 0.201 | 0.563 |
| 9 | 0.158 | 0.044 | 0.192 | 0.052 | 0.446 |
| 10 | 0.056 | 0.193 | 0.048 | 0.164 | 0.461 |
| 11 | 0.205 | 0.168 | 0.030 | 0.035 | 0.438 |
| 12 | 0.146 | 0.121 | 0.175 | 0.169 | 0.611 |
| 13 | 0.047 | 0.140 | 0.191 | 0.214 | 0.592 |
| 14 | 0.183 | 0.060 | 0.199 | 0.087 | 0.529 |
| 15 | 0.203 | 0.158 | 0.182 | 0.055 | 0.598 |
| 16 | 0.105 | 0.174 | 0.163 | 0.166 | 0.608 |
| 17 | 0.141 | 0.061 | 0.103 | 0.195 | 0.500 |
| 18 | 0.192 | 0.175 | 0.070 | 0.214 | 0.651 |
| 19 | 0.099 | 0.112 | 0.060 | 0.152 | 0.423 |
| 20 | 0.211 | 0.035 | 0.155 | 0.071 | 0.472 |
| 21 | 0.202 | 0.213 | 0.119 | 0.117 | 0.651 |

Profile quantities are

$$
\sum_\ell s_\ell=11.185,\qquad
\prod_\ell s_\ell\approx1.331\times10^{-6},
$$

$$
\mathrm{CPI}\approx1.771\times10^{-12},\qquad
1/\mathrm{CPI}\approx5.647\times10^{11}.
$$

**Linkage.** Correlated IBD states can affect profile products for relationship-only Sub-HS and full-sibling 2P-B (Bright et al. 2013). Their printed profile values use independent loci.

In Sub-HB, Sub-C, Add-HB and Add-C, the untyped person is a child of an assumed contributor. Under this binary construction, the likelihood is constant across the relevant parental transmission patterns. The profile likelihood therefore factors into locus values regardless of recombination fractions. This argument does not extend generally to dropout or peak-height models.

### S2.2 Two contributors, conditioning and genotype probabilities

The calculations specialize the general mixture formula of Weir et al. (1997). At $\theta=0$, with $x$ unknown contributors and $R$ the observed alleles not supplied by assumed contributors,

$$
\Pr(E\mid x\ \text{unknowns},I)
=
\sum_{R'\subseteq R}(-1)^{|R'|}
\left(s-\sum_{a\in R'}p_a\right)^{2x}.
$$

For the two-person stain at locus 1,

$$
L_{\mathrm{UU}}=24p_1p_2p_3p_4=0.0012096,
\qquad
L_{\mathrm{AU}}=2p_1p_4=0.014.
$$

Hence

$$
LR_{\text{2P-U}}
=
\frac1{12p_2p_3}
\approx11.57.
$$

The profile value is approximately $3.24\times10^{17}$, with $\log_{10}LR_{\text{2P-U}}\approx17.51$.

With K assumed present,

$$
L_{\mathrm{AK}}=1,\qquad
L_{\mathrm{UK}}=2p_2p_3,
$$

so

$$
LR_{\text{2P-K}}
=
\frac1{2p_2p_3}
\approx69.44.
$$

The profile value is approximately $7.10\times10^{33}$, with logarithm $33.85$.

Under 2P-U, six ordered assignments of complementary heterozygotes supply the four observed alleles. Each has probability $4p_1p_2p_3p_4$, giving posterior probability $1/6$ to each compatible heterozygote in the designated position. Homozygotes receive zero. Under 2P-K, the remaining position is resolved to A’s genotype $(2,3)$.

Under household Sub-U, Mo and D already supply the observed union. Every genotype within the set has $L_t=1$, giving

$$
\gamma(t)=\frac{f(t)}{s^2},
\qquad
LR(t)=\frac1{s^2}.
$$

The normalized likelihoods $w_t$ are one-tenth for each of the ten compatible genotypes; the posteriors $\gamma(t)$ are not equal.

**Table S2. Genotype probabilities, posterior probabilities and LRs at locus 1**

| Genotype $t$ | Typed carrier | $f(t)$ | $\gamma(t)$, 2P-U, position 1 | $\gamma(t)$, Sub-U, position 3 | $w_t$, Sub-U, position 3 | LR, Sub-U |
|---|---|---:|---:|---:|---:|---:|
| $(1,1)$ | — | 0.0049 | 0 | 0.042 | 0.1 | 8.65 |
| $(1,2)$ | V | 0.0112 | $1/6$ | 0.097 | 0.1 | 8.65 |
| $(1,3)$ | — | 0.0126 | $1/6$ | 0.109 | 0.1 | 8.65 |
| $(1,4)$ | Mo; K | 0.0140 | $1/6$ | 0.121 | 0.1 | 8.65 |
| $(2,2)$ | — | 0.0064 | 0 | 0.055 | 0.1 | 8.65 |
| $(2,3)$ | D; A | 0.0144 | $1/6$ | 0.125 | 0.1 | 8.65 |
| $(2,4)$ | — | 0.0160 | $1/6$ | 0.138 | 0.1 | 8.65 |
| $(3,3)$ | — | 0.0081 | 0 | 0.070 | 0.1 | 8.65 |
| $(3,4)$ | — | 0.0180 | $1/6$ | 0.156 | 0.1 | 8.65 |
| $(4,4)$ | — | 0.0100 | 0 | 0.087 | 0.1 | 8.65 |
| **Sum before rounding** | | **0.1156** | **1** | **1** | **1** | — |

*The 2P-U column concerns the separate A/K stain. The Sub-U columns concern the household stain with Mo and D assumed. Carrier labels link the examples but do not add household references to the two-person calculation. Values are rounded.*

The distinction between $\gamma$ and $w$ is set out in §S3.2. Slooten and Egeland (2016, eq. 5.4 with no dropout) obtain the same reciprocal-inclusion result with one known donor.

**Non-contributor distribution.** With observations fixed, draw a non-contributor genotype $T$ from $f_{\mathrm{alt}}$. Under the support condition of Slooten and Egeland (2016, eq. 2.7), $\mathbb E[LR(T)]=1$; more generally the expectation is at most one. Consequently,

$$
\Pr(LR(T)\geq x)\leq1/x,\qquad x>0
$$

(Slooten and Egeland 2016, eqs. 2.9 and 2.14; Taylor et al. 2015).

At a masked Sub-U locus,

$$
LR(g)=
\begin{cases}
1/s^2,&g\text{ lies within the observed set},\\
0,&\text{otherwise}.
\end{cases}
$$

Thus $\Pr(LR(T)=1/s^2)=s^2$ and $\mathbb E[LR(T)]=1$. Across the independent fully masked profile,

$$
\Pr(LR(T)\geq1/\mathrm{CPI})=\mathrm{CPI}.
$$

The bound is attained. This is a distribution for unrelated non-contributors, not for non-contributing relatives. The probability of receiving a positive LR depends on the observation model and contributor number: on the 2P-U stain it is $s^2-\sum_{a=1}^4p_a^2$, because homozygotes receive zero.

### S2.3 Coancestry

Balding–Nichols sequential sampling gives the next-copy probability

$$
\frac{m_a\theta+(1-\theta)p_a}{1+(m-1)\theta},
$$

after $m$ allele copies have been drawn, including $m_a$ of type $a$ (Balding and Nichols 1994). Conditioning on typed persons under both propositions follows Curran et al. (1999).

For 2P-U, population probabilities are conditioned on A’s genotype under both propositions. The resulting closed form is

$$
LR_{\text{2P-U}}
=
\frac{(1+3\theta)(1+4\theta)}
{12[\theta+(1-\theta)p_2][\theta+(1-\theta)p_3]}.
$$

**Table S3. 2P-U under coancestry**

| $\theta$ | Locus-1 LR | Profile LR |
|---|---:|---:|
| 0 | 11.57 | $3.24\times10^{17}$ |
| 0.01 | 10.10 | $3.10\times10^{16}$ |
| 0.03 | 8.06 | $7.85\times10^{14}$ |

*Values are rounded.*

The profile reductions from $\theta=0$ are approximately 1.02 and 2.62 orders of magnitude.

**Adjustment to relation (2).** Fixing A’s genotype in position 1 under the alternative conditions the co-contributor on four copies: A’s reference and the copies in position 1. The numerator conditions on A’s reference copies only. The co-contributor must be $(1,4)$ in both cases, giving

$$
\Pr(E\mid H_1,I)
=
L_{t_{\mathrm A}}
\frac{(1+3\theta)(1+4\theta)}
{(1+\theta)(1+2\theta)}.
$$

The prior probability under the alternative is

$$
f_{\mathrm{alt}}(t_{\mathrm A})
=
\frac{2[\theta+(1-\theta)p_2][\theta+(1-\theta)p_3]}
{(1+\theta)(1+2\theta)}.
$$

Although exchangeability leaves the position posterior at $1/6$,

$$
LR_{\text{2P-U}}f_{\mathrm{alt}}(t_{\mathrm A})
=
\frac16
\frac{(1+3\theta)(1+4\theta)}
{(1+\theta)(1+2\theta)}.
$$

The correction factor is approximately $1.040$ per locus at $\theta=0.01$ and $1.118$ at $\theta=0.03$.

In Slooten and Egeland’s form (2016, eq. 2.19), the denominator is the non-contributor genotype probability given the mixture, here

$$
\frac{2[\theta+(1-\theta)p_2][\theta+(1-\theta)p_3]}
{(1+3\theta)(1+4\theta)}.
$$

Dividing $1/6$ by that probability reproduces the closed form. Reduction to a prior genotype probability requires the relevant independence condition. Article relation (2), with its prior denominator, is exact in the construction at $\theta=0$, and in 2P-K where no further unknown remains.

### S2.4 Uncertain number of contributors

If $N$ is a profile-wide nuisance parameter and $\pi_i(n)=\Pr(N=n\mid H_i,I)$,

$$
LR
=
\frac{\sum_n\Pr(E\mid N=n,H_1,I)\pi_1(n)}
{\sum_n\Pr(E\mid N=n,H_2,I)\pi_2(n)}.
$$

Where every positive numerator term has positive alternative prior and likelihood, this can be written

$$
LR
=
\sum_nLR_{N=n}\Pr(N=n\mid E,H_2,I)
\frac{\pi_1(n)}{\pi_2(n)}.
$$

With common priors, the weights are alternative posterior probabilities and the LR lies between the smallest and largest number-specific LRs. Different priors need not preserve that property. The summation occurs once at profile level, not separately at each locus (Taylor et al. 2014a; Slooten and Caliebe 2018).

Under an observation model depending on genotypes only through their allele union, appending a contributor whose alleles lie within that union leaves the likelihood unchanged. This concerns the specified configurations, not general identifiability of contributor number.

### S2.5 Relative replacement on the two-person stain

Relative alternatives follow Hu and Fung (2003) and Fung and Hu (2008). Replacing A with B, while retaining an unrelated co-contributor, gives

$$
L_{\mathrm{BU}}
=
\kappa_0L_{\mathrm{UU}}
+\kappa_1L_{\kappa_1}
+\kappa_2L_{\mathrm{AU}},
$$

where

$$
L_{\kappa_1}=3p_1p_4(p_2+p_3).
$$

For a full sibling, $(\kappa_0,\kappa_1,\kappa_2)=(1/4,1/2,1/4)$. The 2P-B LR is approximately $2.51$ at locus 1 and $5.58\times10^6$ across the profile, with logarithm $6.75$. The largest locus value is approximately $2.77$.

The full-sibling bound is four per locus (Evett 1992), giving the independent-locus profile bound

$$
4^{21}\approx4.40\times10^{12}.
$$

Approaching it requires both resolution to the compared genotype and sufficiently rare alleles that the non-two-IBD components of the alternative genotype probability are negligible.

Under the common-likelihood condition in §S3.1, the general bound is $1/f_{\mathrm{alt}}(t)$ when $f_{\mathrm{alt}}(t)>0$. Relevant instances are:

- **Full sibling:** $f_{\mathrm{alt}}(t)\geq1/4$, giving a bound of four per locus.
- **Child of two typed heterozygous parents with disjoint allele sets:** each of the four Mendelian genotypes has probability $1/4$. The bound of four applies only to those genotypes.
- **Identical twin:** $f_{\mathrm{alt}}(t)=1$, giving LR exactly one.
- **Untyped parent or child of a heterozygous compared person, $t=(a,b)$:** $f_{\mathrm{alt}}(t)=(p_a+p_b)/2$, giving bound $2/(p_a+p_b)$. For A at locus 1 this is approximately $11.76$.
- **Half-sibling specified through the relationship alone:** $f_{\mathrm{alt}}(t)=\tfrac12f(t)+\tfrac12\Pr_{\kappa_1}(t\mid t)$, with $\Pr_{\kappa_1}((a,b)\mid(a,b))=(p_a+p_b)/2$. There is no relationship-only constant bound analogous to four.

See also Slooten and Egeland (2014).

### S2.6 Household comparisons

C has four possible genotypes,

$$
\mathcal G_{\mathrm C}
=
\{(1,2),(1,3),(2,4),(3,4)\},
$$

each with probability one-quarter.

At masked loci V is $(1,2)$. In the unmasked variant V is $(1,5)$, $p_5=0.05$, and the observed set is $\{1,2,3,4,5\}$.

#### S2.6.1 Substitution

**Table S4. Substitution comparisons**

| Label | Alternative | Masked-locus LR | Locus 1 | Unmasked-locus LR | Locus 1 |
|---|---|---|---:|---|---:|
| Sub-U | Mo + D + U | $1/s^2$ | 8.65 | $1/[p_5(p_5+2s)]$ | 27.40 |
| Sub-HS | Mo + D + $\mathrm{HS}_{\mathrm V}$ | $2/[s(1+s)]$ | 4.39 | $1/[\tfrac14(p_5+s^{+})+\tfrac12p_5(p_5+2s)]$ | 7.80 |
| Sub-HB | Mo + D + HB | $1/s$ | 2.94 | $1/p_5$ | 20.00 |
| Sub-C | Mo + D + C | $1$ | 1 | $\Pr(E\mid H_2,I)=0$; no finite LR | — |

*Mutation-free binary model without dropout or drop-in. Values are rounded except $1$ and $20.00$.*

At a masked locus, Mo and D supply the whole observed set. The alternative likelihood is therefore the substitute’s probability of carrying no allele outside it. For a relative specified through a typed person whose alleles lie within the set,

$$
L_{\mathrm{alt}}=\kappa_0s^2+\kappa_1s+\kappa_2.
$$

The components require two, one or zero population draws to fall within the set. They give $s^2$ for U, $\tfrac12s(1+s)$ for $\mathrm{HS}_{\mathrm V}$ and $s$ for HB as a child of Mo. C is compatible through both parents and has likelihood one. These non-exclusion probabilities are relative-specific counterparts of the RMNE (Slooten and Egeland 2014, 2016).

At an unmasked locus the substitute must also supply allele 5. Sub-U has likelihood $p_5(p_5+2s)$; HB must receive allele 5 from the untyped father and has likelihood $p_5$. C cannot supply it.

For relationship-only Sub-HS, the one-IBD component treats V’s alleles as exchangeable. It contributes $\tfrac12p_5+\tfrac12s^{+}$; the non-IBD component contributes $p_5(p_5+2s)$. Applying weights of one-half gives Table S4.

**Information specification.** Applying the relationship-only calculation to HB omits Mo’s reference from HB’s genotype distribution while still using Mo as an assumed contributor. It is not HB’s LR under the full pedigree-conditioned information. At an unmasked locus, Mo’s typing identifies V’s allele 1 as maternal and allele 5 as paternal, so the relationship-only calculation also differs from a specified maternal- or paternal-half-sibling calculation.

At masked loci, either of V’s alleles lies within the set. The relationship-only value then also describes a paternal half-sibling whose mother is unrelated to the typed persons. Its independent-locus profile LR is approximately $2.08\times10^8$.

**Masked-locus ordering.** Assume the mutation-free binary model; Mo and D assumed under both propositions; their allele union equal to the observed set; V’s alleles within that set; and a common population-draw model conditioned on the same typed persons for every alternative.

Let $\alpha_1$ be the probability that a first population draw lies within the set and $\alpha_2$ the probability that a second does, given that the first did. With half-sibling coefficients $(1/2,1/2,0)$,

$$
L_{\mathrm{alt},\text{Sub-U}}=\alpha_1\alpha_2,
$$

$$
L_{\mathrm{alt},\text{Sub-HS}}
=\frac12\alpha_1(1+\alpha_2),
$$

$$
L_{\mathrm{alt},\text{Sub-HB}}=\alpha_1,
\qquad
L_{\mathrm{alt},\text{Sub-C}}=1.
$$

For $0<\alpha_1,\alpha_2\leq1$,

$$
\alpha_1\alpha_2
\leq
\frac12\alpha_1(1+\alpha_2)
\leq
\alpha_1
\leq1.
$$

The common numerator is one, so

$$
LR_{\text{Sub-U}}
\geq
LR_{\text{Sub-HS}}
\geq
LR_{\text{Sub-HB}}
\geq
LR_{\text{Sub-C}}=1.
$$

The ordering is strict when $\alpha_1,\alpha_2<1$. At $\theta=0$, both equal $s$.

For a Balding–Nichols instance conditioned on founder copies in the typed pedigree, V’s maternal copy duplicates one of Mo’s. The five founder copies are Mo’s two, D’s two and V’s paternal copy, all within the observed set. Thus

$$
\alpha_1=
\frac{5\theta+(1-\theta)s}{1+4\theta},
\qquad
\alpha_2=
\frac{6\theta+(1-\theta)s}{1+5\theta}.
$$

Both lie strictly between zero and one for $0\leq\theta<1$ and $0<s<1$. Different conditioning sets between alternatives would not support this common-$\alpha$ argument.

#### S2.6.2 Addition

**Table S5. Additive comparisons**

| Label | Alternative to Mo + D + V | Binary-model LR |
|---|---|---|
| Add-U | Mo + D + V + U | $1/s_{\mathrm{obs}}^2$ |
| Add-HB | Mo + D + V + HB | $1/s_{\mathrm{obs}}$ |
| Add-C | Mo + D + V + C | $1$ |

Mo, D and V already supply the observed set. The alternative likelihood is the added person’s non-exclusion probability. Add-C remains one at unmasked loci because V remains present and supplies allele 5.

At locus 1, Add-U is approximately $8.65$ when masked and $6.57$ when unmasked; Add-HB is approximately $2.94$ and $2.56$. Across the fully masked profile, Add-U equals Sub-U at approximately $5.65\times10^{11}$, and Add-HB equals Sub-HB at approximately $7.51\times10^5$.

These are three-contributor likelihoods divided by four-contributor likelihoods, not applications of the single-position relation (2) (Taylor et al. 2014a; Slooten and Egeland 2016, Appendix C.1). The reciprocal-non-exclusion result depends on the allele-union observation model and need not hold under dropout or continuous models.

#### S2.6.3 Joint and its factorizations

Joint compares Mo + D + V with Mo + U + U, given Mo. At a masked locus the unknowns must remain within the observed set and supply alleles 2 and 3, giving

$$
L(\mathrm{Mo{+}U{+}U})
=
s^4-(s-p_2)^4-(s-p_3)^4+(s-p_2-p_3)^4.
$$

At locus 1 this likelihood is approximately $0.005723$, giving LR approximately $174.7$. At an unmasked locus, inclusion–exclusion over required alleles $\{2,3,5\}$ gives locus-1 LR approximately $413$.

The fully masked profile LR is approximately $1.01\times10^{34}$, with logarithm $34.01$.

Multiplying and dividing by the intermediate likelihood gives

$$
LR_{\text{Joint}}
=
\frac{L(\mathrm{Mo{+}D{+}V})}
{L(\mathrm{Mo{+}U{+}U})}
=
\frac{L(\mathrm{Mo{+}D{+}U})}
{L(\mathrm{Mo{+}U{+}U})}
\,LR_{\text{Sub-U}}. \tag{S.1}
$$

The first factor is approximately $20.2$ at locus 1 and $1.8\times10^{22}$ across the profile. The profile logarithms are approximately $22.254$ and $11.752$, summing to $34.006$.

Factoring instead through Mo + V + U uses

$$
L(\mathrm{Mo{+}V{+}U})
=
s^2-(s-p_3)^2.
$$

The factors are approximately $9.28$ and $18.83$ at locus 1, with profile logarithms $13.54$ and $20.47$. The product is unchanged. These factorizations therefore do not assign unique evidential shares to D and V.

#### S2.6.4 Masking distribution and unmasked ordering

If V is Mo’s child by an unrelated father, the paternal allele lies within Mo and D’s union with probability $s_\ell$. The number of masked loci is Poisson-binomial, with mean $11.185$ and mode 11. A central interval leaving at most $2.5\%$ in each tail is 7–16. The probability of six or fewer masked loci is approximately $0.018$; that of sixteen or fewer is approximately $0.9925$.

Complete masking has probability approximately $1.33\times10^{-6}$. For a fixed retained locus set $\mathcal R$, its probability is

$$
\prod_{\ell\in\mathcal R}s_\ell.
$$

These are probabilities under the generative construction, not probabilities of contribution. Actual dropout is not represented by deleting loci.

With allele 5 present, Sub-C is excluded under the mutation-free, no-drop-in model. Relationship-only Sub-HS falls below Sub-HB when

$$
s>\frac{2p_5(1-p_5)}{1+4p_5}.
$$

At $p_5=0.05$, the threshold is approximately $0.079$, below every printed $s$.

Sub-HB exceeds Sub-U when $p_5+2s>1$, which occurs at 13 of the 21 loci. At locus 1, Sub-U exceeds Sub-HB, which exceeds Sub-HS; at those 13 loci, Sub-HB exceeds Sub-U, which exceeds Sub-HS.

Sub-HS is below Sub-U at every printed locus. Its alternative likelihood exceeds Sub-U’s by

$$
\frac12p_5(1-p_5)+s\left(\frac14-p_5\right),
$$

which is positive for $p_5<1/4$.

### S2.7 Profile results and composite alternatives

The fully masked household profile values are those in article Table 2. The additional two-person profile values are:

- 2P-U: approximately $3.24\times10^{17}$.
- 2P-K: approximately $7.10\times10^{33}$.
- 2P-B: approximately $5.58\times10^6$.

Where $H_2$ comprises sub-propositions $H_{2,k}$, its likelihood is their weighted sum,

$$
\Pr(E\mid H_2,I)
=
\sum_k
\Pr(E\mid H_{2,k},I)\Pr(H_{2,k}\mid H_2,I)
$$

(Taylor et al. 2014b). No sub-proposition probabilities are assigned in this construction.

### S2.8 One-locus peak-height example

#### Model and observations

The example uses locus-1 frequencies $0.07,0.08,0.09,0.10$, with residual frequency $0.66$ collapsed into channel $r$. The fifteen unordered genotypes over $\{1,2,3,4,r\}$ receive Hardy–Weinberg probabilities.

For contributor proportions $\beta_j$, expected height in channel $a$ is

$$
\mu_a=\sum_j\frac{\beta_j}{2}n_a(g_j),
$$

where $n_a(g_j)$ is the allele-copy count. A detected height $e_a$ contributes density

$$
\frac1\sigma\varphi\left(\frac{e_a-\mu_a}{\sigma}\right),
$$

and an undetected channel contributes

$$
\Phi\left(\frac{\tau-\mu_a}{\sigma}\right).
$$

Here $\varphi$ and $\Phi$ are the standard normal density and distribution function, and $\tau=0.05$ is the detection threshold.

Heights use a unit-total scale with deliberately arbitrary, constant standard deviation, $\sigma=0.035$ or $0.06$. The model has fixed contributor order and no separate stutter, degradation or drop-in process. Unlike casework models in which variance can grow with height, its variance is constant (Taylor et al. 2013).

Gaussian noise permits a zero-mean channel to exceed threshold with probability $1-\Phi(\tau/\sigma)$, approximately $0.077$ or $0.202$ at the two settings. A channel with expected height $0.10$ falls below threshold with the same probabilities.

$E$ is the vector of detected heights and below-threshold channel records; $h(E)$ is its detection pattern. For fixed genotypes and proportions,

$$
\Pr(h(E)\mid g_1,\dots,g_N,\boldsymbol\beta)
=
\prod_{a\ \mathrm{detected}}
\left[1-\Phi\left(\frac{\tau-\mu_a}{\sigma}\right)\right]
\prod_{a\ \mathrm{undetected}}
\Phi\left(\frac{\tau-\mu_a}{\sigma}\right).
$$

This defines the detection-pattern LR used in (S.2). It is not the no-dropout binary-model LR.

The observations are noise-free expected heights censored at $\tau$. The first three peak-height rows in Table S6 use their generating proportions for substitution. The child-present row uses three-person proportions reproducing the generating four-person expected heights. These are favorable-case benchmarks, not bounds or calibrated casework performance.

#### Comparisons and proportions

Sub-U-ph and Sub-C-ph prescribe common proportions under both propositions:

$$
LR_{\text{Sub-U-ph}}
=
\frac{L(\mathrm{Mo{+}D{+}V})}
{\sum_gf(g)L(\mathrm{Mo{+}D{+}}g)},
$$

$$
LR_{\text{Sub-C-ph}}
=
\frac{L(\mathrm{Mo{+}D{+}V})}
{\tfrac14\sum_{g\in\mathcal G_{\mathrm C}}
L(\mathrm{Mo{+}D{+}}g)}.
$$

For Sub-U-ph,

$$
\gamma(t_{\mathrm V})
=
f(t_{\mathrm V})LR_{\text{Sub-U-ph}},
\qquad
LR_{\text{Sub-U-ph}}
\leq1/f(t_{\mathrm V})\approx89.29.
$$

Sub-C-ph is at most four because V’s genotype $(1,2)$ is one of the four child genotypes. This bound would not apply to a compared genotype outside $\mathcal G_{\mathrm C}$.

Add-C-ph integrates proportions under uniform Dirichlet priors:

$$
LR_{\text{Add-C-ph}}
=
\frac{
\int L(\mathrm{Mo{+}D{+}V};\boldsymbol\beta)
\rho_3(\boldsymbol\beta)\,d\boldsymbol\beta
}{
\tfrac14\sum_{g\in\mathcal G_{\mathrm C}}
\int L(\mathrm{Mo{+}D{+}V{+}}g;\boldsymbol\beta')
\rho_4(\boldsymbol\beta')\,d\boldsymbol\beta'
}.
$$

The densities $\rho_3$ and $\rho_4$ equal 2 and 6 on their respective simplexes. The child’s marginal proportion density is $3(1-\beta_{\mathrm C})^2$. A second prior restricts $\beta_{\mathrm C}\leq0.3$ and renormalizes by the retained mass $1-0.7^3=0.657$.

Integrations use product Gauss–Legendre quadrature on simplex transformations. Orders 40, 80 and 120 per coordinate were compared; the results are stable to the precision displayed in Table S6. Transformation and convergence details belong to the computational materials.

**Table S6. Peak-height example results**

*Panel A. Likelihood ratios and genotype posterior*

| Generating configuration | $\sigma$ | Prescribed substitution proportions | $\gamma(t_{\mathrm V})$ | Sub-U-ph | Sub-C-ph | Add-C-ph unrestricted | Add-C-ph restricted |
|---|---|---|---:|---:|---:|---:|---:|
| Binary-model reference, a different observation model | — | — | 0.0969 | 8.651 | 1 | 1 | 1 |
| Mo, D, V at $0.5,0.3,0.2$ | 0.035 | $0.5,0.3,0.2$ | 0.9742 | 86.98 | 3.998 | 1.971 | 1.339 |
| Mo, D, V at $0.5,0.3,0.2$ | 0.06 | $0.5,0.3,0.2$ | 0.3830 | 34.20 | 3.545 | 1.622 | 1.136 |
| Mo, D, V at $0.48,0.48,0.04$ | 0.035 | $0.48,0.48,0.04$ | 0.0198 | 1.769 | 1.350 | 1.546 | 1.347 |
| Mo, D, V, child $(3,4)$ at $5/11,3/11,2/11,1/11$ | 0.035 | $6/11,4/11,1/11$ | 0.1143 | 10.20 | 2.848 | 1.964 | 1.446 |

*Panel B. Factors of (S.2)*

| Generating configuration | $\sigma$ | Sub-U-ph: $LR(h(E))$ | Sub-U-ph: $LR(E\mid h(E))$ | Sub-U-ph: $LR(E)$ | Sub-C-ph: $LR(h(E))$ | Sub-C-ph: $LR(E\mid h(E))$ | Sub-C-ph: $LR(E)$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| Mo, D, V at $0.5,0.3,0.2$ | 0.035 | 6.547 | 13.29 | 86.98 | 1.000 | 3.998 | 3.998 |
| Mo, D, V at $0.5,0.3,0.2$ | 0.06 | 4.361 | 7.841 | 34.20 | 1.000 | 3.545 | 3.545 |
| Mo, D, V at $0.48,0.48,0.04$ | 0.035 | 1.257 | 1.407 | 1.769 | 1.000 | 1.350 | 1.350 |
| Mo, D, V, child $(3,4)$ at $5/11,3/11,2/11,1/11$ | 0.035 | 2.268 | 4.499 | 10.20 | 1.000 | 2.848 | 2.848 |

*Panel C. Substitution sensitivity to prescribing $0.5,0.3,0.2$ for other generating configurations*

| Generating configuration | $\sigma$ | $\gamma(t_{\mathrm V})$ | Sub-U-ph | Sub-C-ph | Sub-U-ph: $LR(h(E))$ | Sub-U-ph: $LR(E\mid h(E))$ |
|---|---:|---:|---:|---:|---:|---:|
| Child-present configuration from Panels A–B | 0.035 | 0.7128 | 63.64 | 3.811 | 6.55 | 9.72 |
| Mo, D, V at $0.48,0.48,0.04$ | 0.035 | 0.0011 | 0.098 | 2.80 | 6.55 | 0.015 |

*Values are rounded. Add-C-ph integrates proportions and does not depend on the substitution prescription. “Restricted” means child proportion at most $0.3$. Sub-C-ph detection-pattern LRs are exactly one under this model and detection pattern. Factor products agree before rounding.*

At the low-level configuration, expected heights are $0.26,0.26,0.24,0.24$ and zero on $r$. V contributes $0.02$ to each of its alleles. Under the unrelated alternative the posterior stays close to the prior: V’s genotype moves from a prior probability of $0.0112$ to approximately $0.020$, and $(r,r)$ from $0.4356$ to approximately $0.369$. Posterior-to-prior ratios across the fifteen genotypes lie between approximately $0.66$ and $1.77$, with V’s genotype the largest. The position is therefore poorly resolved: the posterior probability of V’s genotype is small because that genotype is rare under the alternative, not because the observations point away from it. The continuous-model LR is below the binary reference, although the heights increase its own detection-pattern LR.

Panel C supplies an instance in which the height factor is below one. In its second row the posterior probability of V’s genotype falls below its prior ($0.0011$ against $0.0112$; LR approximately $0.098$), so the observations there do point away from that genotype. Panel C also changes the proportion prescription, so it illustrates proportion misspecification as well as genotype discrimination.

#### Re-apportionment in the additive comparison

For child $(3,4)$, four-person expected heights are

$$
\frac12
(\beta_{\mathrm{Mo}}+\beta_{\mathrm V},
\ \beta_{\mathrm D}+\beta_{\mathrm V},
\ \beta_{\mathrm D}+\beta_{\mathrm C},
\ \beta_{\mathrm{Mo}}+\beta_{\mathrm C}).
$$

A three-person model reproduces them at

$$
(\beta_{\mathrm{Mo}}+\beta_{\mathrm C},
\ \beta_{\mathrm D}+\beta_{\mathrm C},
\ \beta_{\mathrm V}-\beta_{\mathrm C}),
$$

provided $\beta_{\mathrm C}\leq\beta_{\mathrm V}$. These proportions are $(6/11,4/11,1/11)$ in the child-present row.

For child $(1,2)$, equivalent three-person proportions are

$$
(\beta_{\mathrm{Mo}},\beta_{\mathrm D},
\beta_{\mathrm V}+\beta_{\mathrm C}).
$$

Children $(1,3)$ and $(2,4)$ do not admit an exact three-person fit in this construction. Lin et al. (2020) examine parent–parent–child equivalences.

Where an exact fit exists, the three- and four-person models attain the same maximum likelihood at the noise-free heights. Their marginal-likelihood ratio depends on prior mass near those fits and on the other child genotypes. Restricting the child’s proportion moves the reported Add-C-ph values toward one.

These are one-locus results. A profile-wide model sharing proportions across loci need not admit the same re-apportionments simultaneously.

## S3. Relations and interpretation conditions

### S3.1 Relation (2) and contributor positions

Under $H_2$, let $G$ be the genotype in the designated position. With

$$
f_{\mathrm{alt}}(t)=\Pr(G=t\mid H_2,I),
\qquad
L_t=\Pr(E\mid G=t,H_2,I),
$$

and $L_{\mathrm{alt}}=\sum_gL_gf_{\mathrm{alt}}(g)>0$, Bayes’ theorem gives

$$
\gamma(t)=\frac{L_tf_{\mathrm{alt}}(t)}{L_{\mathrm{alt}}}.
$$

If $f_{\mathrm{alt}}(t)>0$ and the numerator likelihood equals $L_t$,

$$
LR=\frac{\gamma(t)}{f_{\mathrm{alt}}(t)}
\leq\frac1{f_{\mathrm{alt}}(t)}.
$$

Slooten and Egeland (2016) give the general posterior form at eq. 2.19 and, for a person drawn at random from the reference population, the posterior/prior relation and its bound at eqs. 2.20–2.21; for an unrelated alternative at $\theta=0$, the relation above is theirs. The same algebra applies to a relative’s prior distribution when fixing the genotype reproduces the numerator likelihood.

The common-likelihood condition requires compatible specifications of:

1. Contributor position and number.
2. Background information and conditioning.
3. Relationship and population model.
4. Conditional co-contributor distributions.
5. Observation and nuisance-parameter distributions.

With dependent genotypes, equality of named contributor lists does not ensure equality of likelihoods; §S2.3 gives the coancestry example.

A designated-position LR concerns one component. Where $J$ unknown positions are equally probable beforehand, the sub-source comparison averages the position-specific profile likelihoods,

$$
LR_{\text{sub-source}}
=
\frac1J\sum_{j=1}^JLR^{(j)}
$$

(Taylor et al. 2014c). Averaging occurs once across the profile. The bound is unchanged if relation (2) holds for every position with the same $f_{\mathrm{alt}}$.

The construction either contests one position or uses a symmetric observation model, so the position-specific and averaged values coincide. Joint changes two positions together; Add- comparisons change contributor number.

### S3.2 Genotype posterior versus normalized likelihood

Weights proportional to observation likelihoods, normalized over genotype sets, appear in continuous-model presentations (Taylor et al. 2013, 2014d). With other positions fixed,

$$
w_t=\frac{L_t}{\sum_gL_g},
$$

and

$$
LR=\frac{w_t}{\sum_gw_gf_{\mathrm{alt}}(g)}.
$$

Such weights are posteriors under a flat genotype prior, not generally the alternative-conditioned posterior $\gamma$.

This expression has the form of Perlin et al.’s (2009, eq. 5) match LR when their questioned-genotype distribution is $w$ and their relevant-population distribution is $f_{\mathrm{alt}}$. In that correspondence, the questioned distribution is not $\gamma$.

Table S2 illustrates the distinction: $w_t=0.1$ for all ten compatible household genotypes, while $\gamma(t)=f(t)/s^2$ varies. The LR remains $1/s^2$ for each compatible genotype.

### S3.3 Observation reduction

Let $h(E)$ be the detected allele set determined by the full observations $E$. Where the relevant probabilities are positive, the within-model factorization is

$$
LR(E)
=
LR(h(E))\,LR(E\mid h(E)), \tag{S.2}
$$

with densities used for continuous observations. The second factor is

$$
LR(E\mid h(E))
=
\frac{\Pr(E\mid h(E),H_1,I)}
{\Pr(E\mid h(E),H_2,I)}.
$$

It expresses what the heights add once the detected set is known and can lie on either side of one (Boonstra et al. 2025). Table S6 gives both factors.

A continuous model admitting below-threshold alleles generally implies a different $LR(h(E))$ from the no-dropout binary model. Comparing those models is not simply adding a height factor to a fixed binary value.

## S4. Documentary sources

### S4.1 Method and coding

The review is purposive and textual. Included sources have an ascertainable issuing body and version, address a relevant issue and contain a locatable passage. Findings concern examined text, not every document issued by an organization or actual reporting prevalence.

Eight features were coded:

1. Calculation or model disclosure.
2. Further evaluation, including a specified additional comparison or referral.
3. Information produced but not reported.
4. Interpretive limitations.
5. A case-specific reporting mechanism.
6. Express identification of a known comparison not performed.
7. Disposition for each account raised by case information.
8. Placement of limitations.

Normative categories distinguish operative requirements, recommendations, reporting options, professional codes and non-U.S. analogues. Mandatory wording within an instrument does not establish applicability to a laboratory.

In Table S8, ● means express presence, ◐ a partial or interpretive connection, and ○ no such provision identified. The author alone coded the sources; no inter-coder agreement is claimed. AI assistance is disclosed in the article.

No examined U.S. provision expressly required the particular case-connected, comparison-specific non-performance statement proposed in the article or disposition of every identified account. This does not establish that general qualification duties cannot support the practice.

### S4.2 Instruments, versions and findings

**Table S7. Principal sources, versions and relied-upon passages**

| Source | Version or documentary basis | Relevant passages | Applicability to USACIL in 2021 |
|---|---|---|---|
| *Johnston* opinion | ECF 224, March 30, 2025; SPA1–SPA87 of DktEntry 19.1 | Table S10 | Judicial source |
| Defendant’s motion | ECF 103, December 16, 2024 | §VII.A; quoted procedures and proposed alternatives | Party submission |
| Government Appeal Brief | No. 25-753, DktEntry 19.1, July 24, 2025 | pp. 12–14, 20–24, 42, 49–51, 54–55, 58–64 | Party submission |
| Amicus briefs supporting affirmance | Legal Aid Society et al., December 2025; Center for Integrity in Forensic Sciences et al., November 2025 | Characterizations of record and grounds; not used for record facts | Non-party submissions |
| NRC II | 1996 | Recommendation 4.4 | Recommendation |
| Gill et al. | 2018, ISFG Part I | Proposition formulation, relatives and reporting | Professional guidance |
| DFSC DNA 114.1 | Quoted in opinion and submissions | §§6.6.3.2, 6.7; *Johnston* at 29, 39, 71 | Procedure as documented in record |
| STRmix V2.8 Operation Manual | ESR, September 29, 2020 | §§1.2, 3.3.5, 3.3.8 | Product documentation, not case-record evidence |
| ISO/IEC 17025 | 2017 | §7.8.1.2 | Accreditation framework described in record |
| ANAB AR 3125 | 2019; compared with 2023 | §§7.7.1(l)(6), 7.8.1.2.2 | Accreditation requirements described in record |
| FBI QAS | 2020; compared with 2025 | 2020 §9.10 and Standard 12; 2025 §9.8 | Quality framework described in record |
| SWGDAM interpretation guidelines | 2017, revised 2021 | §§1.9.1.1, 4B.5, 4B.10, 4B.11 | Guidance |
| SWGDAM LR recommendations | 2018 | Recommendations 1.2, 3.1 | Guidance superseded by later reporting guidance |
| SWGDAM reporting guidance | 2025a | §§1.1.1, 1.2.1, 1.3, 3.1–3.1.1; Table 1 | Later guidance |
| SWGDAM probabilistic-genotyping guidance | 2025b | §§2.1.1, 2.2, 2.8 | Later guidance |
| ANSI/ASB 139 | 2024 | §§4.2.1, 4.3.1–4.3.2, 4.3.8 | Later standard; adoption-dependent |
| ANSI/ASB 040 | 2019 | §§4.3–4.4.1; Annex B | Adoption-dependent |
| ANSI/ASB 186 | 2026, first edition; ASB approved June 2026; ANSI approved October 2026 | §4.2.6.2(c), requiring a protocol provision for joint-association analysis where individual LRs support multiple persons; §4.4.1(e)–(h), especially retention of all statistical analyses and reasons for not calculating a statistic for an interpreted and compared profile | Later standard; adoption-dependent |
| ASB 041 ballot draft | 2021, unapproved | §4.3 | Proposal, not operative standard |
| NCFS and DOJ Codes | 2016 | Items 12, 13, 16 | Not binding on USACIL |
| DOJ probabilistic-genotyping ULTR | 2020 | Approved and prohibited forms | DOJ-specific |
| ENFSI evaluative reporting guideline | 2015, version 3.0 | §§3.1, 3.5–3.6; Guidance Notes 1–2; Glossary | Non-U.S. guidance |
| Texas DPS manuals | CLD effective October 19, 2026; DNA effective December 16, 2025 | CLD §50.2.D; DNA-09-07 §§3.11, 3.14, 3.18 | Other laboratory; later documents |
| New York report standardization manual | 2026 editions | Forensic Biology LR wording; fire-debris qualification | Voluntary reporting material |
| Texas licensing rule | 37 Tex. Admin. Code §651.219 | (b)(10)–(11) | Texas licensees |
| Fed. R. Crim. P. 16 | Subparagraph (G) amended effective December 1, 2022 | (a)(1)(F): qualifying examination and test results or reports; (a)(1)(G): complete statement of intended expert opinions and their bases and reasons | Party disclosure obligations under their respective conditions; the amendment to (G) postdates the 2021 report |
| Federal Rules of Evidence | Rules 106, 401, 403, 702, 1101; 2023 notes | Scope, admissibility, completion and exceptions | Forum-specific |
| Criminal Procedure Rules, England and Wales | CrimPR 2025, SI 2025/909, replacing CrimPR 2020, SI 2020/759, from October 6, 2025 | Part 19, especially r. 19.4(g); corresponding qualification provision in the 2020 Rules | Non-U.S. rules |
| FSR-C-118 | 2021, Issue 1; appendix to the Regulator’s Codes of Practice and Conduct | §8.3.6 | Historical non-U.S. Codes appendix; not applicable to USACIL |
| FSR-G-222 | 2020, Issue 3 | Guidelines 5, 8 | Non-U.S. guidance |

*Case-record inspection boundaries are stated in §S5. Texas and New York materials were accessed November 17, 2026.*

**Table S8. Examined reporting provisions**

| Instrument | Normative category | 1 Model | 2 Further evaluation | 3 Produced but not reported | 4 Limitations | 5 Case-specific mechanism | 6 Names unperformed comparison | 7 Per-account disposition | 8 Placement |
|---|---|---|---|---|---|---|---|---|---|
| FBI QAS 2020/2025 | Requirement where applicable | ● | ○ | ○ | ◐ | ○ | ○ | ○ | ○ |
| ISO/IEC 17025 | Accreditation requirement | ◐ | ○ | ○ | ● | ○ | ○ | ○ | ○ |
| ANAB AR 3125 | Accreditation requirement | ◐ | ○ | ○ | ● | ◐ | ○ | ○ | ○ |
| ANSI/ASB 139 | Standard | ● | ○ | ○ | ● | ◐ | ○ | ○ | ◐ |
| ANSI/ASB 040 | Standard | ● | ○ | ◐ | ◐ | ○ | ○ | ○ | ○ |
| ANSI/ASB 186 | Standard; protocol and case-record requirements | ● | ● | ● | ◐ | ◐ | ◐ | ○ | ○ |
| SWGDAM 2017 | Guidance | ● | ● | ◐ | ● | ○ | ○ | ○ | ○ |
| SWGDAM 2018 | Guidance | ● | ○ | ○ | ● | ○ | ○ | ○ | ○ |
| SWGDAM 2025a | Guidance and reporting options | ● | ○ | ● | ● | ○ | ○ | ○ | ● |
| SWGDAM 2025b | Guidance | ● | ● | ○ | ● | ○ | ○ | ○ | ○ |
| ISFG 2018 | Professional guidance | ● | ● | ○ | ● | ◐ | ○ | ○ | ○ |
| DOJ ULTR 2020 | DOJ-specific requirement | ● | ○ | ○ | ◐ | ○ | ○ | ○ | ○ |
| NCFS/DOJ Codes | Professional codes | ○ | ○ | ● | ● | ○ | ○ | ○ | ○ |
| Rule 16(a)(1)(G) | Party disclosure rule for specified intended trial testimony, on request | ◐ | ○ | ○ | ◐ | ○ | ○ | ○ | ○ |
| Texas licensing rule | Licensing requirement | ○ | ○ | ● | ● | ○ | ○ | ○ | ○ |
| Texas DPS manuals | Laboratory provisions | ● | ◐ | ● | ● | ◐ | ○ | ○ | ○ |
| New York standardization material | Reporting guidance | ● | ○ | ○ | ● | ● | ○ | ○ | ○ |
| NRC II Recommendation 4.4 | Recommendation | ○ | ● | ○ | ◐ | ○ | ○ | ○ | ○ |
| ASB 041 ballot draft | Proposed provision | ● | ◐ | ○ | ◐ | ○ | ○ | ○ | ○ |
| ENFSI 2015 | Non-U.S. guidance | ● | ● | ○ | ● | ◐ | ○ | ○ | ○ |
| CrimPR Part 19 | Non-U.S. rules | ◐ | ○ | ● | ● | ○ | ○ | ○ | ○ |
| FSR-C-118 | Historical non-U.S. Codes appendix | ● | ◐ | ◐ | ● | ● | ◐ | ○ | ○ |
| FSR-G-222 | Non-U.S. guidance | ● | ● | ○ | ● | ○ | ○ | ○ | ○ |
| DFSC quoted provisions | Laboratory procedure | ○ | ◐ | ○ | ● | ○ | ○ | ○ | ○ |

*The New York express entry under feature 5 rests on a fire-debris qualification, not the Forensic Biology LR wording. Texas DPS and New York were coded for these eight features, not for the separate laboratory components in Table S9.*

**ANSI/ASB Standard 186.** The first edition (2026) identifies ASB approval in June 2026 and ANSI approval in October 2026. Section 4.2.6.2(c) requires the laboratory protocol to provide for joint-association analysis where individual likelihood ratios support the association of multiple persons with a mixed DNA profile. Its worked example compares persons individually with unknown contributors and then together in the same mixture. This express requirement supports the feature-2 entry for further evaluation; it is not a requirement to evaluate every account raised by case information.

Section 4.4.1 requires case-record documentation of assumptions, performed statistical analyses, adjustable input values and reasons for not performing a statistical calculation for an interpreted and compared profile. Paragraph (f) expressly includes analyses performed under different assumptions or propositions, regardless of whether they are reported. Paragraph (h) requires the reason a calculation is not performed for an interpreted and compared profile.

The partial entry under feature 4 reflects documentation of assumptions and reasons for non-calculation rather than an express report-qualification requirement. The partial entries under features 5 and 6 reflect the profile-specific case-record mechanism: it records a reason for non-calculation but does not expressly identify every unperformed proposition comparison or prescribe a statement in the issued report. Feature 7 remains absent because a disposition is not expressly required for every account raised by case information. The joint-association requirement, retention provisions and non-calculation documentation do not expressly require the proposed account-specific statement beside the affected result. The standard postdates the 2021 *Johnston* report and is adoption-dependent.

Source: https://www.aafs.org/sites/default/files/media/documents/186_Std_e1.pdf

### S4.3 Public laboratory materials

The corpus comprises interpretation or report-wording procedures from seven U.S. laboratories and a stakeholder presentation from Iowa. Findings concern the identified text, not actual reporting prevalence.

**Table S9. Components identified in examined laboratory materials**

| Laboratory | A | B | C | D | E | F | G | H |
|---|---|---|---|---|---|---|---|---|
| Arizona DPS | ● | ○ | ○ | ○ | ● | ● | ○ | ○ |
| Colorado BI | ● | ● | ● | ◐ | — | — | ○ | ○ |
| Idaho State Police | — | ● | ● | — | — | — | — | ○ |
| Iowa DCI | ◐ | ○ | ○ | ○ | — | — | ○ | ○ |
| Michigan State Police | ● | ● | ○ | ● | ◐ | — | ● | ○ |
| Montana FSD | ◐ | ● | ○ | ○ | ◐ | — | ○ | ○ |
| Virginia DFS | — | ◐ | — | ● | ● | ● | — | — |
| Washington State Patrol | ● | ○ | ○ | ○ | ● | ● | ● | ○ |
| **Express entries, ●** | **4** | **4** | **2** | **2** | **3** | **3** | **2** | **0** |

**Components:** A, standing invitation to consider other propositions; B, relative LR calculated and retained without default reporting; C, relative-alternative wording; D, relatedness as a ground for no interpretation, no number or referral; E, reference-request wording; F, items not examined; G, separate relatedness remark; H, proposed case-connected statement identifying an unperformed comparison.

● means express; ◐ means partial, procedural rather than report wording, or presentation material; ○ means not found in examined passages; — means not coded. Unexamined Virginia report-wording sections are not coded as absence.

**Arizona DPS.** *Forensic Biology Report Wording Guidelines*, Revision 7, effective February 16, 2024. Section 5.9 provides a proposition caveat and invitation to contact the analyst; §§1.3, 2.6 and 2.8 address references; §3.2 addresses items not analyzed; §7.9.9 attributes an alternative request to its requester. Section 7.9.1 gives magnitude-defined inconclusive wording.

**Colorado BI.** DNA 13.2, Revision 9, 2025; DNA Appendix A, *Report Writing*, Revision 13, 2024. Appendix A §20.d and DNA 13.2 §G.2.f concern additional scenarios. DNA 13.2 §H.1.a(3) describes automatically calculated relative LRs retained and optionally reported. Appendix A §10.h.iii supplies relative-of-POI wording. Appendix A §13.f.iv concerns relatedness and CPI, not a general LR rule.

**Idaho State Police.** *Biology/DNA Quality Manual*, Revision 18, December 15, 2025. Sections 10.3.6.5–10.3.6.6 describe automatically calculated relatedness LRs and request-based reporting, framed around an untested relative of the defendant.

**Iowa DCI.** *STRmix Basics for Stakeholders*, May 2025. This presentation, not a laboratory procedure, describes timely requests for additional alternative hypotheses.

**Michigan State Police.** BIO-PM 2.11, Revision 10, March 3, 2026; BIO-PM 5.2 Appendix C, Revision 11. Remarks A supplies a proposition caveat; §§2.11.9 and 2.11.12 address relative LRs and retention; §2.11.7.2.1 concerns related-potential-contributor complexity; §2.11.7.3 distinguishes environmental presence from contribution; §2.11.7.5 recommends references; Remarks G.i–G.ii supplies relatedness wording; §2.11.8.2 addresses individual and multi-person comparisons.

**Montana FSD.** *STRmix Data Analysis and Interpretation*, Document 13337, Revision 1, December 9, 2025. Section D.9 permits other propositions on written request; §D.8 addresses references and automatically calculated relative LRs; §G.2 concerns retention; §D.5 requires equal contributor numbers; §F.14 concerns joint reporting.

**Virginia DFS.** 210-D2021, *STRmix System*, Revision 4, examined through p. 18 of 21; 210-D2018, *Report Writing*, Revision 17, through p. 18 of 58. The latter’s statistical wording sections were not examined. Section 1 of 210-D2021 refers mixtures involving related potential contributors to another method. Sections 3.1.4 and 4 address contributor-number ambiguity; §4 gives a magnitude-defined inconclusive range.

Section 4 identifies reported values as those “labeled ‘Unrelated’” in the LR summary. This supports only a partial B entry: it indicates other labels without expressly describing relative-LR retention or reporting. Sections 1.17.1 and 1.1.5.1 of 210-D2018 concern references and unexamined items.

**Washington State Patrol.** *Casework STR Analysis Procedures*, Revision 48, January 16, 2026. Section 42 addresses changed information or propositions, references, unexamined evidence and unrelated-unknown assumptions where relatives may matter. Sections 36–37 concern contributor number and combined LRs.

**Contributor-number passages.** Montana requires that “[t]he total number of contributors of H1 and H2 must be the same” (§D.5). Washington directs estimates toward fewer contributors because additional contributors raise false-inclusion risk (§36), but also describes a variable-number maximum-likelihood option that “can result in a different NOC [number of contributors] in the numerator and denominator of the LR” (§37). Virginia permits two numbers for true ambiguity and reports the lower unrelated value (§§3.1.4, 4). None of these passages specifies the added contributor through a pedigree.

**Joint-value passages.** Montana calculates a joint LR after each individual LR reaches one million and directs “[o]nly report the combined/joint LR” (§F.14). Washington uses a combined LR to test whether persons can be included together and states “[t]he statistic shall not be reported” (§37). Michigan reports persons separately and requires approval for a two-person proposition (§2.11.8.2).

**Grounds for another outcome.** Virginia states that mixtures “involving genetically related potential contributors … will not be analyzed using the STRmix™ System” and refers them elsewhere (§1). Michigan permits a complexity determination where “[a]llele sharing between closely related potential contributors may skew the analysis” (§2.11.7.2.1). Arizona and Virginia also prescribe inconclusive or uninformative wording for LRs between 0.001 and 1000; these are distinct from method- or validation-based grounds.

**Access locations.** All accessed November 17, 2026:

- Arizona: http://azdps.qualtraxcloud.com/showdocument.aspx?ID=4159
- Colorado: http://cbifs.qualtraxcloud.com/ShowDocument.aspx?ID=38715 and document ID 7104 at the same address.
- Idaho: https://isp.idaho.gov/wp-content/uploads/Forensics/Methods/Methods/Current/DNABiology/Biology%20DNA%20Quality%20Manual%202025.pdf
- Iowa: https://dps.iowa.gov/media/2661/download
- Michigan: https://msp.qualtraxcloud.com/ShowDocument.aspx?ID=30271 and document ID 1859 at the same address.
- Montana: https://mtfsd.qualtraxcloud.com/ShowDocument.aspx?ID=13337
- Virginia: https://dfs.virginia.gov/wp-content/uploads/210-D2021%20FB%20PM%20STRmix%20System-39377-6ab4031dedc2a.pdf
- Virginia report writing: https://dfs.virginia.gov/wp-content/uploads/210-D2018%20FB%20PM%20Report%20Writing-4058-6ab2e339494f2.pdf
- Washington: https://wsp.wa.gov/wp-content/uploads/2026/02/STR_CW_Procedures_Revision_48.pdf

The specified versions define the review; links may resolve to later revisions. Each component A–G has express entries from at least two laboratories. No examined passage expressly prescribes H.

The identified relative alternatives concern relatives of the compared person, not genotype distributions derived through conditioned references. Las Vegas wording quoted in the *Johnston* motion and opinion was available as judicial-record material and is not counted as a directly examined laboratory source.

## S5. *Johnston*: inspected sources and claim-to-record links

The article distinguishes information available at issuance, later review and admissibility litigation.

**Source conventions.** *Opinion* denotes the opinion’s narrative or conclusion; *Quoted* denotes its quotation or description of underlying material; *Submission* denotes a directly examined party or amicus submission; *Product* denotes vendor material outside the record. These labels identify the source inspected, not independent confirmation of the underlying events.

The opinion is ECF 224, March 30, 2025, reproduced at SPA1–SPA87 of DktEntry 19.1. “*Johnston* at” refers to its numbered pages; “Gov’t Br. at” to the government’s pagination. Transcript citations retain the transcript page references given in the opinion, with the abbreviation standardized to “Tr.” in the article and this Supplement. The underlying laboratory report, SOP exhibits, validation data and complete transcripts were not independently inspected.

Two amicus briefs supporting affirmance were examined: Legal Aid Society et al., December 2025, and Center for Integrity in Forensic Sciences et al., November 2025. They are not used for record facts. Citations are in §S9.

**Table S10. Claim-to-record links**

| Claim or issue | Source type | Location and treatment |
|---|---|---|
| Six-person household and relationships | Opinion | *Johnston* at 5 |
| Report issued August 30, 2021 | Opinion/Quoted | At 7, describing Report at 1695A–98A |
| Semen identified in eight areas | Opinion/Quoted | At 7; attributed to report |
| Two single-source profiles matching Mo; six mixtures | Opinion/Quoted | At 2, 7, 33–34 |
| Five three-contributor mixtures; stain 23 assigned four | Opinion/Quoted | At 33–36 |
| References from Mo, D and V only | Opinion/Quoted | At 7, 29–30 |
| Relationship questions and reference request | Quoted | At 30, email at 1845A |
| Analyst’s knowledge of bed use and request | Opinion/Quoted | At 30, Green Tr. at 152 |
| Request for expedited examination to assist with indictment | Quoted | At 29, request at 1785A; establishes the request, not independently that expedition occurred |
| Joint three- and four-person comparisons | Quoted | At 35–36, including Report at 1696A |
| Complainant-specific values | Opinion/Quoted | At 36, Report at 1697A |
| Summary with two unknowns in three-person alternative | Opinion | At 8; article Table 1 follows specific account at 36 |
| “Unknown” meant unrelated | Opinion/Quoted | At 8 n. 3, 36, 56 |
| Reported quintillion ceiling | Opinion/Quoted/Submission | At 36 n. 5; Gov’t Br. at 20, 64; descriptions differ |
| No hypotheses with half-siblings instead of or beside V | Opinion/Quoted | At 36–37, Green testimony |
| Untyped-relative function unvalidated at USACIL | Quoted/Submission | At 28, 36, 45, 60–62; Gov’t Br. at 13–14, 58–62 |
| References and possible outsourcing | Quoted/Submission | At 28–29, 72; Gov’t Br. at 13–14 |
| DFSC caution for mixtures involving biological relatives that cannot be deduced into individual contributors | Quoted/Submission | At 29, 39, 71; Gov’t Br. at 14, 49–50; the qualifier is retained when describing the procedure |
| Above-four contributor limit | Quoted | At 29 |
| Twenty-one loci | Opinion/Quoted | At 20 |
| No-extra-allele and no-additional-child-DNA arguments, including express rejection of fully masked child DNA | Quoted | At 13, quoting Government Opposition pp. 56–57, 66 |
| Claimed qualitative masked-child assessment | Submission | Gov’t Br. at 21–23, 50–51 |
| Stability of proportions | Opinion/Quoted/Submission | At 37; Gov’t Br. at 21–23, 50–51 |
| Kalafut’s authorship of a kinship study relied upon by the defense | Opinion | At 14 |
| Unrun third proposition may best explain data | Opinion/Quoted | At 44, Kalafut Tr. at 125 |
| Court’s “only way” description | Opinion | At 52; not a product-capability finding |
| “No one is talking about strangers” | Quoted | At 57, Oral Arg. Tr. at 46 |
| Household-alternative fit conclusion | Opinion | At 52, 57–59 |
| Government’s contrary fit argument | Submission | Gov’t Br. at 58–62 |
| Rules 702, 401 and 403 bases | Opinion | At 2–3, 51, 62–87; two independent Rule 702 grounds concerning validation of the relatives function and contributor-number methods, and an independent Rules 401/403 ground concerning assault-related versus innocent deposition by the same typed persons |
| Defense substitution and addition accounts | Submission/Opinion | Motion §VII.A; at 10–11, 57–62 |
| Court’s likely-fifth-contributor reading | Opinion/Quoted | At 15, 42–43, 74 |
| Government’s disagreement with that reading | Submission | Gov’t Br. at 54–55 |
| Later bed-sharing information | Opinion/Quoted | At 17–18, 74–76 |
| Government’s Rule 16 expert disclosure, including report and case file | Opinion | At 9; served September 10, 2024 |
| Court’s “1 in” wording | Opinion | At 36, 52, 59, 86; not attributed to report |
| *Gissantaner* quotation | Submission/Judicial | Gov’t Br. at 42; Sixth Circuit slip op. at 5–6; 990 F.3d 457, 462–63 |
| Three independent grounds for preclusion | Opinion | At 2–3, 51, 62–77, 77–87 |
| Serology challenge not decided | Opinion | At 87 |
| Full report’s qualification wording | — | Not reconstructed; no report-wide absence finding |
| Exact relationship answers before issuance | — | Not established by relied-upon passages |
| Vendor relative function and proportion-prior options | Product | STRmix V2.8 Operation Manual §§1.2, 3.3.5, 3.3.8 |

The record supports statements about specified comparisons not calculated, not a statement that relatives received no consideration. The article does not determine whether the claimed qualitative assessment was scientifically sufficient or legally admissible.

The appeal was argued March 23, 2026 and was pending as of November 17, 2026. No outcome is relied upon.

## S6. Computational availability

Computational materials are available at [deposit location]. They implement the models specified above and provide the calculation outputs underlying the article’s tables and Figure 1. The package documentation supplies the input-generation rule, environment, execution instructions and numerical checking records.

Table S1 is the authoritative printed frequency input. The specification of models, priors and conditioning in this Supplement defines the reported comparisons.

## S7. Scope-review record and report wording

### S7.1 Full record

The form expands article Table 4. It is comparison-specific; shared case information may be incorporated by reference. Completing the record requires no new calculation.

**Table S11. Technical-review scope record**

| Field | Entry | Function or basis |
|---:|---|---|
| 1 | Case, item and comparison identifier | Traceability |
| 2 | Information received: source, date, channel, locator | Case assessment and assumptions |
| 3 | Relevant questions: asked, not asked, answered, not supplied or unknown | Intake |
| 4 ◆ | Accounts; item connection and source | Proposed account-specific organization |
| 5 ◆ | Disposition per account | Proposed analytical-status organization |
| 6 ◆ | Alternative contributor and genotype source; substitution/addition; contributor number; conditioning; model; proposition level; quantity | Proposed comparison-specific specification |
| 7 | Consequential inference; “use not stated” where appropriate | Opinion and use |
| 8 | Features inviting broader reading: category, bound, cap, reference index, joint attribution or relatives output | Communicated scope |
| 9 | Existing qualification and location; whether it states this case’s status | Interpretation |
| 10 | Decision: existing wording sufficient; statement added; retained-result status stated; or status instead of number, with ground | Qualification and review |
| 11 ◆ | Reconsideration event, where applicable | Proposed follow-up connection |
| 12 | Disagreement, referral and resolution | Technical review |
| 13 | Analyst, reviewer, date | Confirmation |

◆ identifies the organizing entries proposed in article §5.2. Existing instruments support their functions but do not expressly prescribe the complete form. ANSI/ASB 186 §4.4.1(f), (h) supplies express case-record requirements for performed analyses and reasons for non-calculation for interpreted and compared profiles; it does not expressly prescribe a disposition for every case-connected account or the proposed statement beside the reported result. Its separate joint-association requirement in §4.2.6.2(c) is described in §S4.2.

### S7.2 Completion guidance

**Information and accounts.** Attribute disputed information without adopting it as fact. Distinguish “not asked,” “not supplied,” “unknown” and “none identified.” Record the item connection and consequential analytical distinction; relationship or a person’s name alone need not establish a distinct account.

**Dispositions.** Record acts and their locations:

- *LR evaluated and reported*: proposition pair and result location.
- *Evaluated and retained*: evaluation, reason and locator.
- *Qualitative assessment*: method, conclusion, limits and locator.
- *No LR calculated*: comparison and reason; may coexist with qualitative assessment.
- *No evaluation*: neither calculation nor other assessment performed for the distinction.
- *Not pursued on recorded case information*: information, source and date. This is not a DNA exclusion or a finding that the information is true and cannot rest on silence.

An account may have several dispositions. Do not merge substitution, addition or different genotype-distribution specifications merely because the same relative is involved.

**Decision and placement.** Identify the inference depending on the distinction without predicting an omitted LR’s direction or magnitude. A completed template may communicate status; a universal invitation or record locator alone may not. Put a triggered statement beside the affected result and carry its qualification with extracted or repeated results.

**Supportability and privacy.** A scope statement cannot cure an unsupported number. Status instead of a number rests on procedures and validation. An analytical class can identify someone in a small household; the form does not authorize reference collection or replace privacy review.

### S7.3 Worked situations

Apply all four conditions in article §5.1: case connection, uncommunicated status, insufficient existing qualification and consequential use.

**Table S12. Worked situations**

| Situation | Record and reporting consequence |
|---|---|
| Item-connected relatives; requested references missing; only unrelated LRs | Record omitted comparisons and other assessments; state scope if consequential and uncommunicated |
| Qualitative height review for added child; no pedigree LR | Record method, conclusion, limits and no-LR status; do not say no consideration |
| Relative LR retained | Identify evaluation, reason and locator; do not call it unperformed |
| Relative-of-POI calculation but account requires typed-parent conditioning | Record genotype-distribution distinction; the first does not dispose of the second |
| Additional unrelated contributor analyzed but account concerns child of assumed contributors | Record analysis accurately; do not call it pedigree-specific |
| Contributor number outside validated application | Report status and ground; qualification cannot support the number |
| Untyped unrelated adult co-user | Generic alternative may represent the person; missing reference alone need not trigger |
| Relative has room access but no identified item connection | Stipulated item-connection condition not met; reconsider on new information |
| Added child possible but only relevant inference is retained person’s contribution | Addition does not itself contest that contribution; assess configuration-related use |
| Account first raised after issuance | Date receipt; do not impute later knowledge retrospectively |
| Existing wording identifies missing references and unperformed comparison beside result | No duplicate statement needed if status is clear |
| Disputed allegation supplies connection | Attribute allegation; record acts without adjudicating it |

An explicit disposition completes the administrative record, not necessarily the analytical inquiry.

### S7.4 Model statements

Use only clauses accurately describing the work. Brackets identify template fields.

**No LR calculated**

> **Scope.** Case information logged at [record reference, date] identified [analytical class] as connected to this item. No LR was calculated for that account [as a substitute for the compared person] or [as an additional contributor]. The reported LR and its verbal equivalent do not evaluate that comparison. This statement supplies no LR result concerning that account.

**References requested but not received**

> **Scope.** References were requested for [number and analytical class], identified in case information logged at [record reference, date] as [connection to the item], and were not received before reporting. No LR was calculated with such a person [instead of the compared person] or [as an additional contributor]. The reported LR and its verbal equivalent do not evaluate those comparisons. This statement supplies no LR result concerning them.

**Qualitative assessment without the specified LR**

> **Assessment and scope.** [Identified method] was used to assess [identified feature], with the conclusion [qualified conclusion]. That assessment is recorded at [locator]. No LR was calculated under [identified comparison]. The reported LR is not a numerical evaluation of that comparison.

**Evaluation performed but retained**

> **Scope.** [Identified comparison] was evaluated under [propositions]. Its numerical result is not reported here because [analytical ground]. The evaluation, result and status are recorded at [locator] and remain subject to applicable disclosure. The reported LR is not the result of that separate evaluation.

**No numerical opinion supported**

> **Status.** The laboratory does not report a numerical opinion for this comparison because [identified supportability ground under its procedures and validation boundary]. The examination performed, comparisons not calculated, other assessments and retained calculations are identified at [locator]. Reconsideration will occur upon [specified event, where applicable].

## S8. Selected public-record corpus

This convenience corpus supports article §§4.1 and 6.1. It concerns LR wording quoted or described in public opinions, filings and a commission report, together with one laboratory report inspected directly. Selection through litigation and public release supports no prevalence estimate.

Twenty-one LR-era cases or matters were identified. Only the St. Louis County LR report was inspected directly from its own pages. None of the alternatives quoted in the corpus identified a relative or pedigree-derived person in the contested position; selective quotations do not establish what complete reports or case files contained.

**Table S13. Selected public-record corpus**

| Matter | Public source | Scope |
|---|---|---|
| *Commonwealth v. Butler* | No. J-A27044-25, Pennsylvania Superior Court, 2026 | Non-precedential opinion |
| *Commonwealth v. Foley* | 38 A.3d 882, Pennsylvania Superior Court, 2012 | Opinion |
| *Commonwealth v. Skundrich* | No. J-S22039-24, Pennsylvania Superior Court, 2024 | Non-precedential opinion |
| *Ghebrezghi v. State* | No. 2432, September Term 2016, Maryland Court of Special Appeals, 2018 | Unreported opinion |
| *Haggard v. State* | No. PD-0635-19, Texas Court of Criminal Appeals, December 9, 2020 | Opinion |
| *Harvin v. State* | No. 1951, September Term 2022, Maryland Appellate Court, 2024 | Opinion |
| *People v. Belle* | 2015 NY Slip Op 50663(U) | Opinion |
| *People v. Chartelain* | 2025 NY Slip Op 52168(U) | Opinion |
| *People v. Coke* | New York Appellate Division, 2025 | Appellate summary |
| *People v. Wakefield* | 38 N.Y.3d 367, 2022 | Opinion |
| *State v. Coleman* | 322 Neb. 731, 2026 | Opinion |
| *State v. Simmer* | 304 Neb. 369, 2019 | Opinion |
| *United States v. Anderson* | No. 4:21-cr-204; appeal No. 25-1223 | Judicial sources |
| *United States v. Gissantaner* | No. 1:17-cr-130, ECF 52; 990 F.3d 457 | Filing and opinion; one case |
| *United States v. Hart* | No. 18-cr-237 (TSC), ECF 84 | Filing |
| *United States v. Johnston* | ECF 224 and submissions identified in §S5 | Opinion and filings |
| *United States v. Lewis* | 442 F. Supp. 3d 1122, 2020 | Opinion |
| *United States v. Ortiz* | 736 F. Supp. 3d 895, 2024 | Opinion |
| *United States v. Rosario Lopez* | No. 3:20-cr-95, District of Connecticut, 2025 | Judicial source |
| Texas Forensic Science Commission complaint | Complaint No. 23.67, July 30, 2024 | Redacted final report |
| St. Louis County matter | DNA analysis report 14-D450, August 14, 2014 | Laboratory report directly inspected |

Three contextual non-LR reports are excluded from the count: Colorado Bureau of Investigation case D96-4153, January 15, 1997; Houston Forensic Science Center Amended Laboratory Report #5, November 3, 2015; and North Dakota State Crime Laboratory Supplemental DNA Laboratory Report CLD20-03858, December 10, 2020.

One LR quoted by a court does not establish that the report contained only one; an absent qualification in a quotation does not establish its absence from the report.

## S9. Supplementary references

References in the article apply where cited here, including ANSI/ASB Standard 186 (2026). The following identify additional sources cited in this Supplement.

AAFS Standards Board. (2021). Proposed Standard 041, *Formulating Propositions for Likelihood Ratios in Forensic DNA Interpretations*, ballot draft, unapproved.

Buckleton, J. S., Bright, J.-A., and Taylor, D. (eds). (2016). *Forensic DNA Evidence Interpretation*, second edition. CRC Press.

Colorado Bureau of Investigation. (2025). DNA 13.2, *STRmix Casework*, Revision 9; (2024) DNA Appendix A, *Report Writing*, Revision 13.

Curran, J. M., Triggs, C. M., Buckleton, J., and Weir, B. S. (1999). Interpreting DNA mixtures in structured populations. *Journal of Forensic Sciences* 44, 987–995.

Forensic Science Regulator. (2020). FSR-G-222, *DNA Mixture Interpretation*, Issue 3.

Idaho State Police Forensic Services. (2025). *Biology/DNA Quality Manual*, Revision 18, December 15, 2025.

Iowa Division of Criminal Investigation Crime Laboratory. (2025). *STRmix Basics for Stakeholders*, May 2025.

Montana Forensic Science Division. (2025). *STRmix Data Analysis and Interpretation*, Document 13337, Revision 1, December 9, 2025.

New York Crime Laboratory Advisory Committee and New York State Division of Criminal Justice Services. (2026). *Report Standardization Manual*. https://criminaljustice.ny.gov/forensic-lab-standardization (accessed November 17, 2026).

Scientific Working Group on DNA Analysis Methods. (2018). *Recommendations of the SWGDAM Ad Hoc Working Group on Genotyping Results Reported as Likelihood Ratios*, approved July 12, 2018.

Slooten, K. (2016). Distinguishing between donors and their relatives in complex DNA mixtures with binary models. *Forensic Science International: Genetics* 21, 95–109.

Taylor, D., Bright, J.-A., Buckleton, J., and Curran, J. (2014d). An illustration of the effect of various sources of uncertainty on DNA likelihood ratio calculations. *Forensic Science International: Genetics* 11, 56–63.

Texas Department of Public Safety. (2026). *Crime Laboratory Division Manual*, effective October 19, 2026; (2025) *Biology/DNA Manual*, effective December 16, 2025.

United States v. Johnston, No. 25-753, Brief of Amici Curiae The Legal Aid Society, National Association of Criminal Defense Lawyers, and New York State Association of Criminal Defense Lawyers in Support of Defendant-Appellee and Affirmance (2d Cir. Dec. 2025) (cited as Legal Aid Society et al. 2025).

United States v. Johnston, No. 25-753, Brief of Amici Curiae Center for Integrity in Forensic Sciences and 40 Scholars in Support of Defendant-Appellee and Affirmance (2d Cir. Nov. 2025) (cited as Center for Integrity in Forensic Sciences 2025).

U.S. Department of Justice. (2016). *Code of Professional Responsibility for the Practice of Forensic Science*.

U.S. Department of Justice. (2020). *Uniform Language for Testimony and Reports for Forensic Autosomal DNA Examinations Using Probabilistic Genotyping Systems*.

Virginia Department of Forensic Science. (2025). 210-D2021, *Forensic Biology Procedures Manual: STRmix System*, Revision 4.

Virginia Department of Forensic Science. *Forensic Biology Procedures Manual: Report Writing*, 210-D2018, Revision 17.

Cases and records in the selected public-record corpus are identified in Table S13. The *Johnston* opinion, defense motion and government appeal brief are identified in the article bibliography.