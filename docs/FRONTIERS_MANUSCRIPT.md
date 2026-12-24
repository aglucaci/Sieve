# Can public viromes bridge viral ecology and human health? A pre-specified, gated reanalysis of the settlement-versus-wild contrast

**Alexander G. Lucaci<sup>1</sup>\***

<sup>1</sup>Weill Cornell Medicine, New York, NY, United States

**\* Correspondence:**
Alexander G. Lucaci
agl4001@med.cornell.edu
ORCID: [0000-0002-6632-6156](https://orcid.org/0000-0002-6632-6156)

**Keywords:** One Health, metatranscriptomics, virome, spillover risk,
urbanization, Bayesian hierarchical model, data deposition, reproducibility

---

## Abstract

One Health virology is limited less by a shortage of sequence than by the
separation of sequence from the ecological context that gives it meaning.
Whether animals living alongside people carry more detectable viruses than
conspecifics in unmodified habitat is the simplest question at that
interface, with direct bearing on spillover risk, and published
metatranscriptomic surveys appear to answer it. We asked whether they can.
We pre-specified the estimand — the difference in per-library
virus detection probability between settlement and wild habitat,
standardized to a common sampling population — and built a pipeline that
refuses to estimate it unless the data distinguish three states: virus
detected, virus screened for and absent, and never screened at adequate
depth. Seven gates test this and six further conditions before any
model is fitted. Of twenty-four candidate deposits screened, five reached a
fitted model. Neither library-level deposit holds both arms of the target
contrast: one has no settlement arm, the other no wild arm, and each fails a
different critical gate — host overlap, at 29% of libraries in species
sampled at both poles against a 30% floor, and exposure, at 7 greenspace
libraries against a floor of 15. Fitted under an explicit override, neither
contrast is distinguishable from zero. Simulation at the larger deposit's
exact shape shows this was close to inevitable: at its own estimated effect
that design excludes zero in 25% of replicates, and no combination of library
count and host overlap we simulated reaches 80% power at that effect. Three
further deposits, published as habitat strata, carry the non-built arm the
others lack. Two exclude zero in opposite directions, neither surviving its
own restriction: one rests on a single pathogen with a known field reservoir,
the other on two genera detected in one arm only. The fifth holds both poles
within one host species and returns a null; the only specification excluding
zero treats its heterogeneous wild arm as homogeneous.
The binding constraint is deposit design — habitat labels at the sequencing
unit, and explicit negatives — not sample size or model choice.

---

## 1 Introduction

Virology's environmental, animal and human domains have accumulated data far
faster than they have accumulated the means to combine them. The consequence
is familiar in the One Health literature: viral diversity is catalogued in
one place, exposure and habitat in another, and the eco-epidemiological
questions that motivate both — where spillover pressure concentrates, which
interfaces deserve surveillance — are answered by argument across the gap
rather than by estimation within a single model. Systems virology has the
molecular resolution to trace lineages across species boundaries, but a
lineage trajectory becomes an ecological statement only when the libraries
carrying it also carry where the animal lived, what else was screened for,
and at what depth.

Environmental metatranscriptomics has shown what the integrated version looks
like. The urban and peri-urban RNA virus atlas assembled 2,922
metatranscriptomic samples across 102 cities in 31 countries, spanning
human-dense settings and their peri-urban surroundings, and recovered 54,945
RNA viruses of which 77% were previously unobserved, together with
host-association analyses identifying vertebrate- and pathogen-related viral
diversity (1). The reason that atlas can speak to an urban gradient at all is
a property of its design rather than of its scale: the exposure contrast was
a sampling variable from the outset, so every sequenced unit carries the
setting it came from.

Animal-host surveys are where the same gradient matters most for spillover,
and it is there that the joint is usually broken. Metatranscriptomic surveys
of wild and synanthropic mammals now routinely report hundreds of viral
lineages across hundreds of hosts, and routinely frame their findings in
terms of human proximity. The inferential step from such a survey to a
statement about habitat is rarely made explicit. It requires, at minimum,
that the deposit distinguish a virus that was looked for and not found from a
virus that was never looked for, that habitat be recorded at the unit the
sequencing was done on, and that the same host species be sampled on both
sides of the comparison.

These are not analytical preferences. A detection matrix that records only
positives cannot support a detection probability at all, because every
unobserved cell is simultaneously consistent with a true negative and with an
unscreened one; imputing zeros resolves that ambiguity by assumption rather
than by evidence. Nor are they satisfied by effort: no amount of sequencing
recovers a habitat label that was never published, and no model recovers a
denominator that was never recorded. They are properties of how a dataset was
deposited, fixed at deposition and unrecoverable afterwards.

We therefore built a pipeline that states its estimand first, then refuses to
estimate it unless seven pre-specified conditions hold, making the
requirements checkable in advance and refusable in public rather than
discovered during analysis and quietly accommodated. Applied to every
candidate deposit we could obtain, the gates do something more useful than
screening: they localize the break. Each failure names the specific joint
between ecological metadata and molecular data that was not made, and
quantifies how far the deposit is from making it.

The question we set out to answer was whether virus detection probability
differs between settlement and wild habitat. The question this article
answers is why, across the deposits currently available, that question cannot
yet be asked, and what would have to change at the point of deposition rather
than at the point of analysis for it to become answerable.

---

## 2 Materials and methods

All thresholds, priors, contrast declarations and gate bounds are declared in
configuration files rather than in code paths, so every quantity reported
below is reproducible from the repository (section 7). No threshold was
changed during this work.

### 2.1 Candidate screening and the registry

Candidate deposits were screened against a single decisive criterion, which
we refer to throughout as the three-state requirement: the data must
distinguish a virus detected, a virus screened for and absent, and a unit
never screened at adequate depth. A deposit that publishes only detections
cannot support a detection probability, because every unobserved cell is
consistent both with a true negative and with an unscreened one. Twenty-four
candidates were screened and recorded in a registry carrying, for each, its
status, the evidence retrieved, and the reason it did or did not proceed.
Five reached a fitted model; nineteen did not, each with a recorded reason.

### 2.2 Harmonization and the observation unit

For the two deposits published at sequencing-library resolution, the
observation unit is a library × viral-lineage-unit cell. A library is one
sequenced nucleic-acid preparation; a lineage unit is a viral taxon at the
resolution the deposit supports. Each cell takes one of three values:

**TABLE 1 |** The three-state response and how each state enters the model.

| State | Meaning | Enters the likelihood |
|---|---|---|
| Positive | Detection passing mapping-support thresholds | Yes, as 1 |
| Negative | Screened at adequate depth, not detected | Yes, as 0 |
| Unassessable | Never screened, or below the depth floor | No |

Unassessable cells never enter the likelihood and are never imputed as
zeros. The depth floor is 10<sup>6</sup> effective reads; cells below it are
unassessable regardless of what the deposit records.

### 2.3 Likelihood

For library *l* and lineage unit *v*, Y<sub>lv</sub> ~ Bernoulli(p<sub>lv</sub>) with

$$
\begin{aligned}
\mathrm{logit}(p_{lv}) &= \alpha + a_{f(v)} + a_v + \beta_U U_l + b_{h(l)} + \kappa_{h(l),f(v)} \\
 &\quad + c_{t(l)} + g_{r(l)} + s_{\mathrm{batch}(l)} + \gamma_D \log D_l + \gamma_N \log N_l + \gamma_T T_l + \boldsymbol{\theta}^\top E_l
\end{aligned}
$$

where $\alpha$ is the intercept, $a_{f(v)}$ and $a_v$ are viral family and
lineage varying intercepts, $\beta_U U_l$ is the habitat indicator,
$b_{h(l)}$ host species, $\kappa_{h(l),f(v)}$ a shrinkage-regularized
host × viral-family interaction, $c_{t(l)}$ tissue group, $g_{r(l)}$ and
$s_{\mathrm{batch}(l)}$ sampling site and sequencing batch, and the
remaining terms effective sequencing depth, pool size, standardized
collection time and supported site-level ecological covariates.

Depth enters as an estimated coefficient rather than a fixed offset, because
published RPM denominators are not identical across deposits and forcing
$\gamma_D = 1$ would assert a proportionality the data do not establish. The
host × family interaction is not decoration: without it, host-sharing
predictions are driven by overall differences in host and lineage detection
frequency rather than by lineage-specific host associations.

### 2.4 Priors and prior predictive checking

Continuous predictors are standardized on the modelled subset. The intercept
takes $\mathcal{N}(-3, 1.5)$, placing most prior mass on marginal detection
rates between roughly 0.1% and 30%, the range published viromes occupy;
$\beta_U$, $\gamma_D$ and $\gamma_N$ take $\mathcal{N}(0, 1)$; $\gamma_T$
and $\boldsymbol{\theta}$ take $\mathcal{N}(0, 0.5)$; varying-effect scales
take HalfNormal(1), with HalfNormal(0.75) for batch and HalfNormal(0.5) for
the host × family interaction. Detections are simulated under the priors
alone before any data are seen; a run warns if the implied marginal detection
rate falls outside 0.05%–35%, on the ground that priors implying implausible
virome prevalence are not weakly informative but wrong.

### 2.5 Model ladder and inference

Four models share one eligible-observation set, so predictive comparisons are
well defined: M0 adds viral identity, depth, pool size, time and batch; M1
adds host species and tissue; M2 adds site; M3 adds habitat and the
host × family interaction and is the primary habitat comparison. Two further
rungs are fitted only when their requirements are met — M4 when ecological
covariates cover enough modelled cells, M5 when a host phylogeny is supplied
— and an unmet requirement is recorded as a skipped model rather than
silently dropped. Models are compared by PSIS-LOO (2, 3).

Inference used PyMC with NUTS (4): four chains, 1,000 warmup and 1,000
post-warmup draws, target_accept 0.9, seed 20250101, with varying effects in
a non-centred parameterization. Convergence gates require $\hat{R} \le 1.01$
(5), bulk and tail ESS $\ge 400$, divergences below 0.5% of draws and
max-treedepth hits below 5%.

### 2.6 The estimand and its computation

The target estimand is the difference in per-library virus detection
probability between settlement and wild habitat, standardized by
g-computation (6, 7) to a common reference population at a new site and a new
sequencing batch, so that the contrast is not a comparison of the particular
places each arm happened to occupy. Posterior summaries are reported as the
mean with the 95% highest-density interval, together with the probability of
direction (8).

### 2.7 Quality gates

Seven gates run before any model is fitted: G1 identifiers, G2 biological
structure, G3 detection validity, G4 exposure, G5 host overlap, G6 sample
dependence and G7 viral classification. A critical failure stops the primary
model. Each gate compares a metric *m* against a declared bound
*m*<sub>0</sub> and reports not merely pass or fail but the relative margin,

$$
\delta = \frac{\max(0,\; m_0 - m)}{\lVert m_0 \rVert}
\quad\text{for a lower bound},
\qquad
\lVert m_0 \rVert = |m_0| \text{ if } m_0 \neq 0, \text{ else } 1,
$$

so that a gate missed by one point is distinguishable from one missed by
half. The denominator is guarded because one declared bound is exactly zero,
where a relative margin is undefined and the absolute shortfall is the
meaningful quantity. Gate G5, the fraction of habitat-classified libraries
belonging to host species sampled at both poles with at least two libraries
each, carries a floor of 0.30; it asks whether the contrast is
within-species at all, since a deposit that fails it compares different
animals rather than the same animals in different places.

A deposit that cannot reach the target estimand must declare its own nearest
estimable pair; an undeclared deposit is an error, never a silent fallback.
Gates G4 and G5 are evaluated against the declared pair.

### 2.8 Sensitivity analysis

Sensitivity spans prior variants (regularizing, tight, wide), lineage
resolutions (lineage, family, strict) and sample restrictions (overlap-only,
no-pools, drop-rare-lineages, depth-matched). A restriction leaving too
little data is reported as not estimable rather than omitted. Twenty-nine
variants were fitted across the five deposits.

### 2.9 A separate stratum-level model

Three deposits publish habitat strata rather than libraries. Their unit is an
animal screened for a pathogen, not a library carrying a lineage, and these
are different estimands over different denominators. They are therefore
fitted by a separate binomial model with a hierarchical pathogen intercept
and a habitat fixed effect, and are never pooled with the library-level
deposits. For one deposit the stratum random effect is integrated out by
21-node Gauss–Hermite quadrature, making the standardized probability a
deterministic function of the posterior. Published totals were reproduced
from the transcribed per-cell counts in every case, so each transcription is
checked rather than trusted.

### 2.10 Synthetic deposits

Synthetic deposits were generated at a known habitat effect to separate a
statement about a design from a statement about the world. None of these
estimates a real habitat effect. Two studies were run: a recovery study at
one deposit's exact shape across three known effects, and a design sweep
crossing library count with host overlap at the same three effects.

### 2.11 Ethical considerations

This work is a reanalysis of previously published and publicly deposited
data. No new animal sampling, no new sequencing and no human-subjects
research were undertaken. Ethical approval for the original collections rests
with the studies cited.

---

## 3 Results

Every posterior reported in this section for the two library-level deposits
was obtained by overriding a critical gate stop. We state this at the head of
the section rather than in a footnote: none of these intervals should be
cited as an estimate of a habitat effect, and the override is the reason the
numbers exist at all.

### 3.1 Neither library-level deposit holds the target contrast

Two deposits reached the modelling stage at library resolution (Table 2). He
et al. (9) sampled game animals across China; its habitat axis, read from the
`Living condition` column, is captivity — breeding farms against wild-caught
animals — and it contains no settlement arm. Xiang et al. (10) sampled
rodents in Wuhan and Shenzhen; its axis is urbanization, and it contains no
wild arm. The nearest estimable contrast was therefore declared per deposit:
agricultural versus wild for He, settlement versus greenspace for Xiang.

These two contrasts are not interchangeable with one another, and neither
substitutes for the target estimand. We report them side by side because a
one-deposit presentation would read as a study of one system rather than as
the feasibility comparison this is.

**TABLE 2 |** The two modelled library-level deposits, as harmonized.

| | He et al. (9) | Xiang et al. (10) |
|---|---|---|
| Declared contrast | agricultural vs wild | settlement vs greenspace |
| What it compares | captivity | urbanization |
| Libraries modelled | 206 (175 / 31) | 37 (30 / 7) |
| Cells modelled | 10,094 | 703 |
| Viral lineage units | 49 | 19 |
| Host species | 18 | 3 |
| Sequencing batches | 1 | 6 |
| Raw detection rate | 0.0187 | 0.1010 |
| QC verdict | **STOP** (G5) | **STOP** (G4) |

### 3.2 Both deposits fail a critical gate, for different reasons

He fails G5 (host overlap): 29.1% of habitat-classified libraries belong to
host species sampled at both poles, against a floor of 30%. It is a
one-point miss, but one meaning its habitat contrast rests substantially on
differences between host species rather than within them; only *Erinaceus
amurensis* and *Hystrix brachyura* appear on both sides. He also warns on G6,
having no sequencing batch variable at all, so a batch coinciding with
habitat could not be separated from a habitat effect.

Xiang fails G4 (exposure) on two counts: 7 greenspace libraries against a
floor of 15, and 66.2% of libraries carrying a classified habitat against a
floor of 70%. This is not a near miss. Xiang does clear G5 comfortably —
*Rattus norvegicus* and *R. tanezumi* carry 95.6% of its libraries — so its
contrast is genuinely within-species where He's is not. The two deposits fail
in complementary ways, and no combination of them repairs either, because
they measure different exposures (Figure 2).

### 3.3 Neither library-level contrast is distinguishable from zero

![Figure 1](figures/inline/Figure1.png)

**FIGURE 1 |** The result. **(A)** Standardized habitat contrasts for all
five deposits against zero. He, agricultural minus wild: 0.0045 (95% HDI
−0.0082, 0.0157), p<sub>direction</sub> 0.782. Xiang, settlement minus
greenspace: 0.0590 (−0.0120, 0.1268), 0.954. Sun, settlement minus
non-built: −0.0023 (−0.0056, −0.0000), 1.00. Guillebaud, settlement minus
non-built: 0.0439 (0.0265, 0.0608), 1.00. Dubrulle, settlement minus
non-built: −0.0417 (−0.1270, 0.0518), 0.895. The two library-level intervals
include zero, marked by the shaded band, and so does Dubrulle's; the
remaining two stratum deposits exclude it in opposite directions, and each is
undone by its own restriction — Sun's by dropping one pathogen,
Guillebaud's by keeping only the genus present at both poles. The effects
differ by about two orders of magnitude, so on the shared linear axis Sun's
interval is narrow enough to read from its printed value rather than its
width. **(B)** The seven quality gates against the two deposits that face
them, each failing cell carrying the value it reached and the bound it had to
clear. One red cell stops the primary model. The stratum deposits are
published tables and do not pass through the gates, which the panel states.
**(C)** Libraries by habitat level against the target estimand. No deposit
with libraries holds both arms of settlement versus wild; one stratum
deposit, Dubrulle's, does. **(D)** Cells surviving each harmonization step.
He goes from 24,378 source cells across 239 libraries to 20,188 assessable
cells across 206; Xiang from 2,380 across 68 to 1,575 across 45, and to 703
across 37 at lineage resolution. Habitat labelling is the lossy step in both.

Fitted under the override, the standardized differences are:

**TABLE 3 |** Standardized habitat contrasts for the two library-level deposits.

| Deposit | Exposed | Reference | Difference (95% HDI) | p<sub>dir</sub> | Odds ratio (95% HDI) |
|---|---|---|---|---|---|
| He (9) | 0.0222 (0.0177–0.0270) | 0.0177 (0.0074–0.0294) | **0.0045 (−0.0082, 0.0157)** | 0.782 | 1.45 (0.55, 2.59) |
| Xiang (10) | 0.1236 (0.0716–0.1889) | 0.0646 (0.0192–0.1186) | **0.0590 (−0.0120, 0.1268)** | 0.954 | 3.38 (0.50, 7.60) |

Both intervals contain zero. The Xiang point estimate is roughly thirteen
times He's and its interval roughly ten times wider; with 37 libraries and
703 cells the data constrain the answer weakly enough that a
three-and-a-half-fold odds ratio and no effect at all are both comfortably
supported.

![Figure 2](figures/inline/Figure2.png)

**FIGURE 2 |** Is the comparison admissible? The stratum deposits are named
in every panel rather than dropped: having no libraries, they can populate
none of them. **(A)** Site geography for every deposit that published
coordinates. Xiang's 68 sites are plotted; He publishes 239 sites with no
usable longitude or latitude, which the panel states. **(B)** The quantity
gate G5 tests: the share of each deposit's habitat-classified libraries
belonging to host species present at both poles with at least two libraries
each, against the 30% floor. He 29.1% over two species — a fail; Xiang 95.6%
over two — a pass. The panel reads the gate's own stored metrics, so it
cannot disagree with the gate it illustrates. **(C)** Effective sequencing
depth at each deposit's two poles. He: agricultural 18.07 M, wild 20.48 M.
Xiang: settlement 4.13 M against greenspace 13.79 M — the higher-detection
arm is the shallower one, so depth cannot be generating the observed
direction. **(D)** The exclusion waterfall for both deposits on a shared log
axis, source records through to assessable cells, libraries bracketed.

### 3.4 The larger deposit could not have detected its own estimate

A null result is a statement about a design as much as about the world. We
generated synthetic deposits at He's exact shape — 206 libraries, 49
lineages, 18 hosts, 10,094 cells, 60% host overlap and, generously, complete
screening — at three known habitat effects, fitting each with the same model
and priors (40 replicates per effect).

**TABLE 4 |** Recovery at He's shape. $\Delta$ is the standardized difference.

| True $\beta_U$ | True $\Delta$ | Posterior mean | Bias | 95% interval coverage | Excludes zero |
|---|---|---|---|---|---|
| 0.00 | 0.00000 | −0.036 | −0.036 | 95% | 5% (1–17%) |
| 0.35 | 0.00573 | 0.317 | −0.033 | 95% | **25% (14–40%)** |
| 0.70 | 0.01352 | 0.673 | −0.027 | 95% | 95% (83–99%) |

The estimator behaves. Coverage is 95% at all three effects against a nominal
95%, bias is under 0.04 on the logit and runs toward zero as the regularizing
prior implies it should, and at a true effect of exactly zero the interval
excludes zero 5% of the time. Nothing in the pipeline manufactures effects,
which is the precondition for reading anything else reported here.

The middle row is the finding. He's own fitted odds ratio of 1.45 corresponds
to $\beta_U \approx 0.37$, essentially the simulated 0.35. At that effect, in
a deposit of He's size and composition, this analysis excludes zero in **25%
of replicates** (95% interval 14–40%). The effect would have to be twice as
large on the logit before the design found it reliably.

He's interval is therefore not evidence that habitat does not matter; it is
what an adequately analysed but underpowered study produces when a moderate
effect is present. We are not reporting a failure to detect an effect. We are
reporting that a deposit of this size could not have detected the effect it
itself estimates, and that this was knowable before the model was fitted.
Xiang, with 37 libraries against He's 206, is further from that threshold.

### 3.5 What a deposit would have to look like

We swept library count and host overlap at the same three effects: 15, 30, 60
and 120 libraries per arm crossed with host overlap targeted at 29% (He's
realised value), 50% and 80%; 32 replicates per cell, 1,152 fits in all.
Overlap is targeted rather than set, and the realised means are 20%, 41% and
74%; gate G5's 30% floor passes 12%, 84% and 100% of deposits in the three
bands, which is the gate behaving as specified.

Three things follow. The false-positive rate is controlled across the whole
grid: at a true effect of zero no cell exceeds 9%, and every Wilson interval
covers 5%. An earlier sweep at 8 replicates appeared to show inflation at low
overlap; it did not survive replication, and we record that because it is the
kind of pattern a small simulation invents. Second, library count dominates
and host overlap modifies it: at an effect of 0.70 the move from 60 to 120
libraries per arm is worth more than any move in overlap, but at 120
libraries the three overlap bands separate cleanly — 62%, 78%, 91% — so
overlap is not free. This is the design meaning of gate G5.

Third, and least comfortable, **no cell in this grid reaches 80% power at an
effect the size of He's own**. The best, 120 libraries per arm at 80% overlap
— 240 libraries, more than He deposited — excludes zero in 34% of replicates
(20–52%). Adequate power at that effect needs a deposit larger than anything
in this grid, more lineages screened per library, or both. Eighty percent
power is reachable at twice the effect, and there the requirement is
concrete: roughly 120 libraries per arm at high host overlap, or 60 if
overlap is high and one accepts 75%. We state this plainly because it is the
most useful number here for anyone designing the next deposit, and because no
reanalysis of existing deposits could have produced it. Supplementary
Figure S3 plots the grid.

### 3.6 The one apparent positive was a sampler artefact

One ad hoc fit of the Xiang contrast at 500 post-warmup draws excluded zero:
0.0600 (0.0008, 0.1249). It is the single result in this project that would
have been publishable had we stopped checking, so we refitted the same
contrast over a grid of chain lengths and sampler seeds: 250, 500, 1,000 and
2,000 post-warmup draws per chain, four chains, six seeds each, 24 fits.

**None of the 24 fits excludes zero**, the six at 500 draws included (Figure
5D). The posterior mean lies between 0.0580 and 0.0621 in every one of them,
a spread of 0.004 across a sixteenfold range of chain length, while the lower
bound of the 95% interval ranges from −0.0154 to −0.0012 and is negative
throughout; at 500 draws it averages −0.0087 against the +0.0008 of the fit
first obtained. The convergence gates separate the grid cleanly: no fit at
250 draws passes, three of six pass at 500, and all six pass at 1,000 and at
2,000.

The exclusion was a property of one unconverged sampler run, not of the data,
and it was not even a reliable property of that chain length. What a longer
chain buys here is a resolved tail, not a different estimate.

A second near-positive survives and should be read the same way. Among the
prior variants, Xiang's wide prior ($\beta_U \sim \mathcal{N}(0, 2.5)$)
yields 0.0840 (0.0041, 0.1629), p<sub>dir</sub> 0.984 — the one row across
both library deposits whose interval excludes zero. An effect appearing only
under the weakest shrinkage is a statement about the prior, not the data.

### 3.7 Nothing available explains the estimates away, and nothing rescues them

![Figure 3](figures/inline/Figure3.png)

**FIGURE 3 |** How the estimate is built. **(A)** Unadjusted per-library
detection rates at each deposit's own poles. **(B)** The estimand itself:
each deposit's posterior for its standardized habitat difference after
g-computation to a common reference population at a new site and a new
sequencing batch. All five deposits appear, because the difference is the one
posterior every deposit has; mass on both sides of zero is an interval that
contains it. **(C)** The standardized contrast overall, in bold, then
re-expressed per viral family, grouped and ruled by deposit. Family rows are
one habitat coefficient evaluated at each family's baseline, not independent
tests, and share a p<sub>direction</sub> with their overall row. **(D)** The
model ladder by PSIS-LOO, each deposit scored against its own best rung,
because ELPD is on a different scale for each and a shared axis would invite
a comparison that means nothing. He: M0 −922.12, M1 −886.82, M2 −886.46, M3
−794.59. Xiang: M0 −184.45, M3 −182.10.

Every restriction that could be fitted leaves both estimates crossing zero
(Figure 4). Restricting to host species present at both poles — the
restriction answering He's G5 failure directly — moves neither estimate
materially (He 0.0065, Xiang 0.0583). Depth-matching does not change the
picture, which matters for Xiang in a specific way: its higher-detection arm
is the shallower one, so the depth confound runs against the observed
direction rather than producing it.

One restriction could not be fitted at all. No-pools is not estimable for
either deposit: all 239 He libraries and all 68 Xiang libraries are pools, so
nothing remains. We report this in its own panel rather than letting the
fitted rows imply coverage they do not have.

### 3.8 Model comparison separates place from habitat, for He only

For He, PSIS-LOO orders the ladder M3 (−794.59) ≫ M2 (−886.46) ≈ M1
(−886.82) ≫ M0 (−922.12). Host and tissue buy about 35 ELPD. **Site alone
buys 0.4; habitat plus host-by-family buys 91.9** (dse 12.7). The structure
in these data is therefore not simply geography. One M3 observation has
Pareto $\hat{k} > 0.7$ and the comparison should be read with that caveat.
He's M2 also fails convergence ($\hat{R}$ 1.0122) and is not interpreted.

For Xiang, M3 (−182.10) and M0 (−184.45) differ by 2.35 against a dse of
2.20 — barely one standard error, not distinguishable. With 703 cells, the
habitat model does not demonstrably outperform an intercept.

![Figure 4](figures/inline/Figure4.png)

**FIGURE 4 |** What could explain it away? **(A)** Every prior variant and
restriction that could be fitted, in all five deposits: 29 rows over 5
deposits, grouped and coloured by deposit. Each deposit is drawn against its
own habitat poles, so rows are comparable within a colour and not across one.
Among the library-level deposits all rows cross zero except Xiang's
wide-prior variant (0.0840, 0.0041–0.1629). Four of Sun's five rows sit left
of zero and exclude it; the exception drops hantavirus and crosses zero from
the other side (+0.000162, −0.000843 to +0.001233). Guillebaud's six rows
show the same shape more starkly: five sit right of zero and exclude it, and
the sixth — restricted to arenavirus, the one genus detected at both poles —
is −0.0036 (−0.0321, +0.0231) and crosses it. Dubrulle's six rows invert the
pattern: five sit left of zero and all five cross it, across every reading of
the wild pole. The sixth excludes zero (−0.0460, −0.0858 to −0.0049) and is
the one fit with the stratum random effect removed. **(B)** Overlap-only: He
0.0065 (−0.0087, 0.0202) over 4,851 cells; Xiang 0.0583 (−0.0098, 0.1248)
over 684 cells. **(C)** Depth-matched: He 0.0057 over 9,604 cells, Xiang
0.0706 over 304. **(D)** What could not be run: no-pools is not estimable for
either deposit, shown in its own panel so the rows above are not read as
covering it.

### 3.9 A third deposit has the missing arm, and one pathogen carries it

Sun et al. (11) report rodent pathogen screening across four habitat strata
in Shandong, 2012–2022, and is the only source located that publishes a
non-built arm with denominators. It is also one of only two in which the
third state is printed by the authors: the *Francisella tularensis* cell in
"other habitats" is a dash meaning no testing was conducted, carried here as
unassessable and dropped rather than read as a zero. Every total the paper
prints reproduces from its per-habitat cells.

Fitted at its own grain (27 assessable cells, one dropped), settlement minus
non-built is **−0.0023 (95% HDI −0.0056 to −0.0000023)**, p<sub>dir</sub>
1.00, converged at $\hat{R} = 1.00$. It is the only contrast in this work
whose interval excludes zero — by 2.3 × 10<sup>−6</sup> — and the sign is
negative, meaning detection is *lower* in settlement, the opposite of the
urbanization hypothesis.

The exclusion is entirely one pathogen. Dropping hantavirus gives **+0.00016
(−0.00084 to +0.00123)**, p<sub>dir</sub> 0.70. Hantavirus is 9.6% positive
(38/394) in farmland and forest against 0 of 90 in urban housing, and the
field-dwelling *Apodemus agrarius* carrying HFRS in this region is a known
field reservoir. This is a statement about one reservoir's habitat, not about
urbanization across pathogens (Supplementary Figure S4).

Two limits keep it out of the main analysis. The grain is a habitat stratum,
not a library, so these rows cannot enter the likelihood of section 2.3 and
must never be pooled with He or Xiang. And the non-built arm is "farmland,
forestland, etc." as a single published bucket, so agricultural and wild are
not separable.

### 3.10 A fourth deposit excludes zero, and pathogens found in one arm carry it

Guillebaud et al. (12) screened 750 rodents across urban, semi-urban and
rural trapping interfaces in Cambodia over a rainy and a dry season, for
three virus genera. Table 1 of that study gives positives against a stated
animal denominator in every cell, and nine of its eighteen cells are a
screened zero. Every total the paper prints independently reproduces from the
transcribed cells; the urban gap between the two reconciles at exactly five
co-infected animals.

Fitted at its own grain, with season in the model because the interfaces are
imbalanced across seasons in opposite directions, settlement minus non-built
is **+0.0439 (95% HDI +0.0265 to +0.0608)**, p<sub>dir</sub> 1.00, converged
at $\hat{R} = 1.00$ with bulk and tail ESS above 3,000. Taken at face value
this is the clear positive urbanization effect the literature expects, and
the only one in this work.

It does not survive the question Figure 2B asks of the library deposits.
Hantavirus was detected in 25 of 282 urban animals and in none of the 242
rural or 226 semi-urban ones; HEV-C in 14 of 282 urban and none elsewhere.
Arenavirus is the only genus present at both poles, and across them it is
flat: 7 of 282 in settlement (2.5%) against 5 of 242 in non-built (2.1%).
Restricted to it, the contrast is **−0.0036 (−0.0321 to +0.0231)**,
p<sub>dir</sub> 0.60 — a null. Every variant retaining a genus seen in only
one arm excludes zero; the one variant confined to the genus seen in both
does not.

This is the same failure as He's, one level down. Gate G5 asks whether a
habitat contrast rests on host species present at both poles, because a
species seen at one pole can only contribute a between-species difference. A
genus seen at one pole can only contribute a between-genus difference, and
here two of three genera are in that position. Arenavirus is in fact highest
in the semi-urban arm (27 of 226, 11.9%), which is neither pole, so the
gradient is not even monotone in the one genus that can be compared.

Three limits travel with the deposit: the stratum grain, as above; a targeted
assay, so a negative cell means negative *for that genus* and is silent about
every other lineage; and a non-built arm that is village and farmland rather
than wilderness.

### 3.11 A fifth deposit holds both arms, and returns a null

Every deposit above answers a question near the one posed, because each holds
one pole of settlement against wild and something adjacent to the other. One
deposit does not have that defect. Dubrulle et al. (13) trapped small mammals
across seven land-use types in northeastern Madagascar, from inside village
houses to semi-intact forest inside Marojejy National Park, and screened them
for an Anjozorobe-like hantavirus. The settlement arm is houses and the wild
arm is protected forest: both poles of the estimand, in one sampling frame.

The deposit also publishes the three states this work requires, without being
asked. Its Table S9 prints animals tested beside animals captured, so the 141
animals caught and never screened across eleven species are visible as
never-screened rather than folded into the negatives; for the one bat
captured and never screened, the authors print a dash rather than a zero.
Table S2 prints positives against a screened denominator for each habitat.
Those seven cells sum to 75 of 794, exactly the *Rattus rattus* line of Table
S9, so the habitat comparison is within a single host species present across
the entire gradient — the structural condition gate G5 exists to test, met
here rather than failed. The wild pole is a screened zero: no *R. rattus*
taken in semi-intact forest tested positive, over 52 animals.

Fitted at its own grain, settlement minus non-built is **−0.0417 (95% HDI
−0.1270 to +0.0518)**, p<sub>dir</sub> 0.895, converged at $\hat{R} = 1.00$
with bulk ESS 2,184 and 3 divergences in 12,000 draws. The interval includes
zero. The sign is negative: prevalence in villages (3 of 127) is lower than
in the non-built arm, the opposite of the direction the urbanization
hypothesis predicts, and the pattern the authors themselves report — this
hantavirus is commonest in agroforest and rice paddy, not in houses.

The model differs from the two stratum fits above in two ways the deposit
forces. There is no pathogen panel to shrink, one lineage having been
assayed, so the hierarchical intercept is replaced by a single one. And there
is a stratum-level random effect, which neither other fit needs: seven
published strata map onto three habitat classes, and the strata within a
class are not alike. The non-built arm runs 0 of 52 in semi-intact forest, 5
of 100 in secondary forest and 14 of 118 in brushy regrowth. Treating 0% and
11.9% as binomial noise around one rate would understate the uncertainty on
precisely the arm the contrast depends on.

That choice is not a matter of taste, and the sensitivity set is where it
shows. Five of six variants include zero, across every reading of what the
wild pole should mean: semi-intact forest alone, −0.0216 (−0.1244, +0.0651);
the two forested strata without regrowth, −0.0200 (−0.0889, +0.0457);
regrowth and park without secondary forest, −0.0513 (−0.1716, +0.0561); and
every human-modified habitat against forest, +0.0183 (−0.1206, +0.1551). The
sixth excludes zero: **−0.0460 (−0.0858, −0.0049)**, p<sub>dir</sub> 0.983.
It is the fit with the stratum random effect removed. The only specification
of this deposit producing a signal is the one denying the heterogeneity of
its own reference arm, and the variant is in the set so that this is visible
rather than argued.

Two limits travel with it, one sharper than anything the other deposits
impose. The assay is a targeted nested PCR for one hantavirus lineage, so
each negative cell is silent about every other lineage — one lineage is below
the threshold at which a lineage model is identified at all, which is why
this deposit is fitted as a prevalence contrast and never pooled. And no
covariate is adjusted for, because none can be: habitat, season, village, age
and sex are published as separate marginals of the same 794 animals, and no
cell of habitat by season or habitat by village appears anywhere. Prevalence
by village runs from 6.5% to 20%, a spread as wide as the habitat spread. If
the three villages differ in surrounding habitat, some of what this contrast
attributes to habitat belongs to village instead, and nothing published can
separate the two.

This is the deposit coming closest to answering the question, and the reason
it still cannot is no longer about habitat labels. It has both arms, one host
species across them, real denominators and an explicit third state. What it
lacks is breadth: one lineage, where the question is about virus detection in
general. The constraint has moved, but it has not lifted.

### 3.12 Model adequacy

![Figure 5](figures/inline/Figure5.png)

**FIGURE 5 |** Is the model itself trustworthy? **(A)** Convergence at the
configured settings, every model of every deposit: 9 fits, grouped by
deposit. He M0, M1 and M3 pass; He M2 fails on $\hat{R}$ 1.0122 against the
1.01 threshold despite clearing ESS, and is drawn in the failure colour.
Xiang M0 and M3 pass, Sun's single stratum model passes at $\hat{R}$ 1.0000,
and Guillebaud's passes at $\hat{R}$ 1.0000 with bulk and tail ESS above
3,000 — but only after refitting at 4,000 draws and target_accept 0.97; at
the Shandong settings it returned $\hat{R}$ 1.02 and a tail ESS of 69.
Dubrulle's passes at $\hat{R}$ 1.0000 with bulk ESS 2,184 and 3 divergences
in 12,000 draws. **(B)** Held-out calibration across five site-held-out folds
for He, in ten bins: predicted 0.0022–0.0888 against observed 0.0030–0.0921.
**(C)** Posterior predictive check — the weakest claim in the set, since it
reproduces data the model was fitted to. **(D)** The Xiang contrast refitted
at 250, 500, 1,000 and 2,000 post-warmup draws per chain, four chains, six
sampler seeds at each length, 24 fits. Every interval crosses zero; hollow
markers are the nine fits failing the convergence gates.

Held-out calibration tracks the diagonal for He across five site-held-out
folds (predicted 0.0022–0.0888 against observed 0.0030–0.0921). Xiang's
held-out performance is modest and honest about it: AUC 0.786, Brier 0.0744,
mean log-predictive density −0.2655 over 703 cells. Cross-validated scores
answer whether the model predicts detections at unseen locations; they do not
validate the causal reading of any habitat difference.

---

## 4 Discussion

The result of this work is a measurement about the literature rather than
about viruses. Two deposits that are, by the standards of the field,
unusually complete — both publish explicit negatives, both publish
per-library metadata — still cannot answer whether proximity to human
settlement is associated with virus detection. One lacks a settlement arm,
the other a wild arm, and each independently fails a pre-specified gate on
the contrast it can form. Three further deposits carry the non-built arm the
others lack, but two publish it only as an aggregate stratum, and the one
resolving it properly — down to protected forest, with a denominator and an
explicit third state behind every cell — screens a single viral lineage.

### 4.1 One failure, three mechanisms

Read as a One Health diagnosis rather than as five separate disappointments,
the pattern is consistent and specific. In every case the molecular layer is
adequate and the ecological layer is lost at the same joint: habitat is
recorded for the animal, and the sequencing unit is something else. Xiang's
libraries were pooled by species × origin × year, so the field-caught animals
survive in the pool composition but not as an arm. Xin et al. (14) placed its
two habitats at identical coordinates, so no spatial join can separate them
and the per-animal label was never published. Sun's farmland and forestland
are reported in one bucket. These are three different mechanisms producing
one failure: the exposure variable and the molecular measurement end up at
different levels of aggregation, and nothing downstream can put them back
together.

The contrast with environmental sampling is instructive precisely because the
molecular methods are the same. In the urban and peri-urban atlas (1) the
setting is attached to the sample because the sampling design made it so, and
the urban gradient therefore survives into every downstream analysis. Nothing
about metatranscriptomics forces the loss we document; what differs is
whether the exposure contrast was treated as a design variable at collection
or as descriptive metadata attached to an animal and later pooled away. Such
an atlas cannot substitute for the animal-host question — an environmental
sample has no host species, so the overlap condition deciding whether a
habitat contrast is within-species or between-species is not even defined for
it, and the estimand here is explicitly about animals. The point is narrower
and, we think, more useful: the design property making one tractable is the
one missing from the other, and it costs nothing at collection.

### 4.2 What would and would not fix this

**More sequencing would not.** Neither failure is a power failure in the
sense that more reads would resolve it: He's G5 failure is about which host
species were sampled where, and Xiang's G4 failure is about how many
libraries carry a habitat label. **A different model would not**, for the
same reason. The binding constraints are two properties of deposition.

First, **publish habitat at the sequencing unit**. Xiang's 66.2% habitat
coverage is not a sampling limitation; the labels exist per animal and are
lost in pooling, because libraries were pooled by species × origin × year and
habitat was never a pooling key. The most informative deposit we examined
(14) fails this completely: its design placed cages in two habitats at the
same coordinates, so no spatial join can recover the label, and the
per-animal label is simply not published. One table from those authors would
make that dataset usable for the target estimand.

Second, **publish the screened panel, not just the hits**. A matrix of
detections cannot distinguish absence from non-assessment. Both library
deposits here do better than that, and the difference is exactly what made
them analysable at all.

We also note a design asymmetry worth stating plainly: habitat contrasts
drawn across host species are not the same quantity as contrasts within them.
He's data support the former much more than the latter. Reporting a single
habitat effect from such a design, without the overlap diagnostic, would
attribute to habitat what is substantially a difference between badgers and
porcupines.

### 4.3 What a unified framework has to do

Calls for integration across the One Health domains usually ask for a model
spanning them. Our experience is that the model is not the scarce part. The
hierarchical structure needed to carry habitat, host, lineage, site, batch
and depth in one likelihood is standard, and it fitted and converged on every
deposit we gave it. What was scarce was any dataset whose metadata could be
joined to its own sequencing output at a common unit.

That suggests a different division of labour than the one usually proposed. A
unifying framework for systems virology is more useful as a *specification
with a refusal* than as a larger model: a statement of the estimand, the
three-state response making a detection probability well defined, and a set
of conditions checked before fitting, each reporting how far the data are
from meeting it. The gates here are one instance. Their value in this study
was not that they screened out bad data — it was that they said *where* each
deposit broke, in units a depositor can act on: 29% against a 30% floor, 7
libraries against 15, 66.2% labelled against 70%. A reviewer or a data
generator can read those numbers and know what to change.

We would make two concrete asks of the field, both cheap at deposition and
impossible afterwards. Publish habitat at the sequencing unit, not only at
the animal, and where pooling is unavoidable make habitat a pooling key so
the arms survive it. Publish the screened panel alongside the hits, so an
unobserved cell can be told from an untested one. Sun et al. (11) and
Dubrulle et al. (13) show the second is already achievable without a change
of assay or budget: Sun's single dash meaning "no testing was conducted", and
Dubrulle's column of animals tested printed beside animals captured, with a
dash for the one bat captured and never screened. In our registry of
twenty-four candidate datasets they are the only two places an author printed
the third state themselves, and both did it in a table rather than an
archive.

### 4.4 Limitations

Every posterior reported for the two library-level deposits was produced by
overriding a gate stop, and none should be cited as an estimate of a habitat
effect. He's effective depth is approximated from SRA post-QC spot counts
rather than reproducing the authors' normalization. Xiang's detection matrix
required a documented repair — 12 all-zero libraries reconstructed from the
authors' own statement that 56 of 68 libraries contained vertebrate-associated
viruses — recorded in the repository and reproducible. The family-level
contrasts in Figure 3C are one habitat coefficient evaluated at each family's
baseline, not independent tests, and share a single probability of direction.
Posterior predictive checks reproduce data the models were fitted to and are
the weakest evidence in the set. The three stratum deposits are fitted at a
different grain from the two library deposits, and the two groups are never
pooled; any comparison between them is a comparison of separate analyses, not
of a common estimate.

### 4.5 Conclusion

The honest summary of five deposits, nine model fits and twenty-nine
sensitivity variants is that we do not know whether virus detection differs
by habitat, and that the deposits available cannot tell us. Two of the five
converged contrasts excluded zero, and a third did so only before its sampler
had converged; none survives its own restriction. Sun's excluded zero on the
strength of a single pathogen whose field reservoir is well described.
Guillebaud's — the only positive one, and the only result here pointing the
way the literature expects — did so on the strength of two genera detected in
the urban arm and in no other; restricted to the one genus present at both
poles it is a null. Xiang's converged contrast includes zero, and it excluded
zero only in an ad hoc fit at 500 post-warmup draws. That the same structural
failure appears in a library deposit as a host-overlap failure and in a
stratum deposit as a pathogen-overlap failure is this article's point
arriving twice by different routes.

Dubrulle's deposit is the instructive case, because it has none of those
defects. It holds both poles of the estimand, compares within one host
species, publishes a denominator behind every cell and prints the third state
itself. Its contrast includes zero, and the one specification in which it
does not treats a wild arm running from 0% to 11.9% as homogeneous. A deposit
assembled to answer this question would look like that one with a
metatranscriptome in place of a single-lineage PCR; the remaining gap is
breadth of assay, not fragmentation of metadata. That is a narrower obstacle
than the one the other four document, and a more tractable one.

The nulls are not evidence of absence. At the larger deposit's own shape and
its own estimated effect, this analysis recovers that effect in a quarter of
replicates, so what we have are underpowered designs rather than informative
negatives. We think this is worth publishing, because the alternative —
overriding one gate, reporting 0.0590 with a probability of direction of
0.954 and framing it as suggestive evidence for an urbanization effect — was
available at every step and would have been wrong. Bridging viral ecology and
human health will take better-joined data before it takes better models, and
the gap is measurable today.

---

## 5 Data availability statement

All analysis code, gate thresholds, contrast declarations, priors and run
records are in the project repository, <https://github.com/aglucaci/Sieve>,
released under the MIT licence. The figure set is built in one pass over
every deposit, and every figure is accompanied by the source table it was
drawn from, so each reported quantity can be traced to the artifact it came
from rather than to the prose.

The five analysed deposits are public. He et al. (9): supplementary tables
mmc1 and mmc2, with SRA RunInfo for PRJNA793740 and PRJNA795267 supplying the
per-library depth. Xiang et al. (10): supplementary tables, with the
documented and justified repair of 12 all-zero libraries recorded in the
repository. Sun et al. (11): Table 1 of the published article, transcribed by
a script in the repository that reproduces every printed total. Guillebaud et
al. (12): Table 1, transcribed likewise; the preprint full text was used
because Europe PMC returns HTTP 500 for the published record and the two
carry the same table. Dubrulle et al. (13): supplementary Tables S2 and S9,
which also write their deposit's own sensitivity variants. The registry of
all twenty-four candidate datasets screened, including the nineteen that did
not reach a model and the recorded reason for each, is in the repository.

## 6 Ethics statement

Ethical review and approval were not required for this study. It is a
reanalysis of previously published, publicly deposited data; no new animal
sampling, no new sequencing and no human-subjects research were undertaken.
Ethical approval for the original collections rests with the cited studies.

## 7 Author contributions

AGL is the sole author and is responsible for the whole of the work. In
CRediT terms: conceptualization, methodology, software, formal analysis,
investigation, data curation, visualization, project administration, writing
of the original draft, and writing through review and editing. The author
read and approved the submitted version.

## 8 Funding

This work received no external funding. No grant, contract, fellowship or
commercial sponsorship supported the design of the study, the analysis, the
decision to publish, or the preparation of the manuscript. The deposits
reanalysed here are public and were obtained at no cost; the computation was
run on the author's own institutional hardware.

## 9 Conflict of interest

The author declares that the research was conducted in the absence of any
commercial or financial relationships that could be construed as a potential
conflict of interest.

## 10 Publisher's note

All claims expressed in this article are solely those of the author and do
not necessarily represent those of their affiliated organizations, or those
of the publisher, the editors and the reviewers. Any product that may be
evaluated in this article, or claim that may be made by its manufacturer, is
not guaranteed or endorsed by the publisher.

## 11 Supplementary material

The supplementary material for this article comprises four figures.
**Figure S1**, posterior cross-host connectivity, generated for both
library-level deposits. **Figure S2**, viral evolutionary structure, which
was not generated: neither deposit provides sequence data through the current
acquisition path, so the subworkflow's entry condition was never met, and the
page it produces states what is missing and the three conditions that would
produce it. It is included rather than omitted, because an analysis that did
not run is a result about the deposits and not an empty slot. **Figure S3**,
the design requirement, from synthetic data only. **Figure S4**, the Shandong
strata.

## References

1. Gao Z, Wu J, Lucaci AG, Ouyang J, Wang L, Ryon KA, et al. Diversity and distinctive characteristics of the global RNA virome in urban and peri-urban environments. *Nat Commun* (2026) 17(1):6397. doi: 10.1038/s41467-026-73605-z

2. Vehtari A, Gelman A, Gabry J. Practical Bayesian model evaluation using leave-one-out cross-validation and WAIC. *Stat Comput* (2017) 27:1413–32. doi: 10.1007/s11222-016-9696-4

3. Kumar R, Carroll C, Hartikainen A, Martin OA. ArviZ: a unified library for exploratory analysis of Bayesian models in Python. *J Open Source Softw* (2019) 4(33):1143. doi: 10.21105/joss.01143

4. Abril-Pla O, Andreani V, Carroll C, Dong L, Fonnesbeck CJ, Kochurov M, et al. PyMC: a modern, and comprehensive probabilistic programming framework in Python. *PeerJ Comput Sci* (2023) 9:e1516. doi: 10.7717/peerj-cs.1516

5. Vehtari A, Gelman A, Simpson D, Carpenter B, Bürkner P-C. Rank-normalization, folding, and localization: an improved R̂ for assessing convergence of MCMC. *Bayesian Anal* (2021) 16(2):667–718. doi: 10.1214/20-BA1221

6. Robins J. A new approach to causal inference in mortality studies with a sustained exposure period — application to control of the healthy worker survivor effect. *Math Model* (1986) 7(9–12):1393–512. doi: 10.1016/0270-0255(86)90088-6

7. Hernán MA, Robins JM. *Causal Inference: What If.* Boca Raton: Chapman & Hall/CRC (2020).

8. Makowski D, Ben-Shachar MS, Chen SHA, Lüdecke D. Indices of effect existence and significance in the Bayesian framework. *Front Psychol* (2019) 10:2767. doi: 10.3389/fpsyg.2019.02767

9. He W-T, Hou X, Zhao J, Sun J, He H, Si W, et al. Virome characterization of game animals in China reveals a spectrum of emerging pathogens. *Cell* (2022) 185(7):1117–1129.e8. doi: 10.1016/j.cell.2022.02.014

10. Xiang Z-F, Wang H, Yang F, et al. Metatranscriptomics reveals urbanization-driven divergence in rodent viromes and zoonotic risks in Chinese megacities. *Commun Biol* (2026) 9:1030. doi: 10.1038/s42003-026-10711-0

11. Sun Q, Liu Y, Han Y, Liu W, Cao X, Li B, et al. Rodent ecology and etiological investigation in China: results from vector biology surveillance — Shandong Province, China, 2012–2022. *China CDC Wkly* (2024) 6(36):911–7. doi: 10.46234/ccdcw2024.193

12. Guillebaud J, Nouhin J, Hul V, Hoem T, Yanneth N, Sim S, et al. Burden of rodent-borne viruses in rodents and zoonotic risk in humans in Cambodia: a descriptive and observational study. *Microbiol Spectr* (2026). doi: 10.1128/spectrum.01394-25

13. Dubrulle J, Kauffman K, Soarimalala V, Randriamoria T, Goodman SM, Herrera J, et al. Effect of land-use on hantavirus infection among introduced and endemic small mammals of Madagascar. *Ecol Evol* (2025) 15(4):e70914. doi: 10.1002/ece3.70914

14. Xin G, Wang D, Zhang X, Deng Z, Shi M. Infectome analysis of small mammals in Southern China reveals pathogen ecology and emerging risks. *Nat Commun* (2025) 16:11299. doi: 10.1038/s41467-025-66462-9
