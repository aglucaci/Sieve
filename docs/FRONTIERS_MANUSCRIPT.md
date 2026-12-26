# From viral discovery to ecological inference: evaluating the readiness of public virome data for One Health research

**Alexander G. Lucaci<sup>1</sup>\***

<sup>1</sup>Weill Cornell Medicine, New York, NY, United States

**\* Correspondence:**
Alexander G. Lucaci
agl4001@med.cornell.edu
ORCID: [0000-0002-6632-6156](https://orcid.org/0000-0002-6632-6156)

**Keywords:** One Health, metatranscriptomics, virome, inferential
readiness, spillover risk, Bayesian hierarchical model, data deposition,
study design

---

## Abstract

One Health virology is limited less by a shortage of sequence than by the
separation of sequence from the ecological context that gives it meaning.
Whether animals living alongside people carry more detectable viruses than
conspecifics in unmodified habitat bears directly on spillover risk, and
published metatranscriptomic surveys appear to answer it. We asked a prior question: do public animal
virome deposits support that inference at all, and what decides it? We
pre-specified the estimand — the difference in per-library-×-lineage virus
detection probability between settlement and wild habitat, standardized to a
stated reference population. The pipeline then refuses to estimate it unless
the data distinguish virus detected, virus screened for and absent, and never
screened at adequate depth. Gates test this and six further conditions before
fitting, separating structural shortfalls, which no model repairs, from
informational ones. Of
twenty-five candidates in a purposive survey, five reached a model. Neither library-level deposit holds both arms
of the target contrast — one lacks a settlement arm, the other a wild arm —
so both fail structurally there, and their fallback contrasts are
indistinguishable from zero. A ladder isolating habitat shows it buys
nothing predictive in the larger deposit (−0.3 ELPD) while host-by-family
structure buys +92.2. Simulation at that deposit's exact shape
shows the null was close to inevitable: at its own estimated effect the
design excludes zero in 25% of replicates, and no simulated design reaches
80% power there. Three further
deposits, published as habitat strata, carry the non-built arm the others
lack. One shows higher detection at urban interfaces, surviving the loss of
either contributing genus but averaging over genera whose effects span an
order of magnitude; one shows lower detection in settlement on the strength
of a single reservoir; the third holds both poles within one host species and
returns a null. Calibrating the gates against 864 simulated
designs shows host overlap predicts bias and power strongly but smoothly,
with no defensible cliff: such floors are margins to report, not stops. The binding constraint is deposit design: habitat
labels at the sequencing unit, and explicit negatives.

---

## 1 Introduction

Virology's environmental, animal and human domains have accumulated data far
faster than they have accumulated the means to combine them. The consequence
is familiar in the One Health literature: viral diversity is catalogued in
one place, exposure and habitat in another, and the eco-epidemiological
questions that motivate both — where spillover pressure concentrates, which
interfaces deserve surveillance (1, 2) — are answered by argument across the gap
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
diversity (3). The reason that atlas can speak to an urban gradient at all is
a property of its design rather than of its scale: the exposure contrast was
a sampling variable from the outset, so every sequenced unit carries the
setting it came from.

Animal-host surveys are where the same gradient matters most for spillover
(4), and it is there that the joint is usually broken. Unbiased
metagenomic sequencing has made such surveys routine (5), and they
now report hundreds of viral lineages across hundreds of hosts
(6, 7), framing their findings in terms of human proximity. The
expectation they are read against is explicit in the land-use literature:
zoonotic host diversity is higher in human-dominated ecosystems
(8), and the mammalian traits that predict spillover are themselves
associated with synanthropy (9). The inferential step from a
virome survey to a statement about habitat is nonetheless rarely made
explicit. It requires, at minimum,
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

This article is therefore organized around **inferential readiness** rather
than around a habitat effect. A dataset can be ready for one kind of claim
and not another: sequencing-ready, discovery-ready and
taxonomy-ready are not the same as ecological-inference-ready, and a deposit
that supports a confident statement about which viruses are present may
support none at all about where they are commoner. These are levels of
evidentiary support, not degrees of data quality, and nothing in a sequencing
run establishes the higher ones.

The question we set out to answer was whether virus detection probability
differs between settlement and wild habitat. The question this article
answers is the prior one: **to what extent do public animal virome deposits
support ecological inference of that kind, and which properties of study
design and data deposition decide whether such inference is possible?** The
habitat analyses below are the evidence for that answer rather than the
result in themselves — each is reported in full, with what it can and cannot
support, because a framework for deciding readiness is only worth as much as
the cases it is tested on. What would have to change is, throughout, a matter
of deposition rather than of analysis.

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
cannot support a detection probability at all, for the reason set out in
section 1. Twenty-five
candidates were screened and recorded in a registry carrying, for each, its
status, the evidence retrieved, and the reason it did or did not proceed.
Five reached a fitted model; twenty did not, each with a recorded reason.
Supplementary Table S1 gives all twenty-five with the fields that decided
each verdict, and is generated from the registry rather than maintained
separately, so it cannot drift from it.

The survey was purposive and iterative, **not an exhaustive systematic
review**, and we state this because it bounds what the results generalize to.
It ran in four passes, each beginning where the previous one stopped. The
first searched the virome literature with an explicit habitat or urbanization
axis, through Europe PMC and PubMed, extended by citation chaining. The
second chased the best remaining candidates from that literature for a
published library × lineage table rather than a species list. The third
turned, as it became clear that most virome habitat axes encode captivity
rather than settlement, to aggregate-evidence sources that publish a
denominator table instead of a detection matrix — which is how the three
stratum deposits entered. The fourth searched the land-use ecology literature
rather than the virome literature.

Eligibility was applied in a fixed order: a mammal host; a habitat or land-use
contrast that is published rather than inferred; a response distinguishing
detection from non-detection; and a retrievable artifact. A study failing the
third criterion was recorded rather than dropped, because an absent
denominator is itself one of this work's findings.

A fifth pass was added during revision, directed not at the habitat question
but at the reviewer's request for an independent validation deposit, and it
is reported separately in section 4.4 because it closed after the survey
proper. It identified one candidate, the PREDICT consortium's consensus PCR
release, and that candidate is the twenty-fifth; it is not among the five
fitted here.

Four limits bound the survey. It covers English-language sources only; it used
open-access and author-deposited artifacts only, with no paywalled
supplementary file purchased; searches ran to 19 December 2026, except the
fifth pass just described, which ran to 25 December 2026; and two
candidates are blocked by bot detection and were never screened, so their
verdicts are unknown rather than negative. **No original investigator was
contacted for unpublished metadata.** That last omission is the most
consequential, since several exclusions turn on a label the authors are likely
to hold, and it means our exclusion counts are an upper bound on what is
genuinely unrecoverable.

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
take HalfNormal(3), with HalfNormal(0.75) for batch and HalfNormal(0.5) for
the host × family interaction. Detections are simulated under the priors
alone before any data are seen; a run warns if the implied marginal detection
rate falls outside 0.05%–35%, on the ground that priors implying implausible
virome prevalence are not weakly informative but wrong.

The check is reported per deposit rather than as a configured intention. For
He the prior-implied marginal detection rate has median 12.2% with a central
95% interval of 0.7–47.7%; for Xiang, median 12.4% over 0.6–54.2%. Both pass
with no warnings. The priors are therefore weakly informative at the scale
these data occupy — the observed raw rates are 1.9% and 10.1% — and are not
concentrated near either of them.

A note on what the check does and does not establish. It constrains the
*marginal* detection rate, which is the quantity a wrong intercept prior
distorts most visibly, and $\beta_U \sim \mathcal{N}(0, 1)$ puts 95% of prior
mass on odds ratios between about 0.14 and 7.1. That is wide, and the
wide-prior variant in the sensitivity set ($\mathcal{N}(0, 2.5)$) exists
because even a weakly informative prior shrinks, and the one row in this work
whose interval excludes zero only under the weakest shrinkage (section 3.6)
is a reminder that the choice is doing some work.

### 2.5 Model ladder and inference

Four models share one eligible-observation set, so predictive comparisons are
well defined: M0 adds viral identity, depth, pool size, time and batch; M1
adds host species and tissue; M2 adds site; M3 adds habitat and the
host × family interaction and is the primary habitat comparison. Because M3
adds two terms at once, a further rung **M2H** — M2 plus habitat alone — is
fitted so that habitat's own contribution to predictive performance is
identified rather than confounded with the interaction's (section 3.8). Two
further
rungs are fitted only when their requirements are met — M4 when ecological
covariates cover enough modelled cells, M5 when a host phylogeny is supplied
— and an unmet requirement is recorded as a skipped model rather than
silently dropped. Models are compared by PSIS-LOO (10, 11).

Cells from one library are not independent (section 2.8), so a comparison
that holds out one cell at a time scores a term on an easier task than the
claim it supports: the held-out cell's own library stays in the training set,
represented by its other 48 cells. Every ladder is therefore scored a second
way, holding out a whole library at a time, by running PSIS over the
within-library sum of the pointwise log-likelihood. This needs no refitting —
it reuses the draws of the reported fits — and its diagnostic is the same
Pareto $\hat{k}$, which degrades when a cluster carries more weight than a
cell, so it is reported rather than assumed (section 3.8).

Inference used PyMC with NUTS (12): four chains, 1,000 warmup and 1,000
post-warmup draws, target_accept 0.9, seed 20250101, with varying effects in
a non-centred parameterization. Convergence gates require $\hat{R} \le 1.01$
(13), bulk and tail ESS $\ge 400$, divergences below 0.5% of draws and
max-treedepth hits below 5%.

### 2.6 The estimand and its computation

The likelihood is defined over library × lineage cells, so the estimand must
be too. Writing $Y$ for detection of a specified viral lineage in a library,
$U$ for habitat, $X$ for the library's host species, tissue, depth, pool size
and collection time, and $V$ for the viral lineage, the target is

$$\Delta \;=\; E_{(X,V)\sim Q}\Big[\,p\big(Y=1 \mid U=1, X, V\big)
   \;-\; p\big(Y=1 \mid U=0, X, V\big)\,\Big]$$

standardized by g-computation (14, 15), with site and batch effects integrated
over their fitted population distributions rather than held at an observed
level, so that $\Delta$ refers to a new site and a new sequencing batch and
not to the particular places each arm happened to occupy.

The reference distribution $Q$ is where a habitat contrast is made or lost,
so we state it explicitly rather than leaving it to the g-computation code.
$Q$ is the **empirical joint distribution of $(X, V)$ over the deposit's own
assessable cells, pooled across both habitat arms**. Three consequences
follow, and each is a choice that could have gone otherwise. Host species are
weighted by their realized frequency in the deposit, not equally, so a
species contributing most of the libraries dominates $\Delta$; weighting
hosts equally would answer a different question, about a hypothetical
balanced sampling frame that no deposit realizes. Viral lineages are likewise
weighted by their frequency among assessable cells, so $\Delta$ is an average
over the panel actually screened and is not comparable across deposits with
different panels. And standardization is over both arms pooled rather than
restricted to host species present at both poles — which is precisely why
gate G5 (section 2.7) is needed: when overlap is low, $\Delta$ is an average
taken partly over strata in which one arm is unobserved, and the model
supplies that arm by extrapolation. The overlap-restricted variant reported
in section 3.7 is the same estimand under a $Q$ confined to shared species,
and the gap between the two is the extrapolation's size.

$\Delta$ is a **detection probability per library × lineage cell**, and is
none of the following, though all five are often reported in the same
sentence in this literature. It is not individual infection prevalence: most
libraries here are pools, so a positive cell means at least one animal in the
pool, and the per-animal rate is not recoverable without a pool-size model
(section 4.4). It is not viral richness, which counts distinct lineages per
library rather than averaging a per-cell probability. It is not viral
abundance, which no deposit here reports on a common scale. It is not
transmission, which needs linked hosts or sequences and a direction. And it
is not spillover risk, which additionally requires human contact and
susceptibility that none of these deposits measures.

Posterior summaries are reported as the mean with the 95% highest-density
interval, together with the probability of direction (16). We report whether
an interval contains zero because that is the field's convention and makes
these results comparable with the literature, but we read it as a
convenience, not as a decision rule: a Bayesian posterior supports statements
about effects of a stated size, and the recovery analysis of section 3.4 is
the one that determines what this design could resolve.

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

so that a gate missed narrowly is distinguishable from one missed by half its
bound. The denominator is guarded because one declared bound is exactly zero,
where a relative margin is undefined and the absolute shortfall is the
meaningful quantity.

Each gate distinguishes two kinds of shortfall, and they do not get the same
response. A **structural** shortfall means the contrast is not identified:
a habitat pole with no libraries in it, no host species present at both
poles, or a response that cannot express non-detection. No model repairs
that, so it is a hard stop whatever the sample size. An **informational**
shortfall means the contrast is identified but the data are thin — few
libraries in a pole, low host overlap, incomplete habitat labelling. These
are reported as warnings with the quantity attached, and they are not stops,
because the imprecision they describe is already expressed in the posterior.

The numeric floors are informational, and we tested whether they earn their
place rather than asserting it. Using the 864-fit design sweep, which records
each synthetic deposit's realized host overlap beside the estimate the model
returned, overlap predicts estimator behaviour strongly: at a true effect of
0.35 on the logit, designs above the 0.30 floor recover it in 26% of
replicates against 8% below, and mean bias is −0.043 above against −0.116
below. The gate is measuring something real. But sweeping the floor from 0.10
to 0.80 shows the separation to be **smooth and without a knee** — the gap in
power between the two sides is 0.21 at a floor of 0.10, 0.18 at 0.30 and 0.19
at 0.45 — so no threshold in that range separates designs better than its
neighbours. Host overlap is a continuous quantity and behaves like one.

We draw the conclusion this implies rather than the one that flatters the
framework: a floor is a useful reported margin and a poor cliff. An earlier
version of this work stopped He's analysis at 29.1% overlap while a deposit
at 30.1% would have proceeded, and that distinction is not supported by
anything in the calibration. G4 and G5 therefore report informational
warnings carrying their own metrics, and reserve a hard stop for the
structural case. This reclassification is the reason the posteriors in
section 3 are reported as warned analyses rather than as gate overrides.

A deposit that cannot reach the target estimand must declare its own nearest
estimable pair; an undeclared deposit is an error, never a silent fallback.
Gates G4 and G5 are evaluated against the declared pair — and, separately,
against the target pair, where both library deposits fail structurally
because each is missing one of its arms.

### 2.8 Dependence within a library, and what a pool means

Cells from the same library are not conditionally independent in general:
they share sample quality, extraction efficiency, host condition and
run-level biases. In both library-level deposits this is absorbed, though not
by a term named for it. Each deposit has exactly one library per sampling
site — 206 libraries across 206 sites for He, 37 across 37 for Xiang — so
the site varying intercept $g_{r(l)}$ *is* a library-level random intercept,
and the 49 (He) or 19 (Xiang) cells of a library share it. No separate
library term is identifiable on top of it, and none is fitted.

That identity has a second consequence worth stating, because it is easy to
read the ladder wrongly without it. In these deposits "site" and "library"
are the same partition, so the 0.4 ELPD that site buys over host and tissue
(section 3.8) is what a library-level random intercept buys: between-library
heterogeneity beyond the measured covariates is small, and it is not
separable from geography in either deposit.

Pooling is a harder limit and is not repaired here. Every library in both
deposits is a pool, so a positive cell means at least one animal in the pool
carried the lineage, and the per-animal prevalence implied by that depends on
pool size and on within-pool correlation. Pool size enters the linear
predictor as $\gamma_N \log N_l$, which adjusts the comparison for differing
pool sizes, but it does not invert the pooled observation into an individual
prevalence. We therefore report $\Delta$ as a per-library-×-lineage detection
probability throughout and make no individual-level claim; a deposit of
single-animal libraries would be needed for that, and none of the five
provides one. The no-pools sensitivity variant is not estimable for either
deposit for the same reason (section 3.7).

### 2.9 Sensitivity analysis

Sensitivity spans prior variants (regularizing, tight, wide) and sample
restrictions (overlap-only, no-pools, drop-rare-lineages, depth-matched) for
the library-level deposits. For the stratum deposits it spans alternative
definitions of the habitat poles, alternative subsets of the screened panel
and, where the deposit supports them, season and model-specification
variants. A restriction leaving too
little data is reported as not estimable rather than omitted. Thirty-seven
variants were attempted across the five deposits: thirty-five were fitted and
two — no-pools on each library deposit — are reported as not estimable
(section 3.7).

The configuration also declares three alternative lineage resolutions
(lineage, family, strict). These were not fitted, and we record that here
rather than let the declaration imply a dimension of sensitivity the results
do not contain; every lineage-level result below is at the deposit's own
resolution.

### 2.10 A separate stratum-level model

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

### 2.11 Synthetic deposits

Synthetic deposits were generated at a known habitat effect to separate a
statement about a design from a statement about the world. None of these
estimates a real habitat effect. Two studies were run: a recovery study at
one deposit's exact shape across three known effects, and a design sweep
crossing library count with host overlap at the same three effects.

### 2.12 Ethical considerations

This work is a reanalysis of previously published and publicly deposited
data. No new animal sampling, no new sequencing and no human-subjects
research were undertaken. Ethical approval for the original collections rests
with the studies cited.

---

## 3 Results

One framing point governs this section. On the **target** estimand —
settlement against wild — both library-level deposits fail structurally:
He has no settlement arm and Xiang has no wild arm, so for that contrast
there is nothing to estimate and no model can supply it. Everything reported
below is therefore a *declared fallback* contrast, nearest to the target that
each deposit can reach, and the gates that fire on those fallbacks are
informational rather than structural: the contrast is identified, the data
are thin. The distinction is the one drawn in section 2.7 and it is
load-bearing, because a structural failure cannot be repaired by any amount
of data while an informational one is already expressed in the width of the
posterior.

### 3.1 Neither library-level deposit holds the target contrast

Two deposits reached the modelling stage at library resolution (Table 2). He
et al. (6) sampled game animals across China; its habitat axis, read from the
`Living condition` column, is captivity — breeding farms against wild-caught
animals — and it contains no settlement arm. Xiang et al. (7) sampled
rodents in Wuhan and Shenzhen; its axis is urbanization, and it contains no
wild arm. The nearest estimable contrast was therefore declared per deposit:
agricultural versus wild for He, settlement versus greenspace for Xiang.

These two contrasts are not interchangeable with one another, and neither
substitutes for the target estimand. We report them side by side because a
one-deposit presentation would read as a study of one system rather than as
the feasibility comparison this is.

**TABLE 2 |** The two modelled library-level deposits, as harmonized.

| | He et al. (6) | Xiang et al. (7) |
|---|---|---|
| Declared contrast | agricultural vs wild | settlement vs greenspace |
| What it compares | captivity | urbanization |
| Libraries modelled | 206 (175 / 31) | 37 (30 / 7) |
| Cells modelled | 10,094 | 703 |
| Viral lineage units | 49 | 19 |
| Host species | 18 | 3 |
| Sequencing batches | 1 | 6 |
| Raw detection rate | 0.0187 | 0.1010 |
| On the target estimand | **structural fail** (no settlement arm) | **structural fail** (no wild arm) |
| On the declared contrast | **warn** (G5, G6) | **warn** (G4) |

### 3.2 Both deposits warn, for complementary reasons

He warns on G5 (host overlap): 29.1% of habitat-classified libraries belong
to host species sampled at both poles, against a reported floor of 30%. An
earlier version of this analysis treated that as a stop. It is not one, and
the gate calibration of section 2.7 is why — overlap predicts bias and power
smoothly, so 29.1% and 30.1% do not differ in kind, and a deposit is not made
inadmissible by a tenth of a percentage point. What the number does mean is
that He's habitat contrast rests substantially on differences between host
species rather than within them; only *Erinaceus amurensis* and *Hystrix
brachyura* appear on both sides, and the estimate carries extrapolation
accordingly. He also warns on G6, having no sequencing batch variable at all,
so a batch coinciding with habitat could not be separated from a habitat
effect.

Xiang warns on G4 (exposure) on two counts: 7 greenspace libraries against a
floor of 15, and 66.2% of libraries carrying a classified habitat against a
floor of 70%. Both are thinness rather than invalidity, and both are visible
afterwards in the width of its interval. Xiang clears G5 comfortably —
*Rattus norvegicus* and *R. tanezumi* carry 95.6% of its libraries — so its
contrast is genuinely within-species where He's is not. The two deposits are
thin in complementary ways, and no combination of them repairs either,
because they measure different exposures (Figure 2).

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
remaining two stratum deposits exclude it in opposite directions. Sun's rests
on one virus and reverses when that virus is dropped; Guillebaud's survives
dropping either of its two urban-associated genera, but averages over genera
whose own effects range from −0.004 to +0.080. The effects
differ by about two orders of magnitude, so on the shared linear axis Sun's
interval is narrow enough to read from its printed value rather than its
width. **(B)** The seven quality gates against the two deposits that face
them, each shortfall carrying the value it reached and the bound it had to
clear. On each deposit's declared contrast every shortfall is informational
(G5 and G6 for He, G4 for Xiang), so none stops the primary model; on the
target contrast both deposits instead fail structurally, each missing one
arm entirely. The stratum deposits are
published tables and do not pass through the gates, which the panel states.
**(C)** Libraries by habitat level against the target estimand. No deposit
with libraries holds both arms of settlement versus wild; one stratum
deposit, Dubrulle's, does. **(D)** Cells surviving each harmonization step.
He goes from 24,378 source cells across 239 libraries to 20,188 assessable
cells across 206; Xiang from 2,380 across 68 to 1,575 across 45, and to 703
across 37 at lineage resolution. Habitat labelling is the lossy step in both.

Fitted on each deposit's declared contrast, with its informational warnings
recorded, the standardized differences are:

**TABLE 3 |** Standardized habitat contrasts for the two library-level deposits.

| Deposit | Exposed | Reference | Difference (95% HDI) | p<sub>dir</sub> | Odds ratio (95% HDI) |
|---|---|---|---|---|---|
| He (6) | 0.0222 (0.0177–0.0270) | 0.0177 (0.0074–0.0294) | **0.0045 (−0.0082, 0.0157)** | 0.782 | 1.45 (0.55, 2.59) |
| Xiang (7) | 0.1236 (0.0716–0.1889) | 0.0646 (0.0192–0.1186) | **0.0590 (−0.0120, 0.1268)** | 0.954 | 3.38 (0.50, 7.60) |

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
each, against the 30% reported floor. He 29.1% over two species — a warning,
and the quantity is the point rather than the verdict; Xiang 95.6% over two —
a pass. The panel reads the gate's own stored metrics, so it
cannot disagree with the gate it illustrates. **(C)** Effective sequencing
depth at each deposit's two poles. He: agricultural 18.07 M, wild 20.48 M.
Xiang: settlement 4.13 M against greenspace 13.79 M — the higher-detection
arm is the shallower one, so depth cannot be generating the observed
direction. **(D)** The exclusion waterfall for both deposits on a shared log
axis, source records through to assessable cells, libraries bracketed.

### 3.4 The larger deposit was unlikely to detect its own estimate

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

One feature of that simulation is generous to He and should be named: it
grants 60% host overlap and complete screening, where the deposit realizes
29.1% overlap. The design sweep of section 3.5 covers the low-overlap band
directly, and because He's thin arm — 31 wild libraries against 175
agricultural — is what binds, the comparable cell is about 30 libraries per
arm at that band. There, at a true effect of 0.35, the interval excludes zero
in **12.5% of replicates** (4.3–31.0%) and mean bias is −0.203, against 25%
and −0.033 in the idealized version. At 0.70 it is 25.0% (12.0–44.9%).
Recovery at He's realized overlap is therefore roughly half the idealized
figure and the bias six times larger, so **Table 4 is an upper bound on what
this deposit could have achieved**, not an estimate of it.

He's interval is therefore not evidence that habitat does not matter; it is
what an adequately analysed but underpowered study produces when a moderate
effect is present. We are not reporting a failure to detect an effect. We are
reporting that a deposit of this size was unlikely to detect the effect it
itself estimates — unlikely under the simulation's assumptions, which is a
statement about probability and not about impossibility — and that this was
knowable before the model was fitted.
Xiang, with 37 libraries against He's 206, is further from that threshold.

### 3.5 What a deposit would have to look like

We swept library count and host overlap at the same three effects: 15, 30, 60
and 120 libraries per arm crossed with host overlap targeted at 29% (He's
realized value), 50% and 80%; **24 replicates per cell, 864 fits in all**.
Overlap is targeted rather than set, and the realized means are 20%, 41% and
74%; the 30% reported floor is met by 12.5%, 83% and 100% of deposits in the
three bands.

Three things follow. The false-positive rate is controlled across the grid:
at a true effect of zero no cell exceeds 12.5%, which at 24 replicates is
three deposits and a Wilson interval covering 5%. An earlier sweep at 8
replicates appeared to show inflation at low overlap; it did not survive
replication, and we record that because it is the kind of pattern a small
simulation invents — a caution that applies to the cell-level rates here
too, since 24 replicates resolve a proportion only coarsely.

Second, library count dominates and host overlap modifies it. At an effect of
0.70, moving from 60 to 120 libraries per arm is worth more than any move in
overlap, but overlap is not free: at 60 libraries per arm the three bands run
58%, 71% and 92%, so the top band reaches adequacy where the bottom does not.
This is the design meaning of gate G5, and it is the reason the gate reports
overlap even though it no longer stops on it.

Third, **no cell in this grid reaches 80% power at an effect the size of He's
own.** The best, 120 libraries per arm at 80% overlap — 240 libraries, more
than He deposited — excludes zero in 62.5% of replicates (42.7–78.8%), and
the next best is 37.5%. Adequate power at that effect needs a deposit larger
than anything in this grid, more lineages screened per library, or both.

At twice the effect the requirement is concrete and reachable: 80% power
arrives at 60 libraries per arm with high overlap (91.7%, 74.2–97.7%) or at
120 per arm in any overlap band (95.8–100%). We state it plainly because it
is the most useful number here for anyone designing the next deposit, and
because no reanalysis of existing deposits could have produced it.
Supplementary Figure S3 plots the grid.

### 3.6 The one apparent positive was a sampler artefact

One ad hoc fit of the Xiang contrast at 500 post-warmup draws excluded zero:
0.0600 (0.0008, 0.1249). It is the single result in this project that would
have been publishable had we stopped checking, so we refitted the same
contrast over a grid of chain lengths and sampler seeds: 250, 500, 1,000 and
2,000 post-warmup draws per chain, four chains, six seeds each, 24 fits.

**None of the 24 fits excludes zero**, the six at 500 draws included (Figure
5D). The posterior mean lies between 0.0580 and 0.0621 in every one of them,
a spread of 0.004 across an eightfold range of chain length, while the lower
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
a comparison that means nothing. He: M0 −922.12, M1 −886.82, M2 −886.46,
M2H −886.80, M3 −794.59. Xiang: M0 −184.45, M3 −182.10. M2H is the rung
added to separate habitat from the host-by-family interaction: it sits
*below* M2, so the panel shows habitat alone buying nothing and the whole of
M3's advantage arriving with the interaction.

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

### 3.8 Habitat adds nothing predictive once host structure is in the model

For He, PSIS-LOO orders the ladder M3 (−794.59) ≫ M2 (−886.46) ≈ M1
(−886.82) ≫ M0 (−922.12). Host and tissue buy about 35 ELPD; site alone
buys 0.4.

M3 adds two things to M2 at once — the habitat term and the host-by-family
interaction — so the 91.9 ELPD between them cannot be credited to either.
We therefore fitted an intermediate rung, **M2H**, which is M2 plus habitat
and nothing else, for the sole purpose of separating them. The separation is
unambiguous:

**TABLE 5 |** What each term buys, He, PSIS-LOO over cells.

| Step | Term added | $\Delta$ ELPD |
|---|---|---|
| M0 → M1 | host, tissue | +35.30 |
| M1 → M2 | site | +0.36 |
| M2 → M2H | **habitat** | **−0.34** |
| M2H → M3 | **host × viral family** | **+92.21** |

Habitat contributes nothing to predictive performance — marginally less than
nothing — and the whole of the improvement is the host-by-family interaction.
This is a sharper statement than the habitat contrast alone supports. The
contrast says the posterior for a habitat difference includes zero; the
ladder says that knowing a library's habitat does not help predict detection
in it once host, tissue, site and the host-by-family structure are known.
What these data contain is host-virus association, not habitat.

One M3 observation has Pareto $\hat{k} > 0.7$ and the comparison should be
read with that caveat. He's M2 also fails convergence ($\hat{R}$ 1.0122) and
is not interpreted; M2H converged.

**The conclusion survives holding out whole libraries.** Scored over cells,
the ladder credits a term that captures within-library structure while that
library's other 48 cells remain in training, so the comparison above is run
again leaving out one of the 206 libraries at a time (section 2.5).

**TABLE 6 |** What each term buys, He, PSIS-LOO over libraries.

| Step | Term added | $\Delta$ ELPD |
|---|---|---|
| M0 → M1 | host, tissue | +34.85 |
| M1 → M2 | site | −0.25 |
| M2 → M2H | **habitat** | **−0.54** |
| M2H → M3 | **host × viral family** | **+93.47** |

Two of the four steps are unchanged in substance and one is sharpened.
Host and tissue still buy about 35, the host-by-family interaction still buys
over 90, and habitat still buys nothing — slightly less than nothing, and
slightly more so than before. The step that moves is site, from +0.36 to
−0.25, and the direction is the one section 2.8 predicts: site and library
are the same partition here, so holding out a library removes every
observation informing its site intercept, and a term that looked marginally
useful under cell-level scoring is correctly scored as useless. That is a
confirmation of the identity, not a contradiction of it.

The diagnostic degrades as expected and is reported rather than smoothed
over. No cell exceeds Pareto $\hat{k} = 0.7$ under cell-level scoring; under
library-level scoring 6 of 206 libraries do, at a maximum of 0.99, because a
library carries 49 cells of weight. The He comparison should be read as
robust to the grouping with that caveat attached. **Xiang's should not**: 7
of its 37 libraries exceed 0.7 with a maximum $\hat{k}$ of 1.11, so its
grouped figure (M0 −186.30, M3 −183.55, a difference of +2.75 against a
cell-level +2.35) is reported for completeness and carries little weight. It
does not change that deposit's reading, which was already that M0 and M3 are
not distinguishable.

For Xiang, M3 (−182.10) and M0 (−184.45) differ by 2.35 against a dse of
2.20 — barely one standard error, not distinguishable. With 703 cells, the
habitat model does not demonstrably outperform M0 — which is not an empty
model but one already carrying viral identity, depth, pool size, time and
batch. What Xiang's data fail to support is the *addition* of habitat and
host-by-family structure, not the claim that nothing predicts detection.

![Figure 4](figures/inline/Figure4.png)

**FIGURE 4 |** What could explain it away? **(A)** Every prior variant and
restriction that could be fitted, in all five deposits: 35 rows over 5
deposits, grouped and coloured by deposit. Each deposit is drawn against its
own habitat poles, so rows are comparable within a colour and not across one.
Among the library-level deposits all rows cross zero except Xiang's
wide-prior variant (0.0840, 0.0041–0.1629). Sun's seven rows separate the panel by
taxon: the virus-only row is −0.0024 (−0.0066, −0.0000019) and excludes
zero, the bacteria-only row is +0.0004 (−0.0022, +0.0033) and crosses it, and
the row dropping hantavirus crosses zero from the other side (+0.000162,
−0.000843 to +0.001233). Guillebaud's ten rows are per-genus and
leave-one-out fits: hantavirus-only (+0.0795) and HEV-C-only (+0.0413) each
exclude zero, all three leave-one-out fits exclude zero, and arenavirus-only
is −0.0036 (−0.0321, +0.0231) and crosses it — heterogeneity between genera,
not a failed restriction. Dubrulle's six rows invert the
pattern: five sit left of zero and all five cross it, across every reading of
the wild pole. The sixth excludes zero (−0.0460, −0.0858 to −0.0049) and is
the one fit with the stratum random effect removed. **(B)** Overlap-only: He
0.0065 (−0.0087, 0.0202) over 4,851 cells; Xiang 0.0583 (−0.0098, 0.1248)
over 684 cells. **(C)** Depth-matched: He 0.0057 over 9,604 cells, Xiang
0.0706 over 304. **(D)** What could not be run: no-pools is not estimable for
either deposit, shown in its own panel so the rows above are not read as
covering it.

### 3.9 A third deposit has the missing arm, and one virus carries it

Sun et al. (17) report rodent pathogen screening across four habitat strata
in Shandong, and theirs is the only source located that publishes a non-built
arm with denominators. It is also one of only two in which the third state is
printed by the authors: the *Francisella tularensis* cell in "other habitats"
is a dash meaning no testing was conducted, carried here as unassessable and
dropped rather than read as a zero. Every total the paper prints reproduces
from its per-habitat cells.

The published panel is **not virological**, and this governs how the deposit
is read. Of its seven agents, two are viruses — hantavirus and Dabie
bandavirus — and five are bacteria: *Leptospira interrogans*, *Rickettsia
typhi*, *Orientia tsutsugamushi*, *Anaplasma phagocytophilum* and
*Francisella tularensis*. A contrast fitted over the whole panel estimates a
pathogen-detection association and not a virome one, so the virus-only
contrast is reported as this deposit's result and the whole-panel fit is kept
only as the comparison that shows what pooling does.

Fitted to the two viruses (8 assessable cells), settlement minus non-built is
**−0.0024 (95% HDI −0.0066 to −0.0000019)**, p<sub>dir</sub> 1.00, converged
at $\hat{R} = 1.00$. The sign is negative, meaning virus detection is *lower*
in settlement, the opposite of the urbanization hypothesis. The whole-panel
fit is almost identical at −0.0023 (−0.0056, −0.0000023), and the
**bacteria-only fit is a null** at +0.0004 (−0.0022, +0.0033),
p<sub>dir</sub> 0.69. Pooling the bacteria in was therefore diluting the
estimate rather than producing it — but it was also answering a different
question, which is the reason the virus-only row is the one reported.

Within the viruses, the result is one virus. Dabie bandavirus is a screened
zero in every habitat, so it carries no habitat information, and the contrast
is hantavirus: 9.6% positive (38/394) in farmland and forest against 0 of 90
in urban housing. The field-dwelling *Apodemus agrarius* carrying HFRS in
this region is a known field reservoir, so this is a statement about one
reservoir's habitat rather than about urbanization across viruses
(Supplementary Figure S4). It is a real association in a screened comparison,
not an artifact; what it is not is a general urban effect.

One further feature of the source bears directly on this result and we
report it rather than passing it on. The study's capture table and its
testing table do not share a denominator. Summed across species, captures
are 2,047 in rural residential areas, 1,014 urban, 1,028 key industries and
**56 in "other habitats"** — 4,145 in all — while the hantavirus row screens
1,305, 90, 959 and **394** respectively, 2,748 in all. Three habitats screen
fewer animals than were caught, which is ordinary. The non-built arm screens
**seven times more animals than the capture table records for it**, which is
not. We cannot reconcile the two from what is published; the most likely
explanation is that the tables cover different periods or group habitats
differently, and nothing in the paper states which.

This matters because the non-built arm is the arm carrying the result: the 38
hantavirus positives behind the negative contrast are counted against that
394. We have transcribed the testing table as published, every total of which
reproduces, and we report the contrast from it — but a denominator we cannot
reconcile with the same paper's capture table is a weaker footing than the
reproducing totals alone suggest, and this deposit's result should be read
with that attached.

Four limits therefore keep it out of the main analysis. The grain is a
habitat stratum, not a library, so these rows cannot enter the likelihood of
section 2.3 and must never be pooled with He or Xiang. The non-built arm is
"farmland, forestland, etc." as a single published bucket, so agricultural
and wild are not separable. A two-virus targeted panel is silent about every
lineage it does not assay. And the arm the contrast depends on has a
denominator we cannot reconcile with the paper's own capture table.

### 3.10 A fourth deposit excludes zero, and two of its three viruses carry it

Guillebaud et al. (18) screened 750 rodents for three virus genera across
urban, semi-urban and rural trapping interfaces in Cambodia, over a rainy and
a dry season. Table 1 of that study gives positives against a stated
animal denominator in every cell, and nine of its eighteen cells are a
screened zero. Every total the paper prints independently reproduces from the
transcribed cells; the urban gap between the two reconciles at exactly five
co-infected animals.

Fitted at its own grain, with season in the model because the interfaces are
imbalanced across seasons in opposite directions, settlement minus non-built
is **+0.0439 (95% HDI +0.0265 to +0.0608)**, p<sub>dir</sub> 1.00, converged
at $\hat{R} = 1.00$ with bulk and tail ESS above 3,000. This is a positive
urbanization effect of the kind the literature expects, and it is the one
such result in this work.

**It survives the restrictions we can put to it**, which an earlier version
of this analysis wrongly concluded it did not. Every genus here was screened
in every arm — the denominators are 282 settlement, 226 semi-urban and 242
non-built animals for all three — so a genus detected in one arm only is a
statement about its distribution and not a gap in screening. Restricting to
genera detected at both poles would condition on the response, dropping
exactly those genera whose habitat association is strongest, and we do not
treat such a restriction as the valid contrast.

The per-genus and leave-one-out fits (Table 7) show what the pooled estimate
rests on. Hantavirus and HEV-C each carry a positive association on their
own, and dropping either one leaves the pooled contrast excluding zero;
dropping hantavirus, the largest single contributor, still gives **+0.0217
(+0.0029, +0.0404)**. Both seasons are positive separately. The association
is therefore not an artifact of one genus.

**TABLE 7 |** Guillebaud per-genus and leave-one-out contrasts (settlement
minus non-built).

| Fit | Difference (95% HDI) | p<sub>dir</sub> | Excludes zero |
|---|---|---|---|
| All three genera (primary) | +0.0439 (+0.0265, +0.0608) | 1.000 | yes |
| Hantavirus only | +0.0795 (+0.0468, +0.1143) | 1.000 | yes |
| HEV-C only | +0.0413 (+0.0168, +0.0690) | 0.9998 | yes |
| Arenavirus only | −0.0036 (−0.0321, +0.0231) | 0.602 | no |
| Leave out hantavirus | +0.0217 (+0.0029, +0.0404) | 0.991 | yes |
| Leave out HEV-C | +0.0410 (+0.0188, +0.0640) | 0.9998 | yes |
| Leave out arenavirus | +0.0645 (+0.0430, +0.0865) | 1.000 | yes |

What the table does show is **strong between-genus heterogeneity**. Hantavirus
(25 of 282 settlement, 0 of 242 non-built) and HEV-C (14 of 282, 0 of 242)
are sharply urban-associated; arenavirus is flat across the poles (7 of 282,
2.5%, against 5 of 242, 2.1%) and is in fact highest in the semi-urban arm
(27 of 226, 11.9%), so its gradient is not monotone. A single pooled habitat
coefficient averages over genera whose effects range from −0.004 to +0.080,
and under that spread the pooled number is a summary of a mixture rather than
a common effect. The defensible statement is that **urban trapping interfaces
in this study carry higher detection for two of three screened genera, and
the pooled coefficient should not be read as a general urbanization effect
across viruses.**

Three limits travel with the deposit: the stratum grain, so these rows cannot
enter the likelihood of section 2.3 and are never pooled with He or Xiang; a
targeted assay of three genera, so a negative cell is silent about every
other lineage; and a non-built arm that is village and farmland rather than
wilderness, which makes this a within-rural-to-urban gradient rather than the
settlement-versus-wild contrast the estimand names.

### 3.11 A fifth deposit holds both arms, and returns a null

Every deposit above answers a question near the one posed, because each holds
one pole of settlement against wild and something adjacent to the other. One
deposit does not have that defect. Dubrulle et al. (19) trapped small mammals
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
zero. One naming point, since this deposit is the only one where the two
differ: "non-built" here pools brushy regrowth, secondary forest and
semi-intact park forest, so this is **not** the settlement-versus-protected-
forest contrast. That narrower comparison — houses against semi-intact forest
inside Marojejy alone, which is the closest any deposit comes to the target
estimand's wild pole — is the first sensitivity variant below, at −0.0216
(−0.1244, +0.0651). Both include zero, and we report the pooled one as
primary because the 52 animals behind the protected-forest arm are too few to
carry the contrast on their own. The sign is negative: prevalence in villages (3 of 127) is lower than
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
configured settings, every model of every deposit: 10 fits, grouped by
deposit. He M0, M1, M2H and M3 pass — M2H at $\hat{R}$ 1.0001 with bulk ESS
4,590 and 1 divergence in 4,000 draws; He M2 fails on $\hat{R}$ 1.0122
against the 1.01 threshold despite clearing ESS, and is drawn in the failure
colour.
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
the pattern is consistent and specific. Unbiased metagenomic sequencing has
made the molecular layer the reliable one (5), and in every case here it is
adequate while the ecological layer is lost at the same joint: habitat is
recorded for the animal, and the sequencing unit is something else. Xiang's
libraries were pooled by species × origin × year, so the field-caught animals
survive in the pool composition but not as an arm. Xin et al. (20) placed its
two habitats at identical coordinates, so no spatial join can separate them
and the per-animal label was never published. Sun's farmland and forestland
are reported in one bucket. These are three different mechanisms producing
one failure: the exposure variable and the molecular measurement end up at
different levels of aggregation, and nothing downstream can put them back
together.

The contrast with environmental sampling is instructive precisely because the
molecular methods are the same. In the urban and peri-urban atlas (3) the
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

**More sequencing would not**, for these deposits as they stand. Neither
shortfall is one more reads would resolve: He's overlap warning is about
which host species were sampled where, and Xiang's exposure warning about how
many libraries carry a habitat label. **A different model would not**, for
the same reason — the ladder of section 3.8 is explicit that habitat buys
nothing predictive in He once host structure is known, so the limitation is
not a mis-specified likelihood.

We state the scope of that claim rather than letting it run. It is a
statement about **the deposits we examined and the acquisition path we
used**, not a law about public virome data. Two routes we did not take could
each change a verdict. Raw reads are public for both library deposits and
could be reprocessed against a standardized viral reference panel, which
would reconstruct screened non-detections independently of what the authors
chose to tabulate. And no original investigator was contacted; several
exclusions turn on a label the authors are likely to hold, the clearest being
(20), where one table would make the deposit usable. A defensible summary is
therefore narrower than the one we first wrote: *within the datasets and
acquisition methods evaluated here, missing or incompatible ecological
metadata, incomplete screening information and limited sampling overlap
constrained habitat-associated inference more strongly than the choice of
statistical model.* The binding constraints we did meet are two properties of
deposition.

First, **publish habitat at the sequencing unit**. Xiang's 66.2% habitat
coverage is not a sampling limitation; the labels exist per animal and are
lost in pooling, because libraries were pooled by species × origin × year and
habitat was never a pooling key. The most informative deposit we examined
(20) fails this completely: its design placed cages in two habitats at the
same coordinates, so no spatial join can recover the label, and the
per-animal label is simply not published. One table from those authors would
make that dataset usable for the target estimand.

Second, **publish the screened panel, not just the hits**. A matrix of
detections cannot distinguish absence from non-assessment. Both library
deposits here do better than that, and the difference is exactly what made
them analysable at all.

We also note a design asymmetry worth stating plainly: habitat contrasts
drawn across host species are not the same quantity as contrasts within them.
He's data support the former much more than the latter. This is not a
hypothetical confound: host traits are among the strongest known predictors
of which mammals carry which viruses (9), so a contrast drawn across species
is drawing on exactly the axis that literature says dominates. Reporting a
single habitat effect from such a design, without the overlap diagnostic,
would attribute to habitat what is substantially a difference between badgers
and porcupines.

### 4.3 What a unified framework has to do

Calls for integration across the One Health domains usually ask for a model
spanning them, and the case for integrating them is made on the strength of
where emerging disease is expected to arise (1, 2). Our experience is that
the model is not the scarce part. The
hierarchical structure needed to carry habitat, host, lineage, site, batch
and depth in one likelihood is standard, and it fitted on every deposit we
gave it, converging everywhere but one rung of one ladder (He's M2, $\hat{R}$
1.0122, which is reported and not interpreted). What was scarce was any dataset whose metadata could be
joined to its own sequencing output at a common unit.

That suggests a different division of labour than the one usually proposed. A
unifying framework for systems virology is more useful as a *specification
with a refusal* than as a larger model: a statement of the estimand, the
three-state response making a detection probability well defined, and a set
of conditions checked before fitting, each reporting how far the data are
from meeting it. The gates here are one instance.

The organizing idea such a specification needs is **inferential readiness**,
and the central claim of this article is that readiness is a property of a
dataset *relative to a question*, not a single axis of quality. A deposit may
be ready for discovery — what viruses are here — and not for ecological
inference — where are they commoner — and the gap between those is not
closed by sequencing more deeply, since it consists of joins that were never
made. Evolutionary and transmission inference sit further up again, each
adding its own requirement: sequences at the unit of analysis for the first,
linked hosts and a direction for the second. Spillover inference sits higher
still, and the pathway framework naming its requirements — exposure, contact,
susceptibility — makes plain how far above a detection matrix it lies (4);
none of the five deposits measures any of the three. Our own evolutionary subworkflow
did not run for exactly this reason, and we report that as a readiness
finding rather than an omission.

Stated that way, the framework is not specific to viromics. The same
structure — declare the estimand, define the three-state response, check
identifiability before fitting, report margins rather than verdicts — applies
wherever a detection assay is read as an ecological measurement: wastewater
surveillance, pathogen screening panels, microbiome studies. What we claim
here is the demonstration, on one question and five deposits, not the general
result.

The gates' value in this study was not that they screened out bad data — it
was that they said *where* each deposit broke, in units a depositor can act
on: 29% overlap where 30% is the reported floor, 7 libraries against 15,
66.2% labelled against 70%. The
numbers matter more than the verdicts, which is why the gates now report them
as margins rather than spending them on a pass-or-fail call. A reviewer or a data
generator can read those numbers and know what to change.

Both asks of section 4.2 are cheap at deposition and impossible afterwards,
and to the first we would add a rider: where pooling is unavoidable, make
habitat a pooling key, so the arms survive it. Sun et al. (17) and
Dubrulle et al. (19) show the second is already achievable without a change
of assay or budget: Sun's single dash meaning "no testing was conducted", and
Dubrulle's column of animals tested printed beside animals captured, with a
dash for the one bat captured and never screened. In our registry of
twenty-five candidate datasets they are the only two places an author printed
the third state themselves, and both did it in a table rather than an
archive.

### 4.4 Limitations

Every posterior reported for the two library-level deposits is a declared
fallback contrast, not the target estimand, and carries at least one
informational gate warning; none should be cited as an estimate of a
settlement-versus-wild habitat effect. Two analytic choices in this work were
corrected during revision and the corrections are material. The quality gates
originally stopped He's analysis at 29.1% host overlap against a 30% floor;
calibrating the floor against the design sweep showed the separation to be
smooth, so the stop was not defensible and G4 and G5 now warn rather than
stop (section 2.7). And the Cambodia contrast was originally dismissed on the
grounds that two of its three genera were detected in one arm only; since
every genus was screened in every arm, that restriction conditions on the
response, and the per-genus analysis of section 3.10 replaces it. The second
correction changes a reported conclusion from negative to positive, and we
flag it here rather than presenting the revised reading as if it had always
been ours.

Three further limits. The gate calibration is against synthetic deposits
generated by the same model that gates them, which is an easy question; it is
a necessary check and not a sufficient one, and no independent empirical
validation on a dataset known to be adequate has been performed.

We can now name the deposit on which that validation should run, which is a
weaker thing than having run it. The PREDICT consortium's consensus PCR
release is, as far
as this survey found, the only public collection that carries the three-state
response *explicitly*: each row is one specimen against one viral family,
with the result recorded as positive, negative, or testing not completed, so
tested-and-absent and never-assessed are values in the source rather than
inferences of ours. Ten viral families are assayed, a median of five to six
per specimen, across roughly 826,000 tests in more than thirty countries; in
a three-country sample thirty of sixty-two host species appear at more than
one site, so the overlap requirement is reachable. Two of its tables are
public, but neither carries the interface label, and their coordinates are
rounded to one or two decimal places, 1 to 11 km, which is too coarse to
recover a built-to-unbuilt arm from land cover; the consortium's own site
table, which does carry it, is under embargo until 31 December 2026. The
validation is therefore scheduled rather than done, and we would rather say
that than let the reader assume a control was sought and not found. We also
note what kind of control it is: no published quantitative land-use effect
from PREDICT was located, so it is an adequacy control and not a known-effect
one — the full-information estimate becomes the reference, and the gates are
tested by degrading overlap, depth and pooling away from it.

The framework is therefore demonstrated almost entirely on deposits that fall
short of its requirements, so its behaviour on an adequate deposit is
untested. And the candidate survey is purposive rather than exhaustive
(section 2.1), so counts such as "five of twenty-five" describe this registry
and not the literature.

He's effective depth is approximated from SRA post-QC spot counts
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

Two defects in our own pipeline were found while checking the above, and we
record them because they bear on what the reproducibility claim is worth. The
design-sweep figures in an earlier draft of section 3.5 described 32
replicates and 1,152 fits; the artifact holds 24 and 864, and the derived
power figures had been carried across a re-run of the sweep. Section 3.5 is
now computed from the artifact, and the conclusion is unchanged — no cell in
the sweep reaches 80% power at He's own estimated effect. Separately, the
no-pools sensitivity restriction returned the unrestricted frame, rather than
reporting that it could not be evaluated, whenever the host table was
unavailable; a pooled-library fit would then have been published under a
label saying pools were excluded. Both deposits are 100% pooled, so the
correct answer is the one the manuscript reports, but the failure was silent
and is now an exception with a regression test. Neither defect was visible to
the reviewer, and neither would have been caught by re-running the pipeline;
both were caught by recomputing a published number from the stored artifact,
which is the check we would now recommend to anyone making a claim of this
kind.

### 4.5 Conclusion

The honest summary of five deposits and their fits is that the two
metatranscriptomic deposits — the ones that could address the estimand at
library resolution — cannot answer whether virus detection differs by
habitat, while the three targeted-assay deposits answer narrower questions
with mixed results.

Of the five converged contrasts, two exclude zero and they do not agree.
Guillebaud's is positive (+0.0439) and robust: it survives dropping either of
its two urban-associated genera and holds in both seasons, so within urban
trapping interfaces in Cambodia the association is real. What it is not is a
general urbanization effect across viruses, because the three screened genera
range from −0.004 to +0.080 and one of them is flat. Sun's is negative
(−0.0024 for viruses only) and rests on one virus whose field reservoir is
well described, which makes it a statement about that reservoir's habitat.
Dubrulle's — the one deposit holding both poles of the estimand within a
single host species — includes zero. Xiang's converged contrast includes
zero, and excluded it only in an ad hoc fit at 500 post-warmup draws. He's
includes zero at a design that could not have detected its own estimate.

Two positives pointing in opposite directions, each confined to a particular
reservoir and neither at the grain the estimand requires, is not evidence
about urbanization and viral detection in general. The expectation these
deposits were asked to test — that human-dominated land supports more of the
hosts that carry zoonotic viruses (8) — is neither supported nor contradicted
by what we found; it is left standing, untested at the grain that would
settle it. That is what a literature looks like before it has the deposits to
answer its own question.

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
replicates — and in an eighth at the host overlap the deposit actually has —
so what we have are underpowered designs rather than informative negatives.

We think this is worth publishing because the alternatives were available at
every step and each would have been wrong: taking the ad hoc fit at 500 draws
and reporting an interval excluding zero; reporting the Cambodia coefficient
as a general urbanization effect without saying that one of its three genera
is flat; or reporting the Shandong contrast from a panel that is
five-sevenths bacterial. Two of those three were in an earlier draft of this
manuscript and were removed in review, which is the strongest evidence we can
offer that the checks described here do something.

Bridging viral ecology and human health will take better-joined data before
it takes better models, and the gap is measurable today.

---

## 5 Data availability statement

All analysis code, gate thresholds, contrast declarations, priors and run
records are in the project repository, <https://github.com/aglucaci/Sieve>,
released under the MIT licence. The figure set is built in one pass over
every deposit, and every figure is accompanied by the source table it was
drawn from, so each reported quantity can be traced to the artifact it came
from rather than to the prose.

The five analysed deposits are public. He et al. (6): supplementary tables
mmc1 and mmc2, with SRA RunInfo for PRJNA793740 and PRJNA795267 supplying the
per-library depth. Xiang et al. (7): supplementary tables, with the
documented and justified repair of 12 all-zero libraries recorded in the
repository. Sun et al. (17): Table 1 of the published article, transcribed by
a script in the repository that reproduces every printed total. Guillebaud et
al. (18): Table 1, transcribed likewise; the preprint full text was used
because Europe PMC returns HTTP 500 for the published record and the two
carry the same table. Dubrulle et al. (19): supplementary Tables S2 and S9,
transcribed by a script that also writes this deposit's sensitivity variants. The registry of
all twenty-five candidate datasets screened, including the twenty that did
not reach a model and the recorded reason for each, is in the repository and
is reproduced as Supplementary Table S1.

Four analyses added during revision have their own scripts:
`scripts/grouped_cv.py` recomputes every ladder leaving out one library at a
time, from the stored posterior draws rather than by refitting, and writes
`results/<deposit>/bayesian/grouped_loo.json`;
`scripts/calibrate_gates.py` tests the gate thresholds against the design
sweep and writes `results/simulation/gate_calibration.json`;
`scripts/make_screening_table.py` generates Supplementary Table S1 and
`docs/screening_registry.csv` from the registry; and the per-genus and
leave-one-out contrasts of section 3.10, the virus-only contrast of section
3.9 and the M2H ladder rung of section 3.8 are produced by
`scripts/analyze_cambodia.py`, `scripts/analyze_shandong.py` and the `M2H`
entry in `config/model_comparisons.yaml` respectively. A point-by-point
response to peer review is in `docs/REVIEW_RESPONSE.md`.

Each stored artifact carries a run record naming the commit, the platform and
the exact version of every package that produced it. Those records state that
thirteen of the fifteen analysis artifacts were written from a working tree
holding uncommitted changes, at six commits between 18 and 24 December 2026,
and that all fifteen came from one environment: Python 3.11.18 with NumPy
2.4.6, pandas 3.1.2, SciPy 1.17.1, PyMC 5.28.5, PyTensor 2.38.3 and ArviZ
0.23.4, pinned in `requirements-lock.txt`. The artifact set is therefore
traceable to a recorded environment, but not to a single clean commit, and
regenerating it in one pass from a tagged release is recorded as an open item
in `docs/REVIEW_RESPONSE.md`.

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

## 10 Generative AI statement

The author declares that generative AI was used in the preparation of this
work. Anthropic's Claude, through Claude Code, was used to write and revise
software across the analysis pipeline, to draft and revise manuscript prose,
and to check the manuscript's claims against the analysis artifacts; its
contributions are recorded commit by commit in the public repository's
history, which carries more than ninety commits crediting it. The scientific
questions, the model specification, the gate thresholds, the contrast
declarations and every claim made here were set, reviewed and verified by the
author, who takes full responsibility for the content of this article and for
the correctness of the code and the results it reports. Every reference was
checked against its original source record rather than accepted as generated.

## 11 Publisher's note

All claims expressed in this article are solely those of the author and do
not necessarily represent those of their affiliated organizations, or those
of the publisher, the editors and the reviewers. Any product that may be
evaluated in this article, or claim that may be made by its manufacturer, is
not guaranteed or endorsed by the publisher.

## 12 Supplementary material

The supplementary material comprises one table and four figures.
**Table S1** is the screening registry: all twenty-five candidate datasets
with country, observation unit, response states, habitat axis, panel type,
status, whether a model was fitted, and whether the deficiency that excluded
it is structural or recoverable, followed by a per-candidate account of the
assessment. It is generated from `config/screening_candidates.yaml` by
`scripts/make_screening_table.py`, so it cannot drift from the registry the
scan reproduces; `docs/screening_registry.csv` is the machine-readable form.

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

1. Jones KE, Patel NG, Levy MA, Storeygard A, Balk D, Gittleman JL, et al. Global trends in emerging infectious diseases. *Nature* (2008) 451(7181):990–3. doi: 10.1038/nature06536

2. Allen T, Murray KA, Zambrana-Torrelio C, Morse SS, Rondinini C, Di Marco M, et al. Global hotspots and correlates of emerging zoonotic diseases. *Nat Commun* (2017) 8:1124. doi: 10.1038/s41467-017-00923-8

3. Gao Z, Wu J, Lucaci AG, Ouyang J, Wang L, Ryon KA, et al. Diversity and distinctive characteristics of the global RNA virome in urban and peri-urban environments. *Nat Commun* (2026) 17(1):6397. doi: 10.1038/s41467-026-73605-z

4. Plowright RK, Parrish CR, McCallum H, Hudson PJ, Ko AI, Graham AL, et al. Pathways to zoonotic spillover. *Nat Rev Microbiol* (2017) 15(8):502–10. doi: 10.1038/nrmicro.2017.45

5. Zhang Y-Z, Shi M, Holmes EC. Using metagenomics to characterize an expanding virosphere. *Cell* (2018) 172(6):1168–72. doi: 10.1016/j.cell.2018.02.043

6. He W-T, Hou X, Zhao J, Sun J, He H, Si W, et al. Virome characterization of game animals in China reveals a spectrum of emerging pathogens. *Cell* (2022) 185(7):1117–1129.e8. doi: 10.1016/j.cell.2022.02.014

7. Xiang Z-F, Wang H, Yang F, et al. Metatranscriptomics reveals urbanization-driven divergence in rodent viromes and zoonotic risks in Chinese megacities. *Commun Biol* (2026) 9:1030. doi: 10.1038/s42003-026-10711-0

8. Gibb R, Redding DW, Chin KQ, Donnelly CA, Blackburn TM, Newbold T, et al. Zoonotic host diversity increases in human-dominated ecosystems. *Nature* (2020) 584(7821):398–402. doi: 10.1038/s41586-020-2562-8

9. Olival KJ, Hosseini PR, Zambrana-Torrelio C, Ross N, Bogich TL, Daszak P. Host and viral traits predict zoonotic spillover from mammals. *Nature* (2017) 546(7660):646–50. doi: 10.1038/nature22975

10. Vehtari A, Gelman A, Gabry J. Practical Bayesian model evaluation using leave-one-out cross-validation and WAIC. *Stat Comput* (2017) 27:1413–32. doi: 10.1007/s11222-016-9696-4

11. Kumar R, Carroll C, Hartikainen A, Martin OA. ArviZ: a unified library for exploratory analysis of Bayesian models in Python. *J Open Source Softw* (2019) 4(33):1143. doi: 10.21105/joss.01143

12. Abril-Pla O, Andreani V, Carroll C, Dong L, Fonnesbeck CJ, Kochurov M, et al. PyMC: a modern, and comprehensive probabilistic programming framework in Python. *PeerJ Comput Sci* (2023) 9:e1516. doi: 10.7717/peerj-cs.1516

13. Vehtari A, Gelman A, Simpson D, Carpenter B, Bürkner P-C. Rank-normalization, folding, and localization: an improved R̂ for assessing convergence of MCMC. *Bayesian Anal* (2021) 16(2):667–718. doi: 10.1214/20-BA1221

14. Robins J. A new approach to causal inference in mortality studies with a sustained exposure period — application to control of the healthy worker survivor effect. *Math Model* (1986) 7(9–12):1393–512. doi: 10.1016/0270-0255(86)90088-6

15. Hernán MA, Robins JM. *Causal Inference: What If.* Boca Raton: Chapman & Hall/CRC (2020).

16. Makowski D, Ben-Shachar MS, Chen SHA, Lüdecke D. Indices of effect existence and significance in the Bayesian framework. *Front Psychol* (2019) 10:2767. doi: 10.3389/fpsyg.2019.02767

17. Sun Q, Liu Y, Han Y, Liu W, Cao X, Li B, et al. Rodent ecology and etiological investigation in China: results from vector biology surveillance — Shandong Province, China, 2012–2022. *China CDC Wkly* (2024) 6(36):911–7. doi: 10.46234/ccdcw2024.193

18. Guillebaud J, Nouhin J, Hul V, Hoem T, Yanneth N, Sim S, et al. Burden of rodent-borne viruses in rodents and zoonotic risk in humans in Cambodia: a descriptive and observational study. *Microbiol Spectr* (2026). doi: 10.1128/spectrum.01394-25

19. Dubrulle J, Kauffman K, Soarimalala V, Randriamoria T, Goodman SM, Herrera J, et al. Effect of land-use on hantavirus infection among introduced and endemic small mammals of Madagascar. *Ecol Evol* (2025) 15(4):e70914. doi: 10.1002/ece3.70914

20. Xin G, Wang D, Zhang X, Deng Z, Shi M. Infectome analysis of small mammals in Southern China reveals pathogen ecology and emerging risks. *Nat Commun* (2025) 16:11299. doi: 10.1038/s41467-025-66462-9
