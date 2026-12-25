# Supplementary material

**Can public viromes bridge viral ecology and human health? A pre-specified,
gated reanalysis of the settlement-versus-wild contrast**

Alexander G. Lucaci — ORCID [0000-0002-6632-6156](https://orcid.org/0000-0002-6632-6156)

*Weill Cornell Medicine, New York, NY, USA*

This document holds the four supplementary figures and their legends. Every
value in them is read from the artifacts under `results/`, by the same
commands the main text's availability statement gives. Figure S2 was not
generated: the subworkflow that would have produced it never met its entry
condition, and the page it produces instead states what is missing. It is
included here rather than omitted, because an analysis that did not run is
a result about the deposits and not an empty slot.

---

![Figure S1](figures/inline/FigureS1.png)

**Figure S1 — Cross-host connectivity.** Generated for both
library-level deposits. (a, b) The posterior matrix C(i,j) takes one deposit
per panel: it is a deposit's species against themselves, so no single heatmap
can hold more than one, and the colour scales are independent. (c) Observed
against the marginal null for both deposits together, on log axes — the
deposits differ about fiftyfold in level, and on linear axes He's 306 pairs
collapsed into the corner. All 306 He pairs sit above the null, at a median
3.5×; all 6 Xiang pairs sit above it at a median 1.0×, which is to say barely.
A null that removes the host × family term is not a null of no transmission,
and nothing in the panel measures transmission. (d) Connectivity against host
relatedness is left uncomputed: no host phylogeny was supplied. With two to
three host species per deposit after the contrast restriction the figure is
too thin to carry a conclusion, and is supplementary for that reason.

**Figure S2 — Viral evolutionary structure.** Not generated.
Neither deposit provides sequence data through the current acquisition path,
so the subworkflow's entry condition was never met. The page states what the
figure would have answered, what is missing, and the three conditions that
would produce it: sequences deposited alongside library-level habitat and
host assignment, at least eight lineages clearing the eligibility gate in two
or more resolved host species each, and the external tools available to the
run. It is a placeholder that names its own requirements rather than an empty
panel.

![Figure S3](figures/inline/FigureS3.png)

**Figure S3 — What design would be needed. Synthetic data.**
Every value on this page comes from `scripts/simulate_study.py` under the
parameters in `config/simulation.yaml`; none of it estimates a real habitat
effect. (a) Recovery: posterior means and 95% intervals against the habitat
effect that generated each dataset, confirming the estimator returns what
was put in before it is used to ask what a deposit would need. (b, c) The
proportion of replicates excluding zero against libraries per arm, one panel
per effect size, with one line per host-overlap band and a dotted line at
80%; 24 replicates per point, 864 fits in all. Host overlap is the quantity gate G5 scores,
and 29% is He's realised value against the 30% floor. (d) The same
proportion at an effect of 0.35 on the logit, as a grid of host overlap
against libraries per arm, each cell labelled. Stars mark where the two
library-level deposits actually sit, placed by their own smaller arm and
realised overlap — He at 83 libraries and 29%, Xiang at 7 and 96% — clipped
to the grid edge where they fall outside it. Neither lands in the region
where the design would work.

![Figure S4](figures/inline/FigureS4.png)

**Figure S4 — Shandong: a non-built arm, and what carries it.**
(a) Every pathogen × habitat cell with its denominator, as animals positive
(%) with 95% Wilson intervals; the untested cell is labelled rather than
plotted as zero. (b) The standardized settlement-minus-non-built contrast and
its sensitivity variants: the primary row excludes zero, and dropping
hantavirus returns it across zero. (c) Screening effort by stratum — urban
residential contributes 324 animal-screenings against rural residential's
5,284, so "settlement" here is village housing more than city blocks.
(d) Hantavirus alone, 38/394 in farmland and forest against 0/90 in urban
housing.

