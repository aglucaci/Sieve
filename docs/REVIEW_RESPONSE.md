# Response to the editorial and peer-review assessment

*Manuscript:* From viral discovery to ecological inference: evaluating the
readiness of public virome data for One Health research (formerly *Can public
viromes bridge viral ecology and human health?*)

We thank the reviewer. Eight of the comments identified errors in the
manuscript, every one of which we were able to confirm, and two of those
changed a reported conclusion. Both are corrected below and flagged in the
Limitations rather than presented as though the revised reading had always
been ours. Checking the review's arithmetic also turned up two further
defects it had no way to see — a stale set of simulation figures and a
sensitivity restriction that silently analysed the data it was meant to
exclude — and those are reported here too.

Every number quoted here is reproduced by code in the repository; the scripts
are named per item. What was **not** done is listed at the end rather than
left to be inferred.

---

## Errors the review identified, and what they were

| # | Claim | Verdict | Where fixed |
|---|---|---|---|
| 1 | Figure 5D shows held-out folds, not the 24 sampler fits its legend describes | **Correct** | `figures.py`; regression test added |
| 2 | Sun's panel is 2 viruses and 5 bacteria, so the fit is not virome-specific | **Correct** | new virus-only analysis |
| 3 | "250 to 2,000 draws is eightfold, not sixteenfold" | **Correct** | both manuscripts |
| 4 | Sun described as "the only contrast excluding zero", contradicting Guillebaud | **Correct** | §3.9 rewritten |
| 5 | M0 is not an intercept-only model | **Correct** | §3.8 |
| 6 | "Converged on every deposit" conflicts with He M2 ($\hat{R}$ 1.0122) | **Correct** | §4.3 |
| 7 | M3's +91.9 ELPD cannot be attributed to habitat | **Correct** | new M2H rung |
| 8 | Pathogen-overlap reasoning conditions on the outcome | **Correct** | §3.10 rewritten |

### Figure 5D (critical)

The reviewer is right, and the mechanism is worth recording. The panel read
the draw-sensitivity grid from the *primary* deposit's store only. In the
combined report He is primary and the grid belongs to Xiang, so the panel
fell through to its fallback branch and drew held-out site folds under a
legend describing the grid. The panel now searches every deposit, names the
one the grid belongs to in its title, and
`test_panel_d_draws_the_grid_whenever_any_deposit_has_one` fails if a grid
exists and the panel does not draw it. The legend was always correct; the
figure was not.

### An error the review did not catch, found while checking

Verifying the reviewer's arithmetic prompted us to re-derive every simulation
figure from its artifact, and one set did not match. Section 3.5 described
the design sweep as "32 replicates per cell, 1,152 fits in all", but
`results/simulation/design.parquet` and its run record hold **24 replicates
and 864 fits**. Several derived numbers were wrong in consequence: the best
cell at an effect the size of He's own excludes zero in 62.5% of replicates
(42.7–78.8%), not 34%; the three overlap bands at 0.70 and 120 libraries per
arm are 95.8%, 95.8% and 100%, not 62%, 78% and 91%. Section 3.5 is rewritten
from the artifact. The substantive conclusion is unchanged — **no cell in the
grid reaches 80% power at that effect** — and the recovery analysis behind
Table 4 was checked the same way and matches its artifact exactly.

We report this because the manuscript's claim to reproducibility is only
worth the checking actually done, and this figure had evidently been carried
across a re-run of the sweep.

A second defect surfaced the same way, and it is the more serious of the two.
The `no_pools` restriction — which should keep only individually sequenced
animals — returned the **unrestricted** frame whenever the host table was
unavailable, instead of reporting that it could not be evaluated. The caller
then fitted all 10,094 pooled cells and labelled the row `no_pools`, so a
pooled-library analysis would have been published as a pools-excluded one,
and nothing in the output distinguished it from a genuine fit. Both library
deposits record `pool_status` for every animal and both are 100% pooled (239
and 68 libraries), so the correct result is "not estimable, nothing remains",
which is what the manuscript reports. The silent fallback is removed:
`RestrictionNotApplicable` now forces the caller to record the restriction as
not estimable with a reason, and
`test_an_inapplicable_restriction_is_never_a_silent_pass_through`
distinguishes the three cases — cannot evaluate, evaluates to nothing,
evaluates to a subset.

We audited the other restrictions for the same shape. `overlap_only` and
`depth_matched` return an empty frame when they cannot be applied, and the
caller's existing guard (fewer than 50 cells, or fewer than two habitats)
converts that to `not_estimable`; `drop_rare_lineages` has no fallback path.
`no_pools` was the only one whose fallback produced a frame large enough and
balanced enough to pass that guard, which is why it was the one that could
publish a false result.

---

## Major comment 4 — pathogen overlap. The reviewer is right and we were wrong

This was our most consequential error, and it changed a conclusion from
negative to positive.

We had argued that the Guillebaud contrast was undermined because hantavirus
and HEV-C were detected only in the urban arm, calling this "the
pathogen-level analogue of gate G5". That analogy does not hold. G5 asks
which host species were *sampled* where, a property of the design; detection
is the response. Every genus in that study was screened in every arm — the
denominators are 282 settlement, 226 semi-urban and 242 non-built animals for
all three — so a genus found in one arm only is a statement about its
distribution, and restricting to genera found at both poles conditions on the
outcome, dropping exactly the genera whose association is strongest.

Replacing that restriction with per-genus and leave-one-out fits
(`scripts/analyze_cambodia.py`):

| Fit | Difference (95% HDI) | p<sub>dir</sub> |
|---|---|---|
| All three genera | +0.0439 (+0.0265, +0.0608) | 1.000 |
| Hantavirus only | +0.0795 (+0.0468, +0.1143) | 1.000 |
| HEV-C only | +0.0413 (+0.0168, +0.0690) | 0.9998 |
| Arenavirus only | −0.0036 (−0.0321, +0.0231) | 0.602 |
| Leave out hantavirus | +0.0217 (+0.0029, +0.0404) | 0.991 |
| Leave out HEV-C | +0.0410 (+0.0188, +0.0640) | 0.9998 |
| Leave out arenavirus | +0.0645 (+0.0430, +0.0865) | 1.000 |

**Dropping hantavirus, the largest contributor, still excludes zero.** The
association survives every restriction we can put to it and holds in both
seasons. The defensible caveat is not validity but heterogeneity: the three
genera span −0.004 to +0.080, so the pooled coefficient summarizes a mixture
rather than a common effect. §3.10 now says that, and the Conclusion no
longer claims that no result survives its own restriction.

---

## Major comment 5 — Sun is not a virological panel

Also correct. The seven agents are two viruses (hantavirus, Dabie
bandavirus) and five bacteria (*Leptospira interrogans*, *Rickettsia typhi*,
*Orientia tsutsugamushi*, *Anaplasma phagocytophilum*, *Francisella
tularensis*). The registry already carried `lineage_type: mixed`; the
manuscript did not act on it.

`pathogen_kind` is now on every transcribed row, and the deposit is reported
on viruses only:

| Fit | Difference (95% HDI) | p<sub>dir</sub> |
|---|---|---|
| **Viruses only (reported)** | **−0.0024 (−0.0066, −0.0000019)** | 1.000 |
| Whole panel | −0.0023 (−0.0056, −0.0000023) | 1.000 |
| Bacteria only | +0.0004 (−0.0022, +0.0033) | 0.692 |

Pooling the bacteria was diluting the estimate, not producing it — but it was
answering a different question, which is why the virus-only row is now the
reported one. Within the viruses the contrast is one virus, since Dabie
bandavirus is a screened zero everywhere.

On the dates: we have removed "2012–2022" from the body text rather than
assert a testing window we have not verified against the source. The
reference retains the published title.

**On the denominators** (Minor, Results 3.9): the reviewer asked us to
clarify the apparent discrepancy between habitat-specific capture and testing
counts, and checking it found something worse than a presentational issue.
Captures sum to 2,047 / 1,014 / 1,028 / **56** across the four habitats;
hantavirus screening to 1,305 / 90 / 959 / **394**. Three habitats screen
fewer animals than were caught. The non-built arm screens **seven times more
than its capture count** — and that arm carries the entire negative
contrast, since the 38 positives are counted against the 394. We cannot
reconcile the two tables from what is published. The manuscript now reports
this as a fourth limit on the deposit, and
`scripts/transcribe_shandong_table1.py` pins both numbers so the discrepancy
cannot be silently lost in a future transcription. Every total the paper
prints still reproduces from our cells; the problem is in the source, not the
transcription.

---

## Major comment 9 — habitat and host×family were confounded in the ladder

Correct, and the result is sharper than we expected. M3 adds habitat *and*
the host-by-family interaction to M2 at once. We added an intermediate rung
**M2H** (M2 + habitat alone) for the sole purpose of separating them:

| Step | Term added | ΔELPD |
|---|---|---|
| M0 → M1 | host, tissue | +35.30 |
| M1 → M2 | site | +0.36 |
| M2 → M2H | **habitat** | **−0.34** |
| M2H → M3 | **host × viral family** | **+92.21** |

Habitat buys nothing predictive; the whole improvement is the interaction.
This strengthens the null: not only does the habitat contrast include zero,
knowing a library's habitat does not help predict detection in it.

We have **not** implemented the reviewer's full M0–M6 renumbering, which
would break every stored run record and figure that names a rung. M2H
achieves the separation the comment asks for within the existing ladder.
Grouped cross-validation at library or site level is **not** implemented —
see outstanding items.

---

## Major comment 3 — gate thresholds. Calibrated, and reclassified

We agree, and we tested it rather than arguing it. `scripts/calibrate_gates.py`
uses the 864-fit design sweep, which records each synthetic deposit's realized
host overlap beside the estimate the model returned.

Host overlap **does** predict estimator behaviour. At a true effect of 0.35,
designs above the 0.30 floor recover it in 26% of replicates against 8%
below, with mean bias −0.043 against −0.116. The gate measures something
real.

But sweeping the floor from 0.10 to 0.80 shows the separation is **smooth and
has no knee** — the power gap is 0.21 at a floor of 0.10, 0.18 at 0.30, 0.19
at 0.45. No threshold in that range separates designs better than its
neighbours, so stopping He at 29.1% while admitting a deposit at 30.1% was
not defensible.

We have therefore adopted the reviewer's three-way taxonomy in code
(`config/qc_gates.yaml`, `scripts/sieve/qc/gates.py`):

| Kind | Example | Treatment |
|---|---|---|
| Structural | a habitat pole with no libraries; no host species at both poles | hard stop |
| Measurement | unassessable cells read as negatives | stop or documented repair |
| Informational | low overlap, thin pole, incomplete labelling | **warning with the quantity**, never a stop |

The consequence for the Results is substantial and, we think, an improvement.
On each deposit's declared contrast, He now carries informational warnings
(G5, G6) and Xiang one (G4), and **neither is a critical stop** — so the
manuscript no longer reports its posteriors as gate overrides. On the
**target** contrast both deposits fail *structurally*, each missing an arm
entirely, which is the paper's central claim now stated by the gate in the
right language.

---

## Major comment 6 — the estimand

§2.6 is rewritten. It now gives Δ explicitly over library × lineage cells,
states that the reference distribution Q is the empirical joint distribution
of (X, V) over the deposit's assessable cells pooled across arms, and spells
out three consequences: hosts weighted by realized frequency rather than
equally, lineages weighted by frequency so Δ is not comparable across
different panels, and standardization over both arms pooled — which is
precisely why low overlap matters, since Δ is then averaged partly over
strata where one arm is unobserved. Δ is explicitly distinguished from
individual prevalence, richness, abundance, transmission and spillover risk.

We also added the reviewer's point about zero-exclusion: we report it as the
field's convention, not as a decision rule, and say so.

---

## Major comment 7 — simulate the observed design

Correct that the recovery analysis granted 60% overlap where He realizes
29.1%. The design sweep covers the low-overlap band directly, and because
He's thin arm (31 wild libraries against 175 agricultural) binds, the
comparable cell is ~30 libraries per arm:

| Overlap | β = 0.35 power | bias | β = 0.70 power |
|---|---|---|---|
| Idealized (60%, He's full shape) | 25% | −0.033 | 95% |
| **Realized (~18%, 30/arm)** | **12.5% (4.3–31.0%)** | **−0.203** | 25.0% (12.0–44.9%) |

Recovery at the realized overlap is about half the idealized figure and the
bias six times larger, so Table 4 is an **upper bound** on what this deposit
could have achieved. We have also softened "could not have detected" to
"was unlikely to detect", as the comment asks — the simulation is a
statement about probability, not impossibility.

The design-requirement figure remains supplementary; moving it into the main
text is a layout decision we have left to the editor.

---

## Major comment 8 — library-level dependence and pooling

Partly a misreading that the manuscript invited, now made explicit in a new
§2.8. **Both deposits have exactly one library per sampling site** — 206
libraries across 206 sites for He, 37 across 37 for Xiang — so the site
varying intercept *is* a library-level random intercept, and the 49 or 19
cells of a library share it. No separate library term is identifiable on top
of it. This also means the 0.4 ELPD that "site" buys is what a library-level
intercept buys, and that site and library are not separable in either
deposit.

Pooling is a real limit and is **not** repaired. Pool size enters the linear
predictor as γ_N log N_l, which adjusts for differing pool sizes but does not
invert a pooled observation into an individual prevalence. The manuscript now
states that no individual-level claim is made, and that the no-pools variant
is not estimable because every library in both deposits is a pool.

---

## Major comment 1 — the primary contribution, and the title

Adopted. The article is reframed around **inferential readiness**: a dataset
is ready relative to a question, and sequencing-ready, discovery-ready and
taxonomy-ready are not ecological-inference-ready. The Introduction now
states the prior question as the article's own, the Discussion develops
readiness as the organizing concept and notes where it generalizes beyond
viromics, and the title is the reviewer's first suggestion.

We kept the habitat analyses in full rather than compressing them, because a
readiness framework is worth what the cases it is tested on are worth.

---

## Major comment 2 — the screening of 24 datasets

Addressed, with a correction the reviewer did not ask for but which the
question forced: **the survey is purposive and iterative, not a systematic
review**, and saying so bounds what the results generalize to. We did not
retrofit a PRISMA protocol that was never registered.

`config/screening_candidates.yaml` now records the four passes, the
eligibility order, and four limits: English-language only; open-access and
author-deposited artifacts only; searches to 19 December 2026; and two
candidates blocked by bot detection and never screened, so their verdicts are
unknown rather than negative. **No original investigator was contacted**, and
we state that this makes our exclusion counts an upper bound on what is
genuinely unrecoverable.

`scripts/make_screening_table.py` generates **Supplementary Table S1** from
the registry — all 24 candidates with country, unit, response states, habitat
axis, panel type, status, whether fitted, and whether the deficiency is
structural or recoverable — plus `docs/screening_registry.csv`. It is
generated, not maintained, so it cannot drift from the registry.

---

## Major comment 12 — overstated universality

Agreed and scoped. §4.2 now states that the claim is about the deposits and
acquisition path evaluated, names two routes we did not take that could each
change a verdict — reprocessing public raw reads against a standardized
reference panel to reconstruct screened non-detections, and contacting
original investigators — and adopts the reviewer's narrower formulation
verbatim as the defensible summary.

---

## Outstanding — not done, and why

We would rather name these than imply the revision is complete.

1. **Independent empirical validation on a positive-control dataset**
   (Major 11, critical). **Not done, but the deposit is now identified**, which
   is the part of this item we can discharge on paper. A fifth screening pass
   found the PREDICT consortium's consensus PCR release (Zenodo
   10.5281/zenodo.19476381), and it is the only collection this survey has
   seen that carries the three-state response *explicitly*: one row per
   specimen per viral family, with the result recorded as positive, negative
   or **testing not completed**, so the distinction this whole paper is built
   on is a value in the source rather than a reconstruction of ours. Ten viral
   families, a median of five to six assayed per specimen, roughly 826,000
   tests over thirty-plus countries; in a three-country sample, thirty of
   sixty-two host species occur at more than one site, so G5's overlap
   requirement is reachable rather than hopeful. `GenbankAccessionNumber` is
   populated, so the same deposit would unblock item 2 below.

   Two obstacles, both stated rather than worked around. The two tables
   mirrored publicly (Zenodo 20277017, 20287531) carry no interface column —
   that variable is in the consortium's site table, keyed by
   `PREDICT_EventID` — and their coordinates are rounded to one or two decimal
   places, 1 to 11 km, too coarse to recover a built-to-unbuilt label from a
   land-cover raster. Deriving the arm locally would be exactly the inference
   this paper criticizes Xin et al. for, so we have not done it. The official
   record, whose description covers the surveillance sites, is embargoed until
   **31 December 2026**.

   One point on what the control can establish. We found no published
   quantitative land-use or urbanization effect from PREDICT, so this is an
   **adequacy** control, not a known-effect one. That is what the reviewer's
   information-loss design actually requires: the full-information estimate
   from the deposit is the reference, and the gates are tested by degrading
   host overlap, depth and pooling away from it and checking they fire where
   the design sweep predicts. A known-effect control would be a stronger
   claim, and we are not in a position to make it.
2. **Evolutionary analysis** (Major 10, optional). Not done. The reviewer is
   right that He deposits sequences in GenBank, so this is an opportunity
   rather than an impossibility; our subworkflow's acquisition path does not
   reach them. Note that the PREDICT deposit in item 1 carries accessions in
   the test table itself, so one acquisition path would serve both items. We have not moved Figure S2 out of the supplement pending that
   decision.
3. ~~**Grouped cross-validation** at library or site level (Major 9)~~ —
   **done**. Every ladder is now scored a second way, holding out one whole
   library at a time, by running PSIS over the within-library sum of the
   pointwise log-likelihood; with one library per site the two groupings
   coincide, so this is the site-level comparison as well. No refitting was
   needed. The conclusion holds: for He, host and tissue buy +34.85, the
   host-by-family interaction +93.47, and habitat −0.54 — still nothing, and
   slightly less than under cell-level scoring. The one step that moves is
   site, +0.36 to −0.25, which is what section 2.8's library-equals-site
   identity predicts. Pareto k degrades under grouping, as it must: 6 of
   He's 206 libraries exceed 0.7 against none of its cells, and 7 of Xiang's
   37 do, so Xiang's grouped number carries little weight and is reported as
   such. `scripts/grouped_cv.py`, section 3.8, Table 6.
4. **Expanded literature review** (Minor). **Largely done**, and the
   original entry here understated it until we revisited the draft. The
   introduction carried a single citation when the reviewer read it, and
   that one was to the author's own earlier paper — what the draft offered
   as a literature review was one self-citation, and seven of the
   introduction's eight paragraphs cited nothing at all. The claims left
   unsupported were the motivating ones: that the eco-epidemiological
   questions are answered across a gap, that virome surveys frame their
   findings in terms of human proximity, and the land-use expectation the
   whole paper sets out to test.

   Six references were added, each resolved through Crossref by DOI rather
   than written from memory: Jones et al. (1) and Allen et al. (2) for the
   emerging-disease and hotspot framing, Plowright et al. (4) for spillover
   pathways, Zhang et al. (5) for metagenomic virome surveys, Olival et al.
   (9) for the traits linking spillover to synanthropy, and Gibb et al. (8),
   which matters most of the six because it states the land-use expectation
   this paper tests and the draft had never attributed that expectation to
   anyone. The reference list went from 14 entries to 20, and the
   introduction from one citation to nine.

   One gap remained after that, which we found ourselves rather than being
   asked about: the Discussion cited none of the added ecological work, so
   the introduction established a literature the argument never returned to.
   That is now closed, by connecting each reference where the argument
   actually rests on it rather than by distributing citations evenly. Zhang
   et al. (5) carries the claim in §4.1 that the molecular layer is the
   reliable one; Olival et al. (9) in §4.2 establishes that a contrast drawn
   across host species runs along the axis that literature says dominates,
   which makes the overlap diagnostic necessary rather than fastidious;
   Jones et al. (1) and Allen et al. (2) in §4.3 supply the expectation that
   motivates integration in the first place; Plowright et al. (4) places
   spillover inference above evolutionary and transmission inference on the
   readiness ladder, since none of the five deposits measures exposure,
   contact or susceptibility; and Gibb et al. (8) in §4.5 names the
   expectation these deposits were asked to test and which our nulls leave
   standing rather than overturn. The Discussion now cites (1), (2), (4),
   (5), (8) and (9) alongside its original four.
5. ~~Prior predictive results per dataset~~ — **done**. §2.4 now reports
   both: He's prior-implied marginal detection rate has median 12.2% (95%
   0.7–47.7%), Xiang's 12.4% (0.6–54.2%), both passing with no warnings,
   against observed raw rates of 1.9% and 10.1%.
6. **A dated pre-specification** establishing what was fixed in advance
   (Minor, Methods 2.7). The repository's commit history carries this, but we
   have not extracted a dated protocol statement.
7. **Public study-design calculator** (optional). Not built.
8. **Figure redesign** — removing the explanatory callout boxes so the
   figures read as publication figures rather than slides. Not done; this is
   a substantial reworking of the figure module.
9. **One-pass regeneration of the artifacts from a tagged release.** Not
   done, and not raised by the review — found while auditing the repository
   against the PLOS Computational Biology guidance on trustworthy
   AI-assisted tools (Avila et al. 2026, doi:10.1371/journal.pcbi.1015015).
   The run records show that thirteen of the fifteen published analysis
   artifacts were written from a working tree holding uncommitted changes,
   at six commits between 18 and 24 December 2026. All fifteen came from one
   environment, now pinned in `requirements-lock.txt`, so the numbers are
   reproducible; what is missing is that no single clean commit produces the
   whole set. Tagging a release and regenerating in one pass would close it.
   See `docs/REPRODUCIBILITY.md`, "Provenance of the artifacts in this
   repository".
