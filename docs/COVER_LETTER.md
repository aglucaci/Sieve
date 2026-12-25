# Cover letter — draft

**To:** Topic Editors, *Bridging viral ecology and human health in the One Health era*
**Journal:** Frontiers in Virology, Systems Virology section
**Research Topic:** 77090 · Manuscript extension deadline 30 December 2026
**Suggested article type:** Original Research (alternatively Methods — see note below)

---

Dear Topic Editors,

We submit **"From viral discovery to ecological inference: evaluating the
readiness of public virome data for One Health research"** for consideration
in this Research Topic.

Your call identifies the problem directly: research "remains fragmented across
environmental, animal, plant, and human health domains," and that gap "limits
our holistic understanding of viral emergence, cross-kingdom transmission, and
the eco-epidemiology of spillover events." This manuscript measures that
fragmentation rather than asserting it.

It also follows directly from our work on the global urban and peri-urban RNA
virome (*Nature Communications* 17:6397, 2026; preprint 2025), which assembled
2,922 metatranscriptomic samples across 102 cities and 31 countries into an
atlas spanning human-dense and peri-urban settings. That study could speak to
an urban gradient because the gradient was a sampling variable from the
outset. The present manuscript asks the same question one level up the
transmission chain — in animal hosts, where spillover risk is actually
realised — and finds that the public record there largely cannot support it,
for reasons we can name precisely.

We should set one expectation directly. Your invitation suggested that a
metatranscriptomic manuscript on urban transmission "would resolve" the
integration gap. This manuscript does not resolve it. Of five deposits that
reached a model, the two metatranscriptomic ones cannot address the target
contrast at all — one lacks a settlement arm, the other a wild arm — and
three targeted-assay deposits answer narrower questions with results that
point in opposite directions. What the manuscript offers instead is a
measurement of why, in terms a depositor can act on, and a framework —
inferential readiness — for deciding in advance which claims a given dataset
can support. We believe that is the more useful contribution, and that a
Research Topic on bridging these domains is the right place for it, but we
would rather you knew before review than after.

We asked the simplest question at the ecology–health interface — do animals
living alongside people carry more detectable viruses than conspecifics in
unmodified habitat? — and specified the estimand before looking: the
difference in per-library detection probability between habitats, standardized
by g-computation to one common sampling population. We then built a pipeline
that refuses to estimate it unless the data can distinguish three states:
detected, screened-and-absent, and never screened at adequate depth. Seven
pre-specified gates test that and six further conditions before any model is
fitted.

Applied to every candidate deposit we could obtain, the result is a diagnosis
with coordinates. Five deposits reached a model. None could answer the
question, and each failed at the same joint for a different mechanical reason:
habitat was recorded for the animal while the sequencing unit was something
else — destroyed by pooling in one case, placed at identical coordinates by
design in another, reported as an aggregate bucket in a third, and in the
fourth reported at a grain where the two arms share only one of the three
viral genera screened. Where estimates were produced by overriding a gate,
none is distinguishable from zero. Two contrasts do exclude zero, and
neither survives its own restriction: one rests entirely on a single
pathogen with a well-described field reservoir, and the other on two viral
genera detected in the urban arm and in no other — restricted to the one
genus found at both poles it is a null.

The fifth deposit is the one we would point a reviewer to first. It is the
only one we found that holds both poles of the question — traps inside
village houses and inside semi-intact forest in a national park — compares
within a single host species across them, publishes a denominator behind
every cell, and prints the third state itself rather than leaving absence to
be inferred. Its contrast includes zero, and the only specification in which
it does not is the one that treats a wild arm running from 0% to 11.9% as a
single homogeneous rate. What stops it is not metadata at all: it screens
one viral lineage where the question is about virus detection in general.
We think that is the most useful result in the paper, because it shows the
obstacle is narrower, and more fixable, than the other four suggest.

We think this fits the Topic in three ways:

- **Environmental reservoirs and spillover dynamics.** The manuscript gives a
  quantitative account of why the settlement/wild contrast — the contrast most
  often invoked in spillover framing — is not currently estimable from public
  data, and what specifically is missing.
- **Methodological advances in surveillance systems.** The gate framework is
  reusable and pre-specified. Its contribution is not that it screens out poor
  data but that it localises the break in units a data generator can act on
  (29% against a 30% floor; 7 libraries against 15), together with a
  three-state response that makes a detection probability well defined.
- **Interdisciplinary models combining field and laboratory data.** We report
  the hierarchical model in full, including the standardization that converts
  a coefficient into a population-level contrast, and we are explicit that the
  model was never the scarce component — joined metadata was.

We are aware this is, in part, a negative result, and we have not dressed it
otherwise. We report it because the alternative was available at every step:
override one gate, report a difference of 0.059 with a probability of
direction of 0.954, and call it suggestive of an urbanisation effect. That
would have been wrong, and we show why. If the Topic's aim is to bridge viral
ecology and human health, we believe it is worth establishing where the bridge
is currently out.

All code, configuration, gate thresholds and run records are public, and every
figure ships with the source table it was drawn from.

We have no competing interests to declare, and this work received no
external funding.

Yours sincerely,

Alexander G. Lucaci
Weill Cornell Medicine, New York, NY, USA
agl4001@med.cornell.edu
ORCID 0000-0002-6632-6156

---

## Notes before sending — not part of the letter

1. **The solicitation's premise checks out.** The invitation's "your work on
   urban RNA viromes from 2025" is the Research Square preprint
   (10.21203/rs.3.rs-6735172/v1), now published as Gao et al., *Nature
   Communications* 17(1):6397 (2026), doi:10.1038/s41467-026-73605-z. It is
   cited as reference [14] in the manuscript — in the Introduction, for the
   design lesson, and in the Discussion, for the contrast between an exposure
   gradient captured as a sampling variable and one attached to an animal and
   pooled away. Confirm the author-list abbreviation and whether you want the
   preprint cited alongside the published version.

2. **The invitation also proposes a framing we did not adopt**: that "a
   metatranscriptomic manuscript on urban transmission would resolve this."
   This manuscript does not resolve urban transmission; it shows that the
   precondition for resolving it is not met in the public record. The letter
   above is written to the Topic's own stated scope rather than to the
   invitation's wording, because the invitation's framing would overclaim.

3. **Article type.** Original Research fits (there are data, models and
   results). Methods is now the stronger alternative than it was: after
   revision the readiness framework, the gate calibration and the design
   analysis carry the contribution, and a reviewer has suggested Methods
   explicitly on that basis. Hypothesis and Theory is the weakest fit — the
   claims are empirical. Frontiers charges an APC on acceptance; confirm the
   fee and any institutional waiver before submitting.

   **Revision note.** The manuscript was substantially revised in response to
   a peer-review assessment; `docs/REVIEW_RESPONSE.md` is the point-by-point
   reply. Two reported conclusions changed: the Cambodia habitat association
   is now reported as surviving its restrictions rather than failing them,
   and the Shandong deposit is reported on its two viruses rather than on a
   panel that is five-sevenths bacterial. The quality gates were recalibrated
   and two of them reclassified from stops to warnings. Anyone comparing this
   version against an earlier draft should read that file first.

4. **Author list and affiliation are final**: single author, Alexander G.
   Lucaci, Weill Cornell Medicine, New York, NY, USA, corresponding at
   agl4001@med.cornell.edu. The middle initial follows the author's own
   publication record (Gao et al. 2026 lists "Lucaci AG"); `CITATION.cff`
   gives the given name without it. ORCID 0000-0002-6632-6156, added
   2026-12-20 to the manuscript byline, this letter, `CITATION.cff` and
   `pyproject.toml`. The funding statement is in the manuscript under
   its own heading and in this letter: no external funding, added
   2026-12-20. Competing interests and author contributions were added to
   the manuscript the same day, each under its own heading, so the three
   declarations now stand in the text as well as on a submission form.
   Still absent: a department or division line, if the journal requires
   one.

5. **Repository.** Renamed to `aglucaci/Sieve` on 2026-12-19 so the code and
   the project share a name; the old `aglucaci/EvoNexus` URL 301-redirects and
   git clones through it still resolve. The manuscript's data availability
   statement names https://github.com/aglucaci/Sieve directly.
