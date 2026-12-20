"""Stratum-level habitat contrast for Dubrulle et al. 2025 (Madagascar).

Like Shandong and Cambodia, and unlike He and Xiang, the unit here is a
published habitat stratum rather than a sequencing library. The quantity
estimated is the probability that an *animal* screened in a habitat tests
positive, not the probability that a library carries a lineage. Those are
different estimands over different denominators and must not be pooled.

This deposit is the only one in the registry that holds BOTH POLES of the
stated estimand: traps inside village houses and traps inside semi-intact
forest in Marojejy National Park. That is why it is fitted despite screening
a single viral lineage, which is below the threshold a lineage model needs.
What it can answer is a prevalence contrast at its own grain, and only that.

Three things differ from the Shandong and Cambodia models.

There is no pathogen panel. One lineage was assayed -- an Anjozorobe-like
hantavirus -- so the hierarchical intercept over pathogens that both other
stratum fits use has nothing to shrink and is dropped. In its place is a
single global intercept.

There IS a stratum-level random effect, which neither other stratum fit
needs. Those deposits publish one stratum per habitat level; this one
publishes seven strata that map onto three habitat classes, and the strata
within a class are not alike: the non-built arm runs 0/52 in semi-intact
forest, 5/100 in secondary forest and 14/118 in brushy regrowth. Pooling
those as though they were one homogeneous arm would treat 0% and 11.9% as
binomial noise around a common rate and understate the uncertainty on the
very arm the contrast depends on. The random effect carries that spread, and
the g-computation integrates over it, so the standardised probability is the
probability for a typical stratum of that class rather than for the three
that happen to have been sampled. `variants` includes the complete-pooling
fit so the cost of this choice is visible rather than argued.

No covariate is adjusted for, and this is a real limitation rather than a
simplification. Table S2 publishes habitat, season, village, age and sex as
separate MARGINALS of the same 794 animals; no cell of habitat x season is
published anywhere in the paper. So the season adjustment the Cambodia fit
carries cannot be made here, and neither can a village adjustment -- which
matters, because prevalence by village runs 6.5% to 20%, a spread as wide as
the habitat spread. If villages differ in which habitats surround them, part
of what this contrast attributes to habitat belongs to village. Nothing in
the published tables can separate the two, and the manuscript should say so
rather than let the number stand unqualified.

Run:  PYTHONPATH=scripts python scripts/analyze_madagascar.py
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

SEED = 20250101
OUT = Path("results/madagascar_marojejy_landuse")
REF, EXPOSED = "non_built", "settlement"
LEVELS = [REF, "agricultural", EXPOSED]

#: Quadrature over the stratum random effect for the g-computation. Fixed
#: nodes rather than fresh normal draws so the standardised probability is a
#: deterministic function of the posterior and the script is reproducible.
_GH_NODES = 21


def load() -> pd.DataFrame:
    f = OUT / "processed" / "madagascar_habitat_detections.parquet"
    d = pd.read_parquet(f)
    # Every published habitat cell was screened, so none is unassessable.
    # The never-screened animals of this deposit are real and numerous --
    # 141 across 11 species, including one bat the authors mark with a dash
    # rather than a zero -- but Table S9 reports them by species, not by
    # habitat, so they cannot be placed in a cell of this table at all. The
    # filter is kept so the contract matches every other deposit's.
    kept = d[d.detection != "unassessable"].copy()
    kept["n_positive"] = kept["n_positive"].astype(int)
    kept["n_screened"] = kept["n_screened"].astype(int)
    assert int(kept.n_screened.sum()) == 794, int(kept.n_screened.sum())
    return kept


def _standard_normal_quadrature(n: int = _GH_NODES) -> tuple[np.ndarray, np.ndarray]:
    """Nodes and weights integrating against a standard normal density."""
    nodes, weights = np.polynomial.hermite_e.hermegauss(n)
    return nodes, weights / weights.sum()


def fit(frame: pd.DataFrame, seed: int = SEED,
        stratum_effect: bool = True) -> dict:
    import arviz as az
    import pymc as pm

    levels = [v for v in LEVELS if v in set(frame["habitat"])]
    hab = pd.Categorical(frame["habitat"], categories=levels)
    h_idx = hab.codes
    n_h, n_s = len(levels), len(frame)

    with pm.Model():
        # One lineage, so there is no panel to shrink: a single intercept.
        mu = pm.Normal("mu", 0.0, 1.5)
        # Habitat class is a fixed effect with non_built as the reference.
        beta = pm.Normal("beta", 0.0, 1.5, shape=n_h - 1)
        beta_full = pm.Deterministic(
            "beta_full", pm.math.concatenate([[0.0], beta]))
        eta = mu + beta_full[h_idx]
        if stratum_effect:
            # Non-centred, as everywhere else in this project. Identified
            # because the binomial variance is pinned by the denominators,
            # so extra-binomial spread between strata is estimable even
            # with one observation per stratum -- weakly, from seven.
            tau = pm.HalfNormal("tau", 1.0)
            z = pm.Normal("z", 0.0, 1.0, shape=n_s)
            eta = eta + tau * z
        pm.Binomial("obs", n=frame["n_screened"].to_numpy(),
                    p=pm.math.sigmoid(eta),
                    observed=frame["n_positive"].to_numpy())
        # A screened zero at the reference pole (0/52 in semi-intact forest)
        # puts the reference intercept near separation, so this samples
        # longer and tighter than the Shandong fit. The convergence block
        # records whether that was enough.
        idata = pm.sample(draws=3000, tune=3000, chains=4, cores=1,
                          target_accept=0.95, random_seed=seed,
                          progressbar=False)

    post = idata.posterior
    m = post["mu"].values.reshape(-1)
    b = post["beta_full"].values.reshape(-1, n_h)
    t = (post["tau"].values.reshape(-1) if stratum_effect
         else np.zeros(m.shape[0]))
    nodes, weights = _standard_normal_quadrature()

    def standardized(level: str) -> np.ndarray:
        """g-computation to a common reference population of strata.

        The probability for a typical stratum of this habitat class, got by
        integrating the stratum random effect out against its own fitted
        distribution rather than by averaging the strata that were sampled.
        """
        j = levels.index(level)
        lin = (m + b[:, j])[:, None] + t[:, None] * nodes[None, :]
        return (1.0 / (1.0 + np.exp(-lin)) * weights[None, :]).sum(axis=1)

    var_names = ["beta", "mu"] + (["tau"] if stratum_effect else [])
    summ = az.summary(idata, var_names=var_names)
    conv = {
        "max_rhat": float(summ["r_hat"].max()),
        "min_ess_bulk": float(summ["ess_bulk"].min()),
        "min_ess_tail": float(summ["ess_tail"].min()),
        "divergences": int(idata.sample_stats["diverging"].values.sum()),
    }
    conv["passes"] = bool(conv["max_rhat"] <= 1.01
                          and conv["min_ess_bulk"] >= 400
                          and conv["min_ess_tail"] >= 400
                          and conv["divergences"]
                          <= 0.005 * int(idata.posterior.sizes["draw"]
                                         * idata.posterior.sizes["chain"]))

    if EXPOSED not in levels or REF not in levels:
        raise ValueError(f"both poles must be present; got {levels}")
    p_exp, p_ref = standardized(EXPOSED), standardized(REF)
    diff = p_exp - p_ref
    lo, hi = az.hdi(diff, hdi_prob=0.95)
    return {
        "contrast": {"exposed": EXPOSED, "reference": REF},
        "standardized_exposed": float(p_exp.mean()),
        "standardized_reference": float(p_ref.mean()),
        "difference_mean": float(diff.mean()),
        "hdi_95_low": float(lo), "hdi_95_high": float(hi),
        "p_direction": float(max((diff > 0).mean(), (diff < 0).mean())),
        "convergence": conv,
        "n_cells": len(frame),
        "n_animal_screenings": int(frame["n_screened"].sum()),
        "n_unassessable_dropped": 0,
        "n_animals_captured_never_screened": 141,
        # Declared, not inferred. Every stratum deposit contrasts settlement
        # against `non_built`, but that arm means different things: Shandong's
        # is farmland and forestland pooled, Cambodia's is village and
        # farmland, and neither is wild. This one contains semi-intact forest
        # inside Marojejy National Park. Figure 1 reads this flag, because
        # the arm's NAME cannot distinguish the three.
        "reference_includes_wild": True,
        "stratum_effect": bool(stratum_effect),
        "draws": {"exposed": p_exp, "reference": p_ref, "difference": diff},
        "levels": levels,
        "beta": b,
        "strata": list(frame["habitat_published"]),
    }


def variants(frame: pd.DataFrame) -> list[tuple[str, pd.DataFrame, dict]]:
    """Each variant is a restriction a sceptical reader would ask for.

    The first four all ask the same question: what counts as the wild pole?
    The primary fit pools three strata into it, only one of which is inside
    the national park, and a reader entitled to doubt that pooling should be
    able to see every narrower reading without refitting anything by hand.
    """
    secondary = "Secondary forest"
    regrowth = "Brushy regrowth"
    merged = frame.copy()
    merged["habitat"] = merged["habitat"].replace({"agricultural": EXPOSED})
    return [
        ("all strata (primary)", frame, {}),
        # The purest reading of the estimand: the settlement pole against
        # the one arm that is actually inside a protected forest.
        ("semi-intact forest alone as the wild pole",
         frame[~frame.habitat_published.isin([secondary, regrowth])], {}),
        ("forested wild pole only (drop regrowth)",
         frame[frame.habitat_published != regrowth], {}),
        ("drop secondary forest from the wild pole",
         frame[frame.habitat_published != secondary], {}),
        # Any human-modified habitat against forest, which is the coarser
        # question the deposit could also be read as answering.
        ("agricultural counted as settlement", merged, {}),
        # Not a restriction but a model variant: what the contrast looks
        # like if the strata within a class are treated as homogeneous.
        ("no stratum random effect", frame, {"stratum_effect": False}),
    ]


def main() -> int:
    frame = load()
    res = fit(frame)
    (OUT / "analysis").mkdir(parents=True, exist_ok=True)
    draws = res.pop("draws")
    beta, levels = res.pop("beta"), res["levels"]
    pd.DataFrame(draws).to_parquet(OUT / "analysis" / "contrast_draws.parquet")
    pd.DataFrame(beta, columns=levels).to_parquet(
        OUT / "analysis" / "habitat_log_odds_draws.parquet")
    (OUT / "analysis" / "contrast.json").write_text(json.dumps(res, indent=2))

    rows = []
    for name, sub, kwargs in variants(frame):
        r = fit(sub, seed=SEED, **kwargs)
        rows.append({
            "variant": name, "n_cells": len(sub),
            "difference": r["difference_mean"],
            "low": r["hdi_95_low"], "high": r["hdi_95_high"],
            "p_direction": r["p_direction"],
            "converged": r["convergence"]["passes"],
            "crosses_zero": bool(r["hdi_95_low"] <= 0.0 <= r["hdi_95_high"]),
        })
        print(f"  {name:44} {r['difference_mean']:+.4f} "
              f"[{r['hdi_95_low']:+.4f}, {r['hdi_95_high']:+.4f}]"
              f"{'' if r['convergence']['passes'] else '  NOT CONVERGED'}")
    pd.DataFrame(rows).to_parquet(OUT / "analysis" / "sensitivity.parquet",
                                  index=False)
    print(json.dumps(res, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
