"""How much do the five fitted deposits actually disagree?

The paper reports five contrasts side by side and says they are five
separate disappointments. That is a claim about heterogeneity, and it is
currently made by eye from Figure 1. This script measures it.

What is estimated is tau, the between-deposit standard deviation of the
contrast, in a random-effects model fitted to the five posteriors. Tau is
the quantity of interest here, not the pooled mean. A large tau says the
deposits are answering different questions, which is the paper's own
position and would be worth having a number for. A tau near zero says they
are five noisy looks at one number, which would be a different paper.

The pooled mean is reported too, and should be read with care. It is NOT
"the effect of settlement on viral detection". The five deposits do not
share an estimand: He contrasts settlement against agricultural land,
Xiang settlement against greenspace, Sun and Guillebaud settlement against
farmland called non-built, and Dubrulle settlement against an arm that
contains protected forest. Two are at library-lineage grain and three at
animal-pathogen grain. Averaging them produces a number whose meaning is
the average of five different questions. It is computed because the
heterogeneity estimate needs a centre to be measured around, and it is
reported so that nobody has to recompute it to check -- not because it
answers anything.

Each deposit enters as its posterior mean and posterior standard deviation
on the contrast scale, which is the normal approximation a random-effects
meta-analysis assumes. The approximation is checked rather than asserted:
the skew of each posterior is reported, and a deposit whose posterior is
far from symmetric makes the pooled line less trustworthy.

Run:  PYTHONPATH=scripts python scripts/analyze_heterogeneity.py
      Progress goes to stderr, the result to stdout as JSON.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

SEED = 20250101
OUT = Path("results/cross_deposit")

#: Where each fitted deposit keeps its contrast posterior. The two
#: library-level deposits store it under `bayesian/`, the three stratum
#: deposits under `analysis/`, and all five name the column `difference`.
SOURCES = {
    "he2022_game_animals":
        "bayesian/habitat_contrast_draws.parquet",
    "wuhan_shenzhen_megacities":
        "bayesian/habitat_contrast_draws.parquet",
    "shandong_vector_surveillance": "analysis/contrast_draws.parquet",
    "cambodia_rodent_interfaces": "analysis/contrast_draws.parquet",
    "madagascar_marojejy_landuse": "analysis/contrast_draws.parquet",
}

#: What each deposit's contrast actually compares, carried through to the
#: output so the pooled number can never be quoted without it.
ESTIMAND = {
    "he2022_game_animals":
        "settlement minus agricultural, library carries a lineage",
    "wuhan_shenzhen_megacities":
        "settlement minus greenspace, library carries a lineage",
    "shandong_vector_surveillance":
        "settlement minus non-built (farmland), animal positive",
    "cambodia_rodent_interfaces":
        "settlement minus non-built (farmland), animal positive",
    "madagascar_marojejy_landuse":
        "settlement minus non-built (includes protected forest), "
        "animal positive",
}


def collect() -> pd.DataFrame:
    rows = []
    for key, rel in SOURCES.items():
        path = Path("results") / key / rel
        if not path.exists():
            print(f"  {key}: no posterior at {path}", file=sys.stderr)
            continue
        draws = pd.read_parquet(path)["difference"].to_numpy()
        centred = draws - draws.mean()
        skew = float((centred ** 3).mean() / (draws.std() ** 3 + 1e-30))
        rows.append({
            "deposit": key,
            "estimand": ESTIMAND[key],
            "mean": float(draws.mean()),
            "sd": float(draws.std(ddof=1)),
            "hdi_low": float(np.quantile(draws, 0.025)),
            "hdi_high": float(np.quantile(draws, 0.975)),
            "posterior_skew": skew,
            "n_draws": int(draws.size),
        })
        print(f"  {key:32} {draws.mean():+.4f} +/- {draws.std(ddof=1):.4f}",
              file=sys.stderr)
    return pd.DataFrame(rows)


def fit(frame: pd.DataFrame, seed: int = SEED) -> dict:
    """Random-effects model on the contrast scale.

    Non-centred, and tau gets a half-normal prior scaled to the spread of
    the estimates themselves: with five groups a flat prior on tau lets the
    posterior run away on the strength of almost nothing.
    """
    import arviz as az
    import pymc as pm

    y = frame["mean"].to_numpy()
    se = frame["sd"].to_numpy()
    scale = float(np.std(y, ddof=1))
    print(f"  spread of the five estimates: {scale:.4f}", file=sys.stderr)

    with pm.Model():
        mu = pm.Normal("mu", 0.0, 0.5)
        tau = pm.HalfNormal("tau", max(scale, 1e-3))
        z = pm.Normal("z", 0.0, 1.0, shape=len(y))
        theta = pm.Deterministic("theta", mu + tau * z)
        pm.Normal("obs", mu=theta, sigma=se, observed=y)
        idata = pm.sample(draws=4000, tune=4000, chains=4, cores=1,
                          target_accept=0.95, random_seed=seed,
                          progressbar=False)

    post = idata.posterior
    mu_d = post["mu"].to_numpy().ravel()
    tau_d = post["tau"].to_numpy().ravel()
    theta_d = post["theta"].to_numpy().reshape(-1, len(y))

    # Do the deposits even agree on direction? This is the question the
    # pooled mean cannot answer and the one the paper actually makes.
    same_sign = float(np.mean(np.all(theta_d > 0, axis=1)
                              | np.all(theta_d < 0, axis=1)))
    summary = az.summary(idata, var_names=["mu", "tau"])
    # The project's gate is 0.5% of draws; a funnel in tau is exactly what
    # five groups invite, so it is counted rather than hoped about.
    diverging = idata.sample_stats["diverging"].to_numpy()
    divergences = int(diverging.sum())
    divergent_fraction = float(diverging.mean())
    # I-squared: the share of total variance that is between deposits
    # rather than within. Computed at the posterior mean of tau.
    within = float(np.mean(se ** 2))
    i_squared = float(tau_d.mean() ** 2 / (tau_d.mean() ** 2 + within))

    return {
        "n_deposits": len(y),
        "between_deposit_sd": {
            "mean": float(tau_d.mean()),
            "hdi_95": [float(np.quantile(tau_d, 0.025)),
                       float(np.quantile(tau_d, 0.975))]},
        "i_squared": i_squared,
        "probability_all_five_share_a_sign": same_sign,
        "pooled_mean_DO_NOT_QUOTE_ALONE": {
            "mean": float(mu_d.mean()),
            "hdi_95": [float(np.quantile(mu_d, 0.025)),
                       float(np.quantile(mu_d, 0.975))],
            "crosses_zero": bool(np.quantile(mu_d, 0.025) <= 0.0
                                 <= np.quantile(mu_d, 0.975)),
            "meaning": "the average of five different questions, not an "
                       "effect of settlement; see each deposit's estimand"},
        "convergence": {
            "max_rhat": float(summary["r_hat"].max()),
            "min_ess_bulk": float(summary["ess_bulk"].min()),
            "divergences": divergences,
            "divergence_fraction": divergent_fraction,
            "passes": bool(summary["r_hat"].max() <= 1.01
                           and summary["ess_bulk"].min() >= 400
                           and divergent_fraction <= 0.005)},
        "shrunken": [
            {"deposit": d,
             "raw": float(frame["mean"].iloc[i]),
             "shrunken": float(theta_d[:, i].mean())}
            for i, d in enumerate(frame["deposit"])],
    }


def main() -> int:
    print("collecting the fitted posteriors", file=sys.stderr)
    frame = collect()
    if len(frame) < 2:
        print("need at least two fitted deposits; run the analyses first",
              file=sys.stderr)
        return 1
    skewed = frame.loc[frame["posterior_skew"].abs() > 0.5, "deposit"].tolist()

    print("fitting the random-effects model", file=sys.stderr)
    result = fit(frame, seed=SEED)
    result["deposits"] = frame.to_dict(orient="records")
    result["normal_approximation_doubtful_for"] = skewed
    result["reading"] = (
        "Tau is the answer here. Large against the contrasts themselves "
        "means the deposits are answering different questions, which is "
        "what their estimands already say and what this puts a number on. "
        "Near zero would mean five noisy looks at one quantity.")

    OUT.mkdir(parents=True, exist_ok=True)
    frame.to_parquet(OUT / "deposit_estimates.parquet", index=False)
    (OUT / "heterogeneity.json").write_text(json.dumps(result, indent=2))
    print(json.dumps(result, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
