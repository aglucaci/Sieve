"""An external prior on viral detection in urban rats, from a published review.

The registry records this deposit's use and this script is that use. Barnes
et al. 2026 tabulate, per country-study-virus, both the positives and the
number of rats tested: 145 rows, a quarter of them reporting zero positives
against a stated denominator. That is a tested-and-absent record by
construction, and it is the only source found in screening whose negatives
are explicit rather than inferred.

What this is NOT. These rows are not added to the main likelihood and must
never be. The grain is a published study, not a sequencing library; the
response is an animal testing positive for one named virus by a targeted
assay, not a library carrying a lineage in a metatranscriptome; and every
study is urban, so there is no contrast arm anywhere in the table. Pooling
them with the deposits would average two different estimands over two
different denominators and silently answer a third question.

What it is. Two things, both outside the fitted models.

First, a prior. The hierarchical fit below returns a posterior for the
detection probability in urban Rattus with study and virus random effects,
and a predictive distribution for a study not in the table. That is a
defensible external prior for any future fit at animal-pathogen grain, and
it is reported on the probability scale so a reader can see what it asserts.

Second, a check. Each fitted deposit's settlement arm is compared against
that predictive: not by fitting them together, but by asking where each
deposit's posterior sits in the external distribution. A deposit far into
the tail is not thereby wrong -- the estimands differ, and the assays differ
more -- but it is a question worth having been asked before publication.

The subtotal rows the review prints ("In total (Austria)") are dropped. They
are sums of the rows above them and counting both would double every study
in the three tables that carry them.

Run:  PYTHONPATH=scripts python scripts/analyze_urban_rat_prior.py
      Progress goes to stderr, the result to stdout as JSON.
"""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

SEED = 20250101
SRC = Path("data/external/urban_rat_review_2026/review_fulltext.xml")
OUT = Path("results/urban_rat_review_2026")

#: What the six tables hold, pinned so a changed source fails loudly.
#:
#: The registry records "145 rows". That is the body-row count, and ten of
#: those are the review's own "In total (country)" subtotals, which are sums
#: of the rows above them. Counting them would enter ten countries twice and
#: inflate every denominator. The genuine study rows are 135. The registry's
#: "40 of 145 report zero positives" is the same slip: 39 of the 135 data
#: rows are zeros, and one subtotal is itself zero.
EXPECTED_BODY_ROWS = 145
EXPECTED_SUBTOTAL_ROWS = 10
EXPECTED_DATA_ROWS = 135
EXPECTED_ZERO_ROWS = 39

#: Tables 1 to 3 name one virus in the caption and carry no virus column.
#: Tables 4 to 6 carry one. The caption text is matched, not the label, as
#: the XML labels two of the six as "*" and "3.5".
CAPTION_VIRUS = (
    ("rat hepatitis e", "Rocahepevirus ratti"),
    ("seoul virus", "Seoul virus"),
    ("sars-cov-2", "SARS-CoV-2"),
)


def _text(fragment: str) -> str:
    return " ".join(re.sub(r"<[^>]+>", " ", fragment).split())


def _cells(row: str) -> list[str]:
    return [_text(c) for c in re.findall(r"<t[hd][ >].*?</t[hd]>", row, re.S)]


def parse(path: Path) -> pd.DataFrame:
    """Read the six tables into one tidy frame of positives and denominators."""
    xml = path.read_text(encoding="utf-8", errors="replace")
    records: list[dict] = []
    body = subtotals = 0
    for table in re.findall(r"<table-wrap[ >].*?</table-wrap>", xml, re.S):
        caption = _text(table).lower()
        implied = next((v for key, v in CAPTION_VIRUS if key in caption), None)
        rows = re.findall(r"<tr[ >].*?</tr>", table, re.S)
        if not rows:
            continue
        header = [h.lower() for h in _cells(rows[0])]

        def column(*names: str) -> int | None:
            for want in names:
                for i, h in enumerate(header):
                    if h.startswith(want):
                        return i
            return None

        i_pos = column("positive")
        i_n = column("rats tested", "samples")
        i_virus = column("virus")
        i_ref = column("ref")
        if i_pos is None or i_n is None:
            continue
        for row in rows[1:]:
            cells = _cells(row)
            body += 1
            if len(cells) <= max(i_pos, i_n):
                continue
            # Subtotals repeat the rows above them.
            if cells[0].lower().startswith("in total"):
                subtotals += 1
                continue
            try:
                positives, tested = int(cells[i_pos]), int(cells[i_n])
            except ValueError:
                continue
            if tested <= 0 or positives > tested:
                continue
            virus = cells[i_virus] if i_virus is not None and \
                len(cells) > i_virus else implied
            records.append({
                "country": re.sub(r"[^\w\s().-]", "", cells[0]).strip(),
                "virus": (virus or "unnamed").strip(),
                "reference": cells[i_ref] if i_ref is not None and
                len(cells) > i_ref else "",
                "positives": positives,
                "tested": tested,
            })
    frame = pd.DataFrame(records)
    frame.attrs["body_rows"] = body
    frame.attrs["subtotal_rows"] = subtotals
    return frame


def fit(frame: pd.DataFrame, seed: int = SEED) -> dict:
    """Hierarchical logistic fit with study and virus random effects.

    Non-centred on both, because a quarter of the rows are zeros and the
    virus groups are small; a centred parameterisation funnels badly here.
    """
    import pymc as pm

    study = pd.Categorical(frame["reference"].where(
        frame["reference"].str.len() > 0, frame["country"]))
    virus = pd.Categorical(frame["virus"])
    n_study, n_virus = len(study.categories), len(virus.categories)
    print(f"  {len(frame)} rows, {n_study} studies, {n_virus} viruses",
          file=sys.stderr)

    with pm.Model():
        mu = pm.Normal("mu", 0.0, 2.0)
        sd_study = pm.HalfNormal("sd_study", 1.0)
        sd_virus = pm.HalfNormal("sd_virus", 1.0)
        z_study = pm.Normal("z_study", 0.0, 1.0, shape=n_study)
        z_virus = pm.Normal("z_virus", 0.0, 1.0, shape=n_virus)
        logit = (mu + sd_study * z_study[study.codes]
                 + sd_virus * z_virus[virus.codes])
        pm.Binomial("obs", n=frame["tested"].to_numpy(),
                    p=pm.math.invlogit(logit),
                    observed=frame["positives"].to_numpy())
        idata = pm.sample(draws=3000, tune=3000, chains=4, cores=1,
                          target_accept=0.95, random_seed=seed,
                          progressbar=False)

    post = idata.posterior
    mu_d = post["mu"].to_numpy().ravel()
    s_study = post["sd_study"].to_numpy().ravel()
    s_virus = post["sd_virus"].to_numpy().ravel()

    # The predictive for a study and virus not in the table: both random
    # effects drawn afresh, which is what makes this usable as a prior.
    rng = np.random.default_rng(seed)
    new = mu_d + s_study * rng.standard_normal(mu_d.size) \
        + s_virus * rng.standard_normal(mu_d.size)
    predictive = 1.0 / (1.0 + np.exp(-new))
    typical = 1.0 / (1.0 + np.exp(-mu_d))

    import arviz as az
    summary = az.summary(idata, var_names=["mu", "sd_study", "sd_virus"])
    return {
        "n_rows": len(frame),
        "n_studies": int(n_study),
        "n_viruses": int(n_virus),
        "n_zero_rows": int((frame["positives"] == 0).sum()),
        "total_rats_tested": int(frame["tested"].sum()),
        "total_positive": int(frame["positives"].sum()),
        "typical_study_probability": {
            "mean": float(typical.mean()),
            "hdi_95": [float(np.quantile(typical, 0.025)),
                       float(np.quantile(typical, 0.975))]},
        "predictive_new_study_probability": {
            "mean": float(predictive.mean()),
            "hdi_95": [float(np.quantile(predictive, 0.025)),
                       float(np.quantile(predictive, 0.975))]},
        "between_study_sd_logit": float(s_study.mean()),
        "between_virus_sd_logit": float(s_virus.mean()),
        "convergence": {
            "max_rhat": float(summary["r_hat"].max()),
            "min_ess_bulk": float(summary["ess_bulk"].min()),
            "passes": bool(summary["r_hat"].max() <= 1.01
                           and summary["ess_bulk"].min() >= 400)},
        "predictive_draws": predictive,
    }


#: Where each fitted deposit keeps its settlement-arm posterior, and the
#: column holding it. The two library-level deposits store a probability
#: directly; the stratum deposits store the contrast and its two arms.
DEPOSIT_ARMS = {
    "he2022_game_animals":
        ("bayesian/habitat_contrast_draws.parquet", "p_settlement"),
    "wuhan_shenzhen_megacities":
        ("bayesian/habitat_contrast_draws.parquet", "p_settlement"),
    "shandong_vector_surveillance": ("analysis/contrast_draws.parquet", None),
    "cambodia_rodent_interfaces": ("analysis/contrast_draws.parquet", None),
    "madagascar_marojejy_landuse": ("analysis/contrast_draws.parquet", None),
}


def compare(predictive: np.ndarray) -> list[dict]:
    """Where each deposit's settlement arm sits in the external predictive.

    Not a joint fit. The quantile is reported so a reader can see that a
    deposit is unusual against this literature, and the differing estimand
    is carried alongside so the comparison cannot be read as a test.
    """
    rows = []
    for key, (rel, column) in DEPOSIT_ARMS.items():
        path = Path("results") / key / rel
        if not path.exists():
            rows.append({"deposit": key, "status": "not fitted here"})
            continue
        frame = pd.read_parquet(path)
        if column is not None and column in frame.columns:
            arm = frame[column].to_numpy()
            grain = "library carries a lineage"
        elif "exposed" in frame.columns:
            arm = frame["exposed"].to_numpy()
            grain = "animal positive for a pathogen"
        else:
            rows.append({"deposit": key, "status": "no settlement arm stored"})
            continue
        rows.append({
            "deposit": key,
            "grain": grain,
            "settlement_arm_mean": float(arm.mean()),
            "quantile_in_external_predictive":
                float((predictive < arm.mean()).mean()),
            "external_predictive_covers_arm": bool(
                np.quantile(predictive, 0.025) <= arm.mean()
                <= np.quantile(predictive, 0.975)),
        })
    return rows


def main() -> int:
    if not SRC.exists():
        print(f"missing {SRC}", file=sys.stderr)
        return 1
    print("parsing the review tables", file=sys.stderr)
    frame = parse(SRC)
    counted = {
        "body rows": (frame.attrs["body_rows"], EXPECTED_BODY_ROWS),
        "subtotal rows": (frame.attrs["subtotal_rows"],
                          EXPECTED_SUBTOTAL_ROWS),
        "data rows": (len(frame), EXPECTED_DATA_ROWS),
        "zero rows": (int((frame["positives"] == 0).sum()),
                      EXPECTED_ZERO_ROWS),
    }
    wrong = {k: v for k, v in counted.items() if v[0] != v[1]}
    if wrong:
        for name, (got, want) in wrong.items():
            print(f"  {name}: parsed {got}, expected {want}", file=sys.stderr)
        print("the tables have changed -- inspect before trusting this",
              file=sys.stderr)
        return 1

    (OUT / "analysis").mkdir(parents=True, exist_ok=True)
    frame.to_parquet(OUT / "analysis" / "review_rows.parquet", index=False)

    print("fitting the hierarchical model", file=sys.stderr)
    result = fit(frame, seed=SEED)
    predictive = result.pop("predictive_draws")
    pd.DataFrame({"p": predictive}).to_parquet(
        OUT / "analysis" / "external_prior_draws.parquet", index=False)

    result["deposit_comparison"] = compare(predictive)
    result["caveat"] = (
        "An external prior and a check, never a term in the main likelihood. "
        "The grain is a published study, the response is an animal positive "
        "by targeted assay, and every row is urban, so these rows carry no "
        "contrast arm and cannot be pooled with the deposits.")
    (OUT / "analysis" / "external_prior.json").write_text(
        json.dumps(result, indent=2))
    print(json.dumps(result, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
