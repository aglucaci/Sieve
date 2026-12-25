"""Leave-one-library-out model comparison, from the stored posterior draws.

The ladder in section 3.8 is scored by PSIS-LOO over library x lineage
*cells*.  Cells from one library are not independent — section 2.8 says so
directly — so cell-level LOO leaves out one cell while its 48 neighbours
stay in the training set, and a term that captures within-library structure
is scored on an easier task than the one the paper's claim implies.  The
reviewer's Major 9 asked for a grouped comparison for exactly this reason.

This script recomputes the comparison leaving out a whole library at a time.
It needs no refitting: the pointwise log-likelihood is stored for every
fitted model, so the cluster log-likelihood is the within-library sum, and
PSIS runs on that.  The approximation is the usual one and its diagnostic is
Pareto k, which is reported rather than assumed — clusters carry more weight
than single cells, so k degrades, and where it does the number is shown.

Run::

    python scripts/grouped_cv.py

Writes ``results/<deposit>/bayesian/grouped_loo.json`` per deposit and
prints the ladder under both groupings.

Dependencies, and why this file is a special case
-------------------------------------------------
This script needs ``requirements.txt``, not ``requirements-ci.txt``.  It is
the only script under ``scripts/`` that imports ArviZ, which the CI
dependency set deliberately excludes along with PyMC; every other analysis
script here needs nothing beyond numpy and pandas.  It also needs a built
``results/`` tree, which is gitignored.  So it neither runs nor is imported
in CI, and CI stays green because nothing reaches it.

That is a standing trap rather than a current defect.  ``tests/
test_screening.py`` loads ``analyze_shandong.py`` by file path with
``importlib`` to guard against drift between a script and the manuscript,
and that is the natural pattern to copy for this script.  Copying it here
imports this module, which imports ArviZ, which CI does not install — so the
test would pass locally and fail in CI with an ImportError that looks
unrelated to whatever change triggered it.  Before writing such a test,
either add ``arviz`` to ``requirements-ci.txt`` or move the ArviZ import
inside the functions that use it.
"""

from __future__ import annotations

import json
from itertools import pairwise
from pathlib import Path

import arviz as az
import numpy as np
import pandas as pd
import xarray as xr

ROOT = Path(__file__).resolve().parents[1]

# Deposit directory -> (label, frame stem, ladder rungs in order)
DEPOSITS = {
    "he2022_game_animals": (
        "He 2022 - game animals",
        "analysis_frame_lineage",
        ["M0", "M1", "M2", "M2H", "M3"],
    ),
    "wuhan_shenzhen_megacities": (
        "Xiang 2026 - Wuhan-Shenzhen",
        "analysis_frame_lineage",
        ["M0", "M3"],
    ),
}

GROUP_COLUMN = "library_id"


def _load_frame(deposit: str, stem: str) -> pd.DataFrame:
    path = ROOT / "results" / deposit / "matrix" / f"{stem}.parquet"
    if not path.exists():
        raise FileNotFoundError(path)
    return pd.read_parquet(path)


def _check_alignment(idata: az.InferenceData, frame: pd.DataFrame, model: str) -> None:
    """The log-likelihood's obs axis must be the frame's row order.

    Everything here depends on that correspondence, and nothing in the file
    records it, so it is checked against the observed outcomes rather than
    assumed.
    """
    observed = idata.observed_data["y"].values.ravel()
    expected = frame["y"].to_numpy()
    if observed.shape != expected.shape:
        raise AssertionError(
            f"{model}: observed y has {observed.shape} rows, the frame has "
            f"{expected.shape}; the two are not the same observation set"
        )
    if not np.array_equal(observed.astype(int), expected.astype(int)):
        raise AssertionError(
            f"{model}: observed y does not match the frame row for row, so the "
            "obs axis is not in frame order and grouping would be wrong"
        )


def grouped_loo(idata: az.InferenceData, groups: np.ndarray) -> az.ELPDData:
    """PSIS-LOO with the log-likelihood summed within each group."""
    loglik = idata.log_likelihood["y"]
    values = loglik.values  # (chain, draw, obs)
    codes, uniques = pd.factorize(groups)
    n_chain, n_draw, _ = values.shape
    summed = np.zeros((n_chain, n_draw, len(uniques)), dtype=values.dtype)
    for index in range(len(uniques)):
        summed[:, :, index] = values[:, :, codes == index].sum(axis=2)

    # The posterior rides along unchanged: az.loo derives the relative
    # effective sample size from it, and it must be the same reff the
    # cell-level comparison used, or the two are not comparable.
    clustered = az.InferenceData(
        posterior=idata.posterior,
        log_likelihood=xr.Dataset(
            {"y": (("chain", "draw", "group"), summed)},
            coords={
                "chain": loglik.coords["chain"].values,
                "draw": loglik.coords["draw"].values,
                "group": np.arange(len(uniques)),
            },
        ),
    )
    return az.loo(clustered, pointwise=True)


def _k_summary(elpd: az.ELPDData) -> dict:
    k = np.asarray(elpd.pareto_k)
    return {
        "max": float(k.max()),
        "above_0.7": int((k > 0.7).sum()),
        "above_1.0": int((k > 1.0).sum()),
        "n": int(k.size),
    }


def run_deposit(deposit: str, label: str, stem: str, rungs: list[str]) -> dict | None:
    base = ROOT / "results" / deposit / "bayesian"
    available = [m for m in rungs if (base / f"idata_{m}.nc").exists()]
    if not available:
        return None

    frame = _load_frame(deposit, stem)
    groups = frame[GROUP_COLUMN].astype(str).to_numpy()

    rows = []
    for model in available:
        idata = az.from_netcdf(base / f"idata_{model}.nc")
        if not hasattr(idata, "log_likelihood"):
            continue
        _check_alignment(idata, frame, model)
        cell = az.loo(idata, pointwise=True)
        lib = grouped_loo(idata, groups)
        rows.append(
            {
                "model": model,
                "cell_elpd": float(cell.elpd_loo),
                "cell_se": float(cell.se),
                "library_elpd": float(lib.elpd_loo),
                "library_se": float(lib.se),
                "cell_pareto_k": _k_summary(cell),
                "library_pareto_k": _k_summary(lib),
            }
        )

    out = {
        "deposit": deposit,
        "label": label,
        "group_column": GROUP_COLUMN,
        "n_cells": len(frame),
        "n_groups": int(pd.Series(groups).nunique()),
        "models": rows,
        "note": (
            "library_elpd is PSIS-LOO on the within-library sum of the "
            "pointwise log-likelihood: leave-one-library-out rather than "
            "leave-one-cell-out. No refitting; the draws are those of the "
            "reported fits."
        ),
    }
    (base / "grouped_loo.json").write_text(json.dumps(out, indent=2))
    return out


def _print(result: dict) -> None:
    print(f"\n{result['label']}  "
          f"({result['n_cells']} cells in {result['n_groups']} libraries)")
    print(f"  {'model':6s} {'cell ELPD':>12s} {'library ELPD':>14s} "
          f"{'cell k>0.7':>11s} {'lib k>0.7':>10s}")
    for row in result["models"]:
        print(f"  {row['model']:6s} {row['cell_elpd']:12.2f} "
              f"{row['library_elpd']:14.2f} "
              f"{row['cell_pareto_k']['above_0.7']:11d} "
              f"{row['library_pareto_k']['above_0.7']:10d}")

    rows = result["models"]
    if len(rows) < 2:
        return
    print(f"\n  {'step':18s} {'cell dELPD':>12s} {'library dELPD':>14s}")
    for before, after in pairwise(rows):
        step = f"{before['model']} -> {after['model']}"
        d_cell = after["cell_elpd"] - before["cell_elpd"]
        d_lib = after["library_elpd"] - before["library_elpd"]
        flag = "" if (d_cell > 0) == (d_lib > 0) else "   <- SIGN CHANGES"
        print(f"  {step:18s} {d_cell:+12.2f} {d_lib:+14.2f}{flag}")


def main() -> int:
    any_run = False
    for deposit, (label, stem, rungs) in DEPOSITS.items():
        if not (ROOT / "results" / deposit / "bayesian").exists():
            print(f"skip {deposit}: not built in this checkout")
            continue
        result = run_deposit(deposit, label, stem, rungs)
        if result is None:
            print(f"skip {deposit}: no stored inference data")
            continue
        any_run = True
        _print(result)
    if not any_run:
        print("nothing to do: results/ is not built in this checkout")
        return 0
    print("\nwrote grouped_loo.json per deposit")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
