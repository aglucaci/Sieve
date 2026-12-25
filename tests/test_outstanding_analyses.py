"""Tests for the three analyses the screening left outstanding.

Each of these scripts reads a file that is not in the repository: the
Guangdong workbooks and the review's JATS XML both live under
`data/external/`, which is gitignored. So nothing here touches the real
inputs. What is tested is the logic that would be wrong silently -- the
bound's own mathematics, the parser's handling of the review's subtotal
rows, and the bookkeeping that keeps a pooled estimate from being quoted
as though the deposits shared an estimand.
"""
from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parent.parent


def _module(stem: str):
    """Load a top-level script by path, without importing the package."""
    path = ROOT / "scripts" / f"{stem}.py"
    spec = importlib.util.spec_from_file_location(f"t_{stem}", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_guangdong_bound_brackets_every_assignment() -> None:
    """The free bound must contain the site-constrained one.

    The free bound maximises over every assignment of libraries to arms.
    Holding libraries at one coordinate to one arm only removes candidates,
    so the constrained extremes can never sit outside the free ones. If
    that ever fails the sweep is not computing a bound at all, and the
    conclusion drawn from it -- whether the missing labels could matter --
    would be unfounded.
    """
    m = _module("bound_guangdong")
    rng = np.random.default_rng(0)
    rate = rng.beta(1.5, 40.0, size=300)
    sites = np.repeat(np.arange(30), 10)

    free = m.sweep(rate, None)
    held = m.sweep(rate, sites)

    for row in free + held:
        assert row["max_contrast"] >= row["min_contrast"], row

    free_span = max(r["max_contrast"] - r["min_contrast"] for r in free)
    held_span = max(r["max_contrast"] - r["min_contrast"] for r in held)
    assert held_span <= free_span + 1e-12, (held_span, free_span)
    assert max(r["max_contrast"] for r in held) <= \
        max(r["max_contrast"] for r in free) + 1e-12
    assert min(r["min_contrast"] for r in held) >= \
        min(r["min_contrast"] for r in free) - 1e-12


def test_guangdong_free_bound_is_the_sorted_extreme() -> None:
    """The sharp extreme for a split of size k is the k highest rates.

    Checked against a direct search on a small case, because the sweep
    asserts sharpness rather than approximating it.
    """
    m = _module("bound_guangdong")
    rate = np.array([0.0, 0.1, 0.2, 0.3, 0.9])
    row = next(r for r in m.sweep(rate, None) if r["n_settlement"] == 2)
    best = max(np.mean(rate[list(c)]) - np.mean(np.delete(rate, list(c)))
               for c in __import__("itertools").combinations(range(5), 2))
    assert row["max_contrast"] == pytest.approx(best, abs=1e-12)


def test_urban_rat_parser_drops_the_reviews_own_subtotals() -> None:
    """A row the review prints as a country total is not a study.

    Counting them double-enters every country that has one, which is the
    slip the registry note carried: 145 body rows against 135 real ones.
    """
    m = _module("analyze_urban_rat_prior")
    xml = """<article><table-wrap><label>Table 1</label>
    <caption><p>Prevalence of Seoul virus in rats.</p></caption><table>
    <tr><th>Country</th><th>Positive rats</th><th>Rats tested</th>
        <th>Ref</th></tr>
    <tr><td>Austria</td><td>0</td><td>96</td><td>[23]</td></tr>
    <tr><td>Austria</td><td>7</td><td>43</td><td>[24]</td></tr>
    <tr><td>In total (Austria)</td><td>7</td><td>139</td><td></td></tr>
    </table></table-wrap></article>"""
    path = ROOT / "tests" / "_tmp_review.xml"
    try:
        path.write_text(xml)
        frame = m.parse(path)
    finally:
        path.unlink(missing_ok=True)

    assert len(frame) == 2, frame
    assert frame.attrs["body_rows"] == 3
    assert frame.attrs["subtotal_rows"] == 1
    # The denominator must be the studies', not the studies' plus the total.
    assert int(frame["tested"].sum()) == 139
    assert int(frame["positives"].sum()) == 7
    # A zero with a denominator is a record, not a missing value.
    assert int((frame["positives"] == 0).sum()) == 1
    assert set(frame["virus"]) == {"Seoul virus"}


def test_urban_rat_counts_are_pinned_to_the_published_tables() -> None:
    """The four counts are asserted in the script, not left to drift."""
    m = _module("analyze_urban_rat_prior")
    assert m.EXPECTED_BODY_ROWS == 145
    assert m.EXPECTED_SUBTOTAL_ROWS == 10
    assert m.EXPECTED_DATA_ROWS == 135
    assert m.EXPECTED_ZERO_ROWS == 39
    assert (m.EXPECTED_DATA_ROWS + m.EXPECTED_SUBTOTAL_ROWS
            == m.EXPECTED_BODY_ROWS)


def test_heterogeneity_names_an_estimand_for_every_deposit() -> None:
    """No deposit may enter the pooled model without its estimand recorded.

    The pooled mean averages five different questions. It is only safe to
    publish beside the statement of what each deposit actually contrasts,
    so a deposit added to SOURCES without an ESTIMAND entry fails here.
    """
    m = _module("analyze_heterogeneity")
    assert set(m.SOURCES) == set(m.ESTIMAND), (
        set(m.SOURCES) ^ set(m.ESTIMAND))
    for key, text in m.ESTIMAND.items():
        assert "minus" in text, (key, text)
        assert ("library carries a lineage" in text
                or "animal positive" in text), (key, text)


def test_heterogeneity_marks_the_pooled_mean_as_unquotable() -> None:
    """The pooled key carries its own warning into any output that uses it.

    The key name is checked in the source because it is only built while
    sampling, which these tests do not do. The reasoning is checked on the
    loaded docstring rather than on the file's text, so that rewrapping a
    string literal cannot fail the test.
    """
    m = _module("analyze_heterogeneity")
    source = (ROOT / "scripts" / "analyze_heterogeneity.py").read_text()
    assert "pooled_mean_DO_NOT_QUOTE_ALONE" in source
    doc = " ".join(m.__doc__.split())
    assert "do not share an estimand" in doc, doc[:200]
    assert "Tau is the quantity of interest here, not the pooled mean" in doc


def test_an_inapplicable_restriction_is_never_a_silent_pass_through():
    """A restriction that cannot be evaluated must not return every row.

    `no_pools` previously returned the unrestricted frame whenever the host
    table was missing, so the caller fitted all 10,094 pooled cells and
    labelled the result "no_pools". A pooled-library analysis published as a
    pools-excluded one is the worst available outcome, and it is invisible
    in the output: the row looks like an ordinary successful fit.
    """
    import pandas as pd
    import pytest

    from sieve.quantify.matrix import RestrictionNotApplicable, apply_restriction

    frame = pd.DataFrame({
        "host_id": ["h1", "h2", "h3"],
        "habitat": ["settlement", "wild", "settlement"],
        "y": [0, 1, 0],
        "virus_unit": ["v1", "v1", "v2"],
    })

    # No host table at all.
    with pytest.raises(RestrictionNotApplicable):
        apply_restriction(frame, "no_pools", {})

    # A host table that cannot answer the question.
    with pytest.raises(RestrictionNotApplicable):
        apply_restriction(frame, "no_pools",
                          {"hosts": pd.DataFrame({"host_id": ["h1"]})})

    # When it *can* be answered, it restricts rather than raising.
    hosts = pd.DataFrame({"host_id": ["h1", "h2", "h3"],
                          "pool_status": ["individual", "pool", "individual"]})
    got = apply_restriction(frame, "no_pools", {"hosts": hosts})
    assert sorted(got["host_id"]) == ["h1", "h3"]

    # Every animal pooled is an empty frame, not an exception: the question
    # was answerable and the answer is "none remain".
    all_pooled = pd.DataFrame({"host_id": ["h1", "h2", "h3"],
                               "pool_status": ["pool"] * 3})
    assert len(apply_restriction(frame, "no_pools", {"hosts": all_pooled})) == 0
