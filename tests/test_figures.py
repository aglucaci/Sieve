"""QC gates, connectivity, validation and reporting tests.

The reporting tests exist mainly to pin down one behaviour: a missing analysis
must produce a visible "NOT GENERATED" artifact, never a plausible-looking
number.
"""

from __future__ import annotations

import ast
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from sieve.connectivity.compute import (
    connectivity_matrix,
    host_lineage_probabilities,
    permutation_null,
)
from sieve.core.config import load_config
from sieve.core.io import write_table
from sieve.evolution.hostphylo import newick_to_covariance, parse_newick
from sieve.qc.gates import evaluate_gates
from sieve.reporting import figures
from sieve.reporting.artifacts import ArtifactStore
from sieve.reporting.figures import build_figures
from sieve.reporting.legends import build_legends
from sieve.reporting.tables import build_tables
from sieve.validation.crossval import calibration_curve, scoring_rules


# ---------------------------------------------------------------------------
# QC gates
# ---------------------------------------------------------------------------
def test_all_gates_evaluate(tables):
    report = evaluate_gates(tables, load_config("qc_gates"))
    assert len(report.results) == 7
    assert {r.gate_id for r in report.results} == {f"G{i}" for i in range(1, 8)}
    for r in report.results:
        assert r.status in {"pass", "fail", "warn"}
        assert isinstance(r.metrics, dict)


def test_gate_failure_blocks_the_primary_model(tables):
    """Remove the habitat labels and G4 must fail, stopping the primary model."""
    broken = {k: v.copy() for k, v in tables.items()}
    broken["sites"]["habitat"] = "unknown"
    report = evaluate_gates(broken, load_config("qc_gates"))
    g4 = next(r for r in report.results if r.gate_id == "G4")
    assert not g4.passed and g4.critical
    assert report.primary_model_allowed is False


def test_gate_g3_fails_without_valid_negatives(tables):
    broken = {k: v.copy() for k, v in tables.items()}
    det = broken["detections"]
    det.loc[det["detection"] == "negative", "detection"] = "unassessable"
    det.loc[det["detection"] == "unassessable", "y"] = np.nan
    report = evaluate_gates(broken, load_config("qc_gates"))
    g3 = next(r for r in report.results if r.gate_id == "G3")
    assert not g3.passed


def test_gates_never_raise_on_empty_tables():
    empty = {k: pd.DataFrame() for k in
             ("sites", "hosts", "libraries", "viruses", "detections", "ecology", "crosswalk")}
    report = evaluate_gates(empty, load_config("qc_gates"))
    assert len(report.results) == 7
    assert report.primary_model_allowed is False


# ---------------------------------------------------------------------------
# connectivity
# ---------------------------------------------------------------------------
@pytest.fixture(scope="module")
def posterior(analysis_frame):
    from sieve.bayesian.design import build_design
    from sieve.bayesian.fit import fit_model
    from sieve.core.config import resolve_variant

    frame = analysis_frame["frame"]
    terms = load_config("model_comparisons")["models"]["M3"]["terms"]
    design = build_design(frame, terms, model_name="M3")
    priors = resolve_variant(load_config("priors"), "regularizing")
    return fit_model(design, priors,
                     sampler={"draws": 100, "tune": 100, "chains": 2, "seed": 4},
                     engine="polya_gamma_gibbs")


def test_connectivity_matrix_is_symmetric_and_bounded(posterior, analysis_frame):
    frame = analysis_frame["frame"]
    pred = host_lineage_probabilities(posterior, frame, habitat="settlement", seed=2)
    C = connectivity_matrix(pred["p"])
    n_hosts = len(pred["hosts"])
    n_lineages = len(pred["lineages"])
    assert C.shape == (posterior["beta"].shape[0] * posterior["beta"].shape[1],
                       n_hosts, n_hosts)
    assert np.allclose(C, np.transpose(C, (0, 2, 1)))
    # C_ij is a sum of products of probabilities, so it cannot exceed n_lineages.
    assert (C >= 0).all() and (C <= n_lineages + 1e-9).all()


def test_marginal_null_differs_from_the_fitted_model(posterior, analysis_frame):
    frame = analysis_frame["frame"]
    full = host_lineage_probabilities(posterior, frame, habitat="settlement", seed=2)
    null = host_lineage_probabilities(posterior, frame, habitat="settlement", seed=2,
                                      drop_interaction=True)
    assert not np.allclose(full["p"], null["p"])


def test_permutation_null_preserves_sampling(analysis_frame):
    frame = analysis_frame["frame"]
    result = permutation_null(frame, n_permutations=25, seed=1)
    assert result["status"] == "ok"
    table = result["table"]
    assert {"observed_co_detection", "null_mean", "z_score", "p_upper_tail"}.issubset(table.columns)
    assert ((table["p_upper_tail"] >= 0) & (table["p_upper_tail"] <= 1)).all()


# ---------------------------------------------------------------------------
# validation
# ---------------------------------------------------------------------------
def test_scoring_rules_reward_a_better_model():
    rng = np.random.default_rng(0)
    y = (rng.random(500) < 0.3).astype(float)
    good = np.tile(np.where(y > 0.5, 0.9, 0.1), (20, 1))
    bad = np.full((20, 500), 0.5)
    g, b = scoring_rules(y, good), scoring_rules(y, bad)
    assert g["elpd"] > b["elpd"]
    assert g["brier"] < b["brier"]
    assert g["auc"] > b["auc"]


def test_calibration_curve_is_well_formed():
    rng = np.random.default_rng(2)
    p = rng.random(1000)
    y = (rng.random(1000) < p).astype(float)
    curve = calibration_curve(y, p, n_bins=5)
    assert len(curve) <= 5
    assert curve["n"].sum() == 1000
    assert (curve["observed_frequency"].between(0, 1)).all()
    assert abs(curve["calibration_error"]).max() < 0.25


# ---------------------------------------------------------------------------
# host phylogeny
# ---------------------------------------------------------------------------
def test_newick_parsing_and_covariance():
    newick = "((Rhinolophus_sinicus:0.1,Rhinolophus_affinis:0.1):0.3,Myotis_davidii:0.4);"
    root = parse_newick(newick)
    assert len(root.children) == 2
    cov = newick_to_covariance(newick)
    assert cov["n_species"] == 3
    matrix = np.asarray(cov["matrix"])
    assert np.allclose(np.diag(matrix), 1.0)
    assert np.allclose(matrix, matrix.T)
    species = cov["species"]
    i, j = species.index("Rhinolophus sinicus"), species.index("Rhinolophus affinis")
    k = species.index("Myotis davidii")
    assert matrix[i, j] > matrix[i, k], "sister taxa must covary more"


def test_malformed_newick_raises():
    with pytest.raises(ValueError):
        parse_newick("((A:0.1,B:0.2)")


def test_missing_species_are_reported_not_imputed():
    cov = newick_to_covariance("(A:0.1,B:0.2);", species=["A", "B", "C"])
    assert cov["missing_species"] == ["C"]
    assert cov["n_species"] == 2


# ---------------------------------------------------------------------------
# reporting
# ---------------------------------------------------------------------------
def test_missing_analyses_produce_not_generated_artifacts(tmp_path):
    """An empty results tree must still produce labelled, honest outputs."""
    store = ArtifactStore(tmp_path / "results")
    config = load_config("figures")
    out = tmp_path / "out"

    figures = build_figures(store, config, out)
    # Conclusions-first set: Figure1 is the result, 2-5 support it, 6 is the
    # demoted connectivity figure and 7 the evolution placeholder.
    assert set(figures) == {"Figure1", "Figure2", "Figure3", "Figure4",
                            "Figure5", "Figure6", "Figure7"}
    assert all(f["status"] != "ok" for f in figures.values())
    for result in figures.values():
        assert result["files"], "a placeholder figure must still be written"
        assert result.get("missing")

    tables = build_tables(store, config, out)
    assert all(t["status"] == "not_generated" for t in tables.values())
    assert all(t.get("reason") for t in tables.values())

    legends = build_legends(store, config, figures, out)
    for name, legend in legends.items():
        text = Path(legend["path"]).read_text()
        assert "NOT GENERATED" in text
        assert "No sample size" in text
        # Nothing that could be mistaken for a result.
        assert "95% HDI" not in text


def test_reporting_marks_synthetic_runs(tmp_path, tables, analysis_frame):
    results = tmp_path / "results"
    for name, df in tables.items():
        write_table(df, results / "processed" / name)
    write_table(analysis_frame["frame"], results / "matrix" / "analysis_frame_lineage")
    (results / "matrix").mkdir(parents=True, exist_ok=True)
    (results / "matrix" / "matrix_metadata_lineage.json").write_text(
        json.dumps({"synthetic": True, "summary": analysis_frame["summary"]})
    )
    store = ArtifactStore(results)
    assert store.is_synthetic() is True

    config = load_config("figures")
    figures = build_figures(store, config, tmp_path / "out")
    legends = build_legends(store, config, figures, tmp_path / "out")
    text = Path(legends["Figure1"]["path"]).read_text()
    assert "SYNTHETIC DATA" in text


def test_every_glyph_the_figures_use_exists_in_the_figure_font():
    """No figure may print a character the configured font lacks.

    Matplotlib draws a missing glyph as a box spelling out the codepoint,
    which looks like a corrupt file rather than a typo. Two shipped: a U+2192
    arrow in a caption lead, and a U+25CF marker in an italic tick label.

    Reading the font's charmap is not enough to catch the second. The font
    resolves to Helvetica.ttc, a collection, and FT2Font opens its first face
    whatever style is asked for -- so the charmap always answers for the
    regular face while the text was drawn in the italic one. This renders
    instead, in every style the module uses, and trusts matplotlib's own
    missing-glyph warning.
    """
    import re
    import warnings

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    source = Path(figures.__file__).read_text()
    literals = re.findall(r'"(?:[^"\\\n]|\\.)*"|\'(?:[^\'\\\n]|\\.)*\'', source)
    used: set[str] = set()
    for lit in literals:
        try:
            text = ast.literal_eval(lit)
        except (ValueError, SyntaxError):
            continue
        used.update(ch for ch in text if ord(ch) > 0x7F)
    assert used, "no non-ASCII characters found; the scan is broken"

    # The family must be set through rcParams, exactly as the module sets it.
    # Passing family=[...] to the artist turns on per-character fallback down
    # the list, so DejaVu Sans rescues every glyph and the check passes while
    # the real figures still print boxes.
    family = load_config("figures")["style"]["font_family"]
    probe = "".join(sorted(used))
    missing: list[str] = []
    with matplotlib.rc_context({"font.family": "sans-serif",
                                "font.sans-serif": family}):
        for style in ("normal", "italic"):
            for weight in ("normal", "bold"):
                fig = plt.figure()
                fig.text(0.1, 0.5, probe, style=style, weight=weight)
                with warnings.catch_warnings(record=True) as caught:
                    warnings.simplefilter("always")
                    fig.canvas.draw()
                for w in caught:
                    if "missing from font" in str(w.message):
                        missing.append(f"{style}/{weight}: {w.message}")
                plt.close(fig)

    assert not missing, "characters the figure font cannot draw:\n" + "\n".join(missing)


def test_a_wild_reference_arm_is_declared_not_guessed(tmp_path) -> None:
    """Figure 1's both-arms claim cannot be read off the arm names.

    Every stratum deposit contrasts settlement against `non_built`, but that
    arm is farmland for two of them and semi-intact forest inside a national
    park for the third. The banner used to match on the literal pair
    {settlement, wild}, so a deposit that really did hold both poles was
    counted as holding neither and the figure asserted the opposite of its
    own data. A deposit now says so, and the default stays False.
    """
    import json

    from sieve.reporting.artifacts import ArtifactStore, StratumStore

    root = tmp_path / "deposit"
    (root / "analysis").mkdir(parents=True)
    body = {"difference_mean": -0.04, "hdi_95_low": -0.13, "hdi_95_high": 0.05,
            "contrast": {"exposed": "settlement", "reference": "non_built"}}
    (root / "analysis" / "contrast.json").write_text(json.dumps(body))

    # Absent means absent: a deposit that never declares it is not wild.
    assert StratumStore(root).reference_includes_wild() is False
    # A library-level deposit names the arm `wild` and never needs the flag.
    assert ArtifactStore(root).reference_includes_wild() is False

    (root / "analysis" / "contrast.json").write_text(
        json.dumps({**body, "reference_includes_wild": True}))
    assert StratumStore(root).reference_includes_wild() is True


def test_madagascar_declares_its_wild_arm() -> None:
    """The one deposit that holds both poles has to say so in its output.

    Figure 1's headline sentence depends on this flag. If the fitter stops
    emitting it the figure quietly reverts to claiming that no deposit holds
    both arms, which is the error this test exists to catch.
    """
    from pathlib import Path

    src = (Path(__file__).resolve().parent.parent / "scripts"
           / "analyze_madagascar.py").read_text()
    assert '"reference_includes_wild": True,' in src


def test_supplementary_figures_are_numbered_once_each_and_in_order() -> None:
    """Two figures once shared the label S1, and two more shared S2.

    The manuscript spelled the same position two ways -- "Supplementary
    Figure 1" for one figure and "Figure S1" for a different one -- so a
    reader following a citation reached the wrong figure, and one cited
    figure had no caption at all. This pins the whole scheme: one spelling,
    each number captioned exactly once, every caption cited exactly once,
    and citations and captions both running in ascending order.
    """
    import re
    from pathlib import Path

    docs = Path(__file__).resolve().parent.parent / "docs"
    doc = (docs / "MANUSCRIPT.md").read_text()
    supp = (docs / "SUPPLEMENTARY.md").read_text()

    # One spelling only, in both documents. The other created the collision.
    assert "Supplementary Figure" not in doc
    assert "Supplementary Figure" not in supp

    # The legends live in the supplementary document, in order, and nowhere
    # else: a legend left behind in the manuscript would be a second copy
    # free to drift from this one.
    captions = re.findall(r"^\*\*Figure (S\d+) \u2014 ", supp, re.M)
    assert captions == ["S1", "S2", "S3", "S4"], captions
    assert not re.findall(r"^\*\*Figure S\d+ \u2014 ", doc, re.M)

    # Each must still be cited in the manuscript body, before the pointer
    # to the supplementary document, in the order a reader meets them.
    body = doc[:doc.index("The supplementary figures are in a separate")]
    first_seen: list[str] = []
    for m in re.finditer(r"Figure (S\d+)", body):
        if m.group(1) not in first_seen:
            first_seen.append(m.group(1))
    assert first_seen == ["S1", "S2", "S3", "S4"], first_seen


def test_every_supplementary_figure_reaches_the_manuscript_folder() -> None:
    """A cited figure must travel with the manuscript, or be named missing.

    Two supplementary figures are written by their own scripts into their
    own directories rather than by `sieve report`. They were cited in the
    text and absent from docs/figures/, so the manuscript folder was
    incomplete in a way nothing checked.
    """
    import json
    from pathlib import Path

    root = Path(__file__).resolve().parent.parent
    manifest = json.loads((root / "docs" / "figures" / "MANIFEST.json").read_text())
    present = {c["figure"] for c in manifest["copied"]}
    missing = {s["figure"] for s in manifest["not_generated"]}

    # Every supplementary figure is accounted for, as a file or as a reason.
    assert {"S1", "S2", "S3", "S4"} <= {
        f.removeprefix("Figure") for f in present | missing}
    # The report's own numbering must not leak into the folder.
    assert not {f for f in present | missing if f in ("Figure6", "Figure7")}
    # A figure that was not generated is named, never copied.
    assert "FigureS2" in missing and "FigureS2" not in present
    for name in present:
        for f in (root / "docs" / "figures").glob(f"{name}.pdf"):
            assert f.stat().st_size > 0


def test_drawn_titles_use_the_manuscript_label_not_the_internal_key() -> None:
    """The label printed on a figure is the one a reader matches to the text.

    The report numbers its own figures 1-7 and drew "Figure 6" on the page
    that the manuscript cites as Figure S1, so the file delivered under the
    supplementary name carried a different number on its face. The artifact
    key stays Figure6 -- it names source tables throughout the module -- but
    nothing a reader sees may use it.
    """
    from pathlib import Path

    from sieve.reporting.figures import DISPLAY_NAMES  # noqa: F401

    root = Path(__file__).resolve().parent.parent
    figures = (root / "scripts" / "sieve" / "reporting" / "figures.py").read_text()
    for drawn in ("Figure 6 \u00b7", "Figure 7 \u00b7",
                  '"Figure 6:', '"Figure 7:'):
        assert drawn not in figures, drawn
    assert "Figure S1 \u00b7 Posterior cross-host connectivity" in figures
    assert "Figure S2 \u00b7 Viral evolutionary structure" in figures

    # The two standalone scripts must agree with their own filenames. They
    # write the separator as a source escape where figures.py writes it
    # literally, so compare on a source with escapes decoded.
    for script, label in (("figure_simulation.py", "S3"),
                          ("figure_shandong.py", "S4")):
        raw = (root / "scripts" / script).read_text()
        src = raw.encode().decode("unicode_escape")
        assert f"Figure {label} \u00b7" in src, script
        assert f"FigureS{label[1]}_" in raw, script
        for other in ("S1", "S2", "S3", "S4"):
            if other != label:
                assert f"Figure {other}" not in src, (script, other)


def test_every_figure_is_embedded_beside_its_own_legend() -> None:
    """A figure and its legend must travel as a pair in the built document.

    The manuscript used to name its figures and ship them separately, so a
    reader had to match legend to file by hand and a renumbering could put
    a legend under the wrong picture without anything failing. Each picture
    is now checked to be followed by the legend that belongs to it.
    """
    import re
    import zipfile
    from pathlib import Path

    root = Path(__file__).resolve().parent.parent
    expected = {"docs/MANUSCRIPT.docx": ["Figure 1", "Figure 2", "Figure 3",
                                         "Figure 4", "Figure 5"],
                # S2 was never generated, so it has a legend and no picture.
                "docs/SUPPLEMENTARY.docx": ["Figure S1", "Figure S3",
                                            "Figure S4"]}
    for name, want in expected.items():
        path = root / name
        assert path.exists(), name
        xml = zipfile.ZipFile(path).read("word/document.xml").decode()
        paras = re.findall(r"<w:p[ >].*?</w:p>", xml, re.S)

        followed = []
        for i, p in enumerate(paras):
            if "<wp:inline" not in p:
                continue
            for q in paras[i + 1:]:
                text = "".join(
                    re.findall(r"<w:t[^>]*>([^<]*)</w:t>", q)).strip()
                if text:
                    followed.append(text)
                    break
        assert len(followed) == len(want), (name, len(followed), len(want))
        for text, label in zip(followed, want):
            assert text.startswith(f"{label} \u2014 "), (name, label, text[:40])

        # Sized to the text block this build sets, not to pandoc's default.
        widths = {int(m.group(1)) for m in
                  re.finditer(r'<wp:extent cx="(\d+)"', xml)}
        assert widths == {round(6.5 * 914400)}, (name, widths)


def test_the_inline_figures_are_small_enough_to_track() -> None:
    """The embedded copies are tracked, so their size is a real cost.

    The 400 dpi originals are about half a megabyte each and stay
    untracked. These are what the documents embed and what a fresh
    checkout needs, so they are kept small on purpose; this fails if that
    stops being true rather than letting the repository grow quietly.
    """
    from pathlib import Path

    inline = (Path(__file__).resolve().parent.parent
              / "docs" / "figures" / "inline")
    files = sorted(inline.glob("Figure*.png"))
    assert files, "no inline figures; run scripts/sync_manuscript_figures.py"
    total = sum(f.stat().st_size for f in files)
    assert total < 2 * 1024 * 1024, f"{total/1024/1024:.2f} MB in {inline}"
    for f in files:
        assert f.stat().st_size < 400 * 1024, f.name


def test_panel_d_draws_the_grid_whenever_any_deposit_has_one():
    """Figure 5d must show the draw-sensitivity grid its legend describes.

    The grid is written for whichever deposit's result was in question, which
    need not be the primary one. The panel previously consulted only the
    primary store, so in the combined report -- where He is primary and the
    grid belongs to Xiang -- it silently fell through to the held-out folds
    and was published under a legend describing the grid. The figure and its
    caption disagreed, which is the failure this guards.
    """
    root = Path(__file__).resolve().parent.parent
    tables = root / "results" / "report" / "tables"
    if not tables.exists():  # pragma: no cover - results/ is not tracked
        pytest.skip("report tables not built in this checkout")

    grid_anywhere = list(root.glob(
        "results/*/bayesian/draw_sensitivity.parquet"))
    if not grid_anywhere:  # pragma: no cover
        pytest.skip("no deposit has a draw-sensitivity grid")

    assert (tables / "Figure5d_draw_sensitivity.parquet").exists(), (
        "a deposit has a draw-sensitivity grid but the combined report's "
        "panel d did not draw it")

    doc = (root / "docs" / "FRONTIERS_MANUSCRIPT.md").read_text()
    grid = pd.read_parquet(tables / "Figure5d_draw_sensitivity.parquet")
    # The legend's two headline counts must match the panel's own data.
    assert str(len(grid)) in doc, f"{len(grid)} fits not stated in the legend"
    failed = int((~grid["converged"]).sum())
    assert str(failed) in doc, (
        f"{failed} non-converged fits not stated in the legend")
