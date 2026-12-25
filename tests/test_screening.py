"""The constraint-2 screener.

The two controls that matter are real files, not synthetic ones: Xin et al.'s
matrix must screen as suitable and BtCN-Virome's metadata must not. Those live
outside the repo, so the equivalent *shapes* are reconstructed here.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from sieve.acquire.screen import (
    classify_layout,
    screen_dataframe,
    screen_path,
    screen_report_markdown,
)


def _detection_matrix(n_virus=76, n_sample=653, zero_fraction=0.977, seed=0):
    """A lineage x sample matrix shaped like fig2_RPM_Table.csv."""
    rng = np.random.default_rng(seed)
    cells = rng.random((n_virus, n_sample))
    values = np.where(cells < zero_fraction, 0.0, rng.random((n_virus, n_sample)) * 500)
    cols = [f"M2112DBH{i:03d}" for i in range(n_sample)]
    return pd.DataFrame(values, columns=cols,
                        index=[f"Virus {i}" for i in range(n_virus)])


def _covariate_table():
    """A pool x covariate table shaped like BtCN-Virome's intestine.txt."""
    rng = np.random.default_rng(1)
    names = ["tv", "srs10", "H10", "hurs10", "pet10", "pr10", "rsds10", "sfcwind10",
             "tas10", "tasmax10", "tasmin10", "vpd10", "nt", "sl", "gm", "cy", "sy",
             "bx", "ld", "btsm", "sd"]
    data = {n: rng.random(27) for n in names}
    data["Pool_code"] = [f"P{i:03d}" for i in range(27)]
    return pd.DataFrame(data)


# --- the two controls ------------------------------------------------------


def test_zero_inclusive_matrix_is_suitable():
    res = screen_dataframe(_detection_matrix())
    assert res.layout == "wide_matrix"
    assert res.verdict == "suitable"
    assert res.zero_fraction > 0.9


def test_covariate_table_is_not_a_detection_matrix():
    """21 numeric columns of climate and land cover are not detection cells.

    This is the failure that matters: a 'mostly numeric columns' rule calls
    this a matrix, runs the zero-rate test on land-cover proportions and
    returns a confident, meaningless verdict.
    """
    res = screen_dataframe(_covariate_table())
    assert res.layout == "annotation_only"
    assert res.verdict == "unsuitable"
    assert res.zero_fraction is None


# --- the shapes that must be rejected --------------------------------------


def test_positives_only_matrix_is_unsuitable():
    """Every cell positive means absence was never recorded."""
    df = _detection_matrix(n_virus=20, n_sample=40, zero_fraction=0.0)
    res = screen_dataframe(df)
    assert res.verdict == "unsuitable"
    assert "no explicit zeros" in " ".join(res.reasons)


def test_long_detection_table_is_unsuitable():
    df = pd.DataFrame({
        "library_id": [f"L{i}" for i in range(60)],
        "virus_name": ["Rodent astrovirus 1"] * 60,
        "rpm": np.linspace(1, 100, 60),
    })
    layout, _ = classify_layout(df)
    assert layout == "long_detections"
    res = screen_dataframe(df)
    assert res.verdict == "unsuitable"
    assert "never tested" in " ".join(res.reasons)


def test_sparse_matrix_is_undetermined_not_suitable():
    """A low zero rate is a reason to look, not a reason to proceed."""
    res = screen_dataframe(_detection_matrix(n_virus=30, n_sample=40, zero_fraction=0.2))
    assert res.verdict == "undetermined"


def test_empty_table_is_unsuitable():
    assert screen_dataframe(pd.DataFrame()).verdict == "unsuitable"


# --- covariate reporting ---------------------------------------------------


def test_missing_covariates_are_reported_even_when_suitable():
    res = screen_dataframe(_detection_matrix(n_virus=12, n_sample=30))
    assert res.verdict == "suitable"
    assert not res.has_depth_column
    assert "depth" in " ".join(res.notes)


def test_covariate_columns_are_named_when_present():
    df = _detection_matrix(n_virus=12, n_sample=30)
    df["read_depth"] = 1_000_000
    df["habitat"] = "settlement"
    df["host_species"] = "Rattus norvegicus"
    res = screen_dataframe(df)
    assert res.has_depth_column and res.has_habitat_column and res.has_host_column
    assert "read_depth" in res.depth_columns


# --- file handling ---------------------------------------------------------


def test_missing_file_is_undetermined_not_an_exception():
    res = screen_path("/nonexistent/path/to/table.csv")
    assert len(res) == 1 and res[0].verdict == "undetermined"


def test_unparseable_file_is_undetermined(tmp_path):
    bad = tmp_path / "broken.csv"
    bad.write_bytes(b"\x00\x01\x02 not a table at all \xff\xfe")
    res = screen_path(bad)
    assert res[0].verdict in {"undetermined", "unsuitable"}


def test_directory_screens_every_table(tmp_path):
    _detection_matrix(n_virus=12, n_sample=30).to_csv(tmp_path / "matrix.csv")
    _covariate_table().to_csv(tmp_path / "covariates.csv", index=False)
    res = screen_path(tmp_path)
    assert len(res) == 2
    assert {r.verdict for r in res} == {"suitable", "unsuitable"}


def test_result_is_json_serializable():
    import json
    json.dumps(screen_dataframe(_detection_matrix(n_virus=5, n_sample=20)).to_dict())


def test_report_states_what_a_verdict_does_not_mean():
    """A 'suitable' verdict is about shape only; the report must say so."""
    md = screen_report_markdown([screen_dataframe(_detection_matrix(n_virus=8, n_sample=25))])
    assert "does not mean" in md.lower()
    assert "shape" in md.lower()


@pytest.mark.parametrize("blank", ["", "NA", "n/a", "ND", "unknown"])
def test_blank_markers_are_not_counted_as_absence(blank):
    """A blank is 'not recorded', which is the opposite of a recorded zero."""
    df = pd.DataFrame({f"S{i:03d}": [blank] * 4 for i in range(20)})
    res = screen_dataframe(df)
    assert res.verdict != "suitable"


# --- the scan runner -------------------------------------------------------


def _registry(**over):
    cfg = {
        "controls": {"positive": {"name": "good", "expect": "suitable", "note": "n"}},
        "candidates": {
            "fetchable": {"status": "reachable", "title": "T", "urban_arm": True,
                          "artifacts": [{"url": "https://example.invalid/x.csv",
                                         "name": "x.csv"}]},
            "blocked_one": {"status": "blocked", "title": "B",
                            "artifacts": [{"url": "https://example.invalid/y.xlsx",
                                           "name": "y.xlsx"}]},
            "rejected": {"status": "literature_only", "title": "R",
                         "rejected_because": "no comparison arm"},
        },
    }
    cfg.update(over)
    return cfg


def test_scan_never_fetches_a_blocked_host(tmp_path):
    """A host that refuses automated retrieval is respected, not retried."""
    from sieve.acquire.screen import scan_candidates

    class Boom:
        def download(self, url, dest):
            raise AssertionError(f"must not fetch {url}")

    summary = scan_candidates(_registry(), tmp_path, client=Boom())
    blocked = summary["candidates"]["blocked_one"]
    assert blocked["action"] == "not retrieved"
    assert "refuses automated retrieval" in blocked["reason"]


def test_scan_offline_fetches_nothing(tmp_path):
    from sieve.acquire.screen import scan_candidates

    class Boom:
        def download(self, url, dest):
            raise AssertionError("offline scan must not fetch")

    summary = scan_candidates(_registry(), tmp_path, client=Boom(), offline=True)
    assert summary["n_screened"] == 0


def test_scan_keeps_each_candidate_in_its_own_directory(tmp_path):
    """Two untrusted deposits must never be able to overwrite each other."""
    from sieve.acquire.screen import scan_candidates

    recorded = {}

    class Client:
        def download(self, url, dest):
            from pathlib import Path
            recorded[url] = Path(dest)
            Path(dest).parent.mkdir(parents=True, exist_ok=True)
            _detection_matrix(n_virus=6, n_sample=20).to_csv(dest)

    scan_candidates(_registry(), tmp_path, client=Client())
    for url, dest in recorded.items():
        assert dest.parent.name == "fetchable", url


def test_scan_records_why_a_dataset_was_rejected(tmp_path):
    from sieve.acquire.screen import scan_candidates
    summary = scan_candidates(_registry(), tmp_path, client=None)
    assert summary["candidates"]["rejected"]["rejected_because"] == "no comparison arm"


def test_scan_survives_a_refusing_host(tmp_path):
    """A download failure is data about the source, not a crash."""
    from sieve.acquire.screen import scan_candidates

    class Refusing:
        def download(self, url, dest):
            raise RuntimeError("403 Forbidden")

    summary = scan_candidates(_registry(), tmp_path, client=Refusing())
    arts = summary["candidates"]["fetchable"]["artifacts"]
    assert arts[0]["status"] == "unavailable" and "403" in arts[0]["error"]


def test_scan_report_names_the_controls(tmp_path):
    from sieve.acquire.screen import scan_candidates, scan_report_markdown
    cfg = _registry()
    md = scan_report_markdown(scan_candidates(cfg, tmp_path, client=None), cfg)
    assert "Controls" in md and "regressed" in md


def test_shipped_registry_is_well_formed():
    """Every candidate needs a status the scan knows how to act on."""
    from sieve.core.config import load_config
    cfg = load_config("screening_candidates")
    known = {"verified_suitable", "verified_unsuitable", "unsuitable_as_retrieved",
             "suitable_after_repair", "reachable", "blocked", "no_artifact",
             "literature_only"}
    for name, spec in cfg["candidates"].items():
        assert spec.get("status") in known, f"{name}: {spec.get('status')}"
        assert spec.get("title"), f"{name} has no title"
        if spec["status"] == "suitable_after_repair":
            # A repair that is not written down is a repair nobody can redo,
            # and one that is not sourced is a guess wearing a verdict.
            repair = spec.get("repair")
            assert repair, f"{name} claims a repair but records none"
            for field in ("target", "action", "justified_by"):
                assert repair.get(field), f"{name}: repair has no {field}"
        if spec["status"] in {"reachable", "verified_suitable"}:
            continue
        assert spec.get("rejected_because") or spec.get("note"), \
            f"{name} is not usable but records no reason"
        if spec["status"] == "unsuitable_as_retrieved":
            # The whole point of this status is that something is missing;
            # a note that does not say what cannot be acted on.
            assert "OTUtable" in spec["note"] or "could not" in spec["note"].lower(), \
                f"{name} must name the file that could change the verdict"


# --- failures that must not be mistaken for bad data -----------------------


def test_html_challenge_page_is_not_stored_as_data(tmp_path):
    """A reCAPTCHA page served under a data filename is blocked access.

    Keeping it would feed a challenge page to the screener and report a parse
    failure, which reads as a problem with the dataset rather than with
    reaching it.
    """
    from sieve.acquire.screen import scan_candidates

    class Challenger:
        def download(self, url, dest):
            from pathlib import Path
            Path(dest).parent.mkdir(parents=True, exist_ok=True)
            Path(dest).write_text(
                "<!doctype html><html><head><title>reCAPTCHA</title></head></html>"
            )

    summary = scan_candidates(_registry(), tmp_path, client=Challenger())
    art = summary["candidates"]["fetchable"]["artifacts"][0]
    assert art["status"] == "blocked"
    assert "bot challenge" in art["reason"]
    assert not (tmp_path / "raw" / "fetchable" / "x.csv").exists()


def test_zero_byte_extraction_raises_rather_than_looking_like_bad_data(tmp_path):
    """7z lists RAR5 members then writes them all as zero bytes.

    Exit status does not catch it. Left alone it surfaces downstream as
    'could not parse', blaming the dataset for a missing codec.
    """
    import zipfile

    from sieve.acquire.screen import ArchiveError, _expand_archive

    archive = tmp_path / "empty_members.zip"
    with zipfile.ZipFile(archive, "w") as zf:
        zf.writestr("a.xlsx", "")
        zf.writestr("b.xlsx", "")
    with pytest.raises(ArchiveError, match="zero bytes"):
        _expand_archive(archive, tmp_path / "out")


def test_html_sniffing_accepts_real_tables(tmp_path):
    from sieve.acquire.screen import _looks_like_html
    real = tmp_path / "t.csv"
    real.write_text("a,b\n1,2\n")
    assert not _looks_like_html(real)
    page = tmp_path / "p.csv"
    page.write_text("  <!DOCTYPE HTML><html>")
    assert _looks_like_html(page)


def test_zip_slip_members_are_not_written(tmp_path):
    """An archive from a third party must not write outside its destination."""
    import zipfile

    from sieve.acquire.screen import _expand_archive
    archive = tmp_path / "evil.zip"
    with zipfile.ZipFile(archive, "w") as zf:
        zf.writestr("../escaped.csv", "a,b\n1,2\n")
        zf.writestr("fine.csv", "a,b\n1,2\n")
    out = tmp_path / "out"
    _expand_archive(archive, out)
    assert not (tmp_path / "escaped.csv").exists()
    assert (out / "fine.csv").exists()


# --- selection on the outcome ----------------------------------------------


def test_matrix_restricted_to_samples_with_a_hit_is_not_suitable():
    """The trap a high zero rate alone does not catch.

    A matrix can be 93% zeros and still be selected on the response, if the
    rows are exactly the samples that had at least one detection. The zeros
    within a row are real; the row set is what is wrong.
    """
    rng = np.random.default_rng(3)
    n_row, n_col = 56, 35
    v = np.zeros((n_row, n_col))
    for i in range(n_row):                       # guarantee every row has a hit
        v[i, rng.integers(n_col)] = rng.random() * 100
    for j in range(n_col):                       # and every column
        v[rng.integers(n_row), j] = rng.random() * 100
    df = pd.DataFrame(v, index=[f"Pool-{i}" for i in range(n_row)],
                      columns=[f"Virus_{j}" for j in range(n_col)])
    res = screen_dataframe(df)
    assert res.zero_fraction > 0.5
    assert res.verdict == "undetermined"
    assert "conditional on the outcome" in " ".join(res.reasons)


def test_unconditioned_matrix_keeps_its_all_zero_samples():
    """Xin et al.'s matrix has 89 of 653 samples with no detection at all."""
    df = _detection_matrix(n_virus=40, n_sample=200, zero_fraction=0.97, seed=11)
    res = screen_dataframe(df)
    assert res.verdict == "suitable"
    assert res.all_zero_cols > 0
    assert "unconditioned sample set" in " ".join(res.reasons)


def test_all_zero_counts_are_reported_for_a_suitable_matrix():
    res = screen_dataframe(_detection_matrix(n_virus=30, n_sample=150, zero_fraction=0.95))
    assert res.all_zero_rows is not None and res.all_zero_cols is not None


# ---------------------------------------------------------------------------
# Shandong: a transcribed table has to keep agreeing with the paper
# ---------------------------------------------------------------------------

def test_shandong_table1_reproduces_the_published_totals():
    """The transcription is checkable because the paper prints its own totals.

    `results/` is not tracked, so this table exists only as the constants in
    scripts/transcribe_shandong_table1.py. If somebody edits a cell, the row
    sums stop matching the Total column the authors published, and this fails.
    """
    import importlib.util
    from pathlib import Path

    src = Path(__file__).resolve().parent.parent / "scripts" / "transcribe_shandong_table1.py"
    spec = importlib.util.spec_from_file_location("transcribe_shandong", src)
    mod = importlib.util.module_from_spec(spec)
    # Importing runs the module's own arithmetic assertions against the
    # published Total column, which is the check this test exists for.
    spec.loader.exec_module(mod)

    assert len(mod.HABITATS) == 4
    assert set(mod.SIEVE_HABITAT.values()) == {"settlement", "industrial", "non_built"}
    # The one published "no testing was conducted" cell must stay unassessable.
    screened, positive = mod.TABLE1["Francisella tularensis"]
    assert positive[mod.HABITATS.index("Other habitats")] is None
    assert screened[mod.HABITATS.index("Other habitats")] == 6


# ---------------------------------------------------------------------------
# Cambodia: the second transcribed table, checked the same way
# ---------------------------------------------------------------------------

def test_cambodia_table1_reproduces_the_published_totals():
    """Table 1's strata must keep reconciling with the paper's own figures.

    Like the Shandong table, this one exists only as constants in a script,
    because `results/` is not tracked. The module asserts the interface
    columns against the published Overall column and against four independent
    numbers in the abstract -- the per-pathogen prevalences and the per-
    interface any-virus rates -- so a mistyped cell cannot pass quietly.
    """
    import importlib.util
    from pathlib import Path

    src = (Path(__file__).resolve().parent.parent / "scripts"
           / "transcribe_cambodia_table1.py")
    spec = importlib.util.spec_from_file_location("transcribe_cambodia", src)
    mod = importlib.util.module_from_spec(spec)
    # Importing runs the module's own reconciliation assertions.
    spec.loader.exec_module(mod)

    assert len(mod.frame) == 18
    assert int(mod.frame.n_screened.sum()) == 2250      # 750 animals x 3 panels
    assert int(mod.frame.n_positive.sum()) == 78
    # Nine screened zeros are the whole reason this deposit is usable: they
    # are reported absences, not omitted rows.
    assert int((mod.frame.n_positive == 0).sum()) == 9
    assert set(mod.HABITAT.values()) == {"settlement", "intermediate", "non_built"}
    # Both poles must be present, or there is no contrast to estimate.
    assert {"settlement", "non_built"} <= set(mod.frame.habitat)
    # Urban is the only interface carrying all three pathogens; the gap
    # between its cell sum and the abstract's any-virus rate is co-infection.
    assert mod.CO_INFECTIONS == 5
    # No cell may claim more positives than animals screened.
    assert bool((mod.frame.n_positive <= mod.frame.n_screened).all())


def test_shandong_sensitivity_variants_are_defined_in_the_script():
    """The five published sensitivity rows must come from committed code.

    `sensitivity.parquet` was once produced by hand and could not be
    regenerated from anything in the repository. This pins the restrictions
    to `scripts/analyze_shandong.py` so a silent drift between the script
    and the table the manuscript reports becomes a test failure.
    """
    import importlib.util
    from pathlib import Path

    import pandas as pd

    root = Path(__file__).resolve().parent.parent
    src = root / "scripts" / "analyze_shandong.py"
    spec = importlib.util.spec_from_file_location("analyze_shandong", src)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)

    f = (root / "results" / "shandong_vector_surveillance" / "processed"
         / "shandong_table1_detections.parquet")
    if not f.exists():  # pragma: no cover - results/ is not tracked
        pytest.skip("Shandong processed table not built in this checkout")

    d = pd.read_parquet(f)
    frame = d[d.detection != "unassessable"].copy()
    frame["n_positive"] = frame["n_positive"].astype(int)

    got = [(name, len(sub)) for name, sub in mod.variants(frame)]
    assert got == [
        ("all pathogens (primary)", 27),
        # The published panel is 2 viruses and 5 bacteria, so the virus-only
        # row is the one that answers this manuscript's question; it is
        # pinned here beside the whole-panel fit so neither can be dropped
        # without the test saying so.
        ("viruses only", 8),
        ("bacteria only", 19),
        ("drop Hantavirus", 23),
        ("drop the two all-zero pathogens", 19),
        ("urban residential only as settlement", 20),
        ("rural residential only as settlement", 20),
    ]

    # Every variant must keep both poles, or the contrast it reports is not
    # the contrast its name claims.
    for _, sub in mod.variants(frame):
        assert {mod.REF, mod.EXPOSED} <= set(sub["habitat"])


def test_every_fitted_deposit_is_recorded_in_the_registry():
    """The suitability scan must not read as if the deposits contributed nothing.

    `sieve assess` reports what each candidate *cannot* support, so a deposit
    that fails `library grain` and is nonetheless fitted at its own grain
    looked discarded. The registry's `fitted:` field is what the report reads
    to say otherwise, and this pins it to the deposits the manuscript
    actually reports.
    """
    from pathlib import Path

    import yaml

    root = Path(__file__).resolve().parent.parent
    reg = yaml.safe_load(
        (root / "config" / "screening_candidates.yaml").read_text())["candidates"]

    fitted = {k for k, v in reg.items() if v.get("fitted")}
    assert fitted == {
        "he2022_game_animals",
        "wuhan_shenzhen_megacities",
        "shandong_vector_surveillance",
        "cambodia_rodent_interfaces",
        "madagascar_marojejy_landuse",
    }

    # A stratum deposit is fitted by its own script, and the record must name
    # the script that does it, so the claim is checkable from the file.
    for key in ("shandong_vector_surveillance", "cambodia_rodent_interfaces",
                "madagascar_marojejy_landuse"):
        script = f"scripts/analyze_{key.split('_')[0]}.py"
        assert script in reg[key]["fitted"]
        assert (root / script).exists()
        # These never enter the library-level likelihood, and the record has
        # to say so: pooling them with He and Xiang would mix estimands.
        assert "never pooled" in reg[key]["fitted"]


def test_manuscript_figures_folder_matches_its_manifest():
    """Nothing in docs/figures/ may be there by hand.

    The folder exists so the manuscript travels with its figures. The risk
    is a file that was copied once and then outlived the analysis -- the
    same failure as a hand-made results table. Every figure present must be
    one the sync script recorded, and no figure the report could not
    generate may have a file here at all: those render as a placeholder,
    and a placeholder under a figure's name is the one file that could be
    submitted by mistake.
    """
    import json
    from pathlib import Path

    root = Path(__file__).resolve().parent.parent
    folder = root / "docs" / "figures"
    if not folder.exists():  # pragma: no cover - built by a committed script
        pytest.skip("docs/figures not built in this checkout")

    record = json.loads((folder / "MANIFEST.json").read_text())
    recorded = {f["file"] for item in record["copied"] for f in item["files"]}
    on_disk = {p.name for p in folder.glob("Figure*.*")}
    assert on_disk <= recorded, sorted(on_disk - recorded)

    not_generated = {item["figure"] for item in record["not_generated"]}
    for name in not_generated:
        assert not list(folder.glob(f"{name}.*")), name

    # The PDFs are the tracked copy, so each recorded figure must have one.
    for item in record["copied"]:
        assert (folder / f"{item['figure']}.pdf").exists(), item["figure"]


def _candidate_scorer():
    import importlib.util
    from pathlib import Path
    src = Path(__file__).resolve().parent.parent / "scripts" / "find_rodent_candidates.py"
    spec = importlib.util.spec_from_file_location("find_rodent_candidates", src)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_a_missing_abstract_is_never_scored_as_a_rejection():
    """No abstract is not a silent abstract.

    Scoring a title alone and calling the result `skip` is the inference this
    project refuses everywhere else: a conclusion drawn from our own
    ignorance. These records get their own tier and stay in the list.
    """
    mod = _candidate_scorer()
    verdict = mod.score({"title": "Rodent viruses of somewhere", "abstractText": ""})
    assert verdict["tier"] == "unknown"
    assert "no abstract" in verdict["reasons"][0]


def test_a_habitat_comparison_counts_even_when_the_arms_are_not_named():
    """Generic comparative phrasing must not read as "no contrast".

    A real candidate -- rodent viromes "across four distinct ecological
    habitats" -- was scored `skip` because it named no arm in the scorer's
    vocabulary, which is the opposite of what the abstract says.
    """
    mod = _candidate_scorer()
    generic = mod.score({
        "title": "Virome diversity of rodents along ecological gradients",
        "abstractText": ("A meta-transcriptomic analysis was conducted across "
                         "four distinct ecological habitats. Prevalence was "
                         "measured in 200 animals tested."),
    })
    assert generic["signals"]["compares_habitats"] is True
    assert generic["signals"]["named_arms"] is False
    assert generic["tier"] == "read"

    named = mod.score({
        "title": "Rodent viruses in urban and forest sites",
        "abstractText": "We screened 100 rodents; prevalence differed between "
                        "urban and forest habitats.",
    })
    assert named["signals"]["named_arms"] is True


def test_madagascar_habitat_cells_sum_to_its_species_line() -> None:
    """The transcribed per-habitat counts must still reconcile.

    Table S2's habitat rows are Rattus rattus alone: they sum to the
    9.45% of 794 that Table S9 reports for that species. That identity
    is what tells us the rows are one host and not a mixture, so a typo
    in the transcription would silently change what the deposit is.
    """
    import re
    from pathlib import Path

    import yaml

    root = Path(__file__).resolve().parent.parent
    registry = yaml.safe_load(
        (root / "config" / "screening_candidates.yaml").read_text())
    note = registry["candidates"]["madagascar_marojejy_landuse"]["note"]
    # The note is a folded YAML scalar: the more-indented table lines
    # keep their relative indent of two spaces, not the eight in the file.
    cells = re.findall(r"^ {2}[a-z][a-z\- ]+?\s+(\d+)/(\d+)$", note, re.M)
    assert len(cells) == 7, cells
    positive = sum(int(a) for a, _ in cells)
    tested = sum(int(b) for _, b in cells)
    assert (positive, tested) == (75, 794)
    assert round(100 * positive / tested, 2) == 9.45


# ---------------------------------------------------------------------------
# Madagascar: the third transcribed table, and the one that holds both poles
# ---------------------------------------------------------------------------

def _madagascar_module():
    import importlib.util
    from pathlib import Path

    src = (Path(__file__).resolve().parent.parent / "scripts"
           / "transcribe_madagascar_tables.py")
    spec = importlib.util.spec_from_file_location("transcribe_madagascar", src)
    mod = importlib.util.module_from_spec(spec)
    # Importing runs the module's own reconciliation assertions.
    spec.loader.exec_module(mod)
    return mod


def test_madagascar_habitat_rows_reconcile_with_the_species_table() -> None:
    """The identity that says what the habitat rows actually are.

    Table S2's seven habitats must sum to the Rattus rattus line of Table S9.
    If they stop doing so the rows are not one host species, and a contrast
    drawn from them would be confounded with species rather than clean.
    """
    mod = _madagascar_module()
    assert len(mod.HABITATS) == 7
    assert int(mod.frame.n_screened.sum()) == 794
    assert int(mod.frame.n_positive.sum()) == 75
    assert mod.TABLE_S9["Rattus rattus"] == (794, 797)
    assert set(mod.frame.host_species) == {"Rattus rattus"}


def test_madagascar_keeps_both_poles_of_the_estimand() -> None:
    """Both arms must survive the mapping into Sieve's own vocabulary.

    This deposit is in the paper only because it holds a settlement arm and
    a wild arm at once. A mapping change that collapsed either one would
    make it an ordinary single-arm survey without anything failing loudly.
    """
    mod = _madagascar_module()
    arms = set(mod.SIEVE_HABITAT.values())
    assert {"settlement", "non_built"} <= arms
    assert mod.SIEVE_HABITAT["Village"] == "settlement"
    assert mod.SIEVE_HABITAT["Semi-intact forest"] == "non_built"
    # The screened zero at the wild pole is the cell that carries the claim.
    park = mod.frame[mod.frame.habitat_published == "Semi-intact forest"]
    assert int(park.n_screened.iloc[0]) == 52
    assert int(park.n_positive.iloc[0]) == 0
    assert park.detection.iloc[0] == "negative"


def test_madagascar_never_screened_animals_are_not_read_as_zeros() -> None:
    """Captured minus tested is the third state, and it is not small here.

    141 animals were caught and never screened. One species was never
    screened at all, and the authors print a dash for it rather than a zero
    -- which is this project's own distinction, made by somebody else.
    """
    mod = _madagascar_module()
    species = mod.species
    assert int(species.n_unassessable.sum()) == 141
    never = species[species.n_tested == 0]
    assert list(never.host_species) == ["Coleura kibomalandy"]
    assert never.detection.iloc[0] == "unassessable"
    # Every other species is a screened zero over a real denominator, which
    # is a negative and must not be confused with the above.
    screened_zero = species[(species.n_tested > 0) & (species.n_positive == 0)]
    assert set(screened_zero.detection) == {"negative"}
    assert len(screened_zero) == len(mod.TABLE_S9) - 2


def test_madagascar_season_typo_stays_recorded_not_repaired() -> None:
    """A flaw found in the source must not quietly disappear.

    Table S2's Season block sums to 74 positives where every other block of
    the same animals sums to 75, and the authors' own percentage column
    implies 29 rather than the printed 28. The transcription keeps the
    printed value and records the discrepancy; if someone 'fixes' the cell,
    the record and the data stop agreeing and this fails.
    """
    mod = _madagascar_module()
    season = mod.TABLE_S2_OTHER["Season"]
    n, k, pct = season[mod.SEASON_TYPO["level"]]
    assert k == mod.SEASON_TYPO["printed"] == 28
    assert round(pct * n / 100) == mod.SEASON_TYPO["implied_by_percent"] == 29
    assert sum(v[1] for v in season.values()) == 74


def test_madagascar_fit_offers_every_reading_of_the_wild_pole() -> None:
    """The pooled wild arm is a judgement call, so it must be inspectable.

    The primary fit pools three strata running 0%, 5% and 11.9% into one
    non-built arm, and only one of them is inside the national park. A
    reader who doubts that pooling needs each narrower reading already
    fitted, not an invitation to refit by hand.
    """
    import importlib.util
    from pathlib import Path

    import pandas as pd

    src = (Path(__file__).resolve().parent.parent / "scripts"
           / "analyze_madagascar.py")
    spec = importlib.util.spec_from_file_location("analyze_madagascar", src)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)

    frame = pd.DataFrame([
        {"habitat_published": h, "habitat": c, "n_screened": n,
         "n_positive": k, "detection": "positive" if k else "negative"}
        for h, c, n, k in [
            ("Semi-intact forest", "non_built", 52, 0),
            ("Secondary forest", "non_built", 100, 5),
            ("Brushy regrowth", "non_built", 118, 14),
            ("Agroforest", "agricultural", 116, 18),
            ("Agriculture", "agricultural", 125, 15),
            ("Rice paddy", "agricultural", 156, 20),
            ("Village", "settlement", 127, 3)]])

    got = mod.variants(frame)
    names = [n for n, _, _ in got]
    assert names[0] == "all strata (primary)"
    assert any("semi-intact forest alone" in n for n in names)
    assert any("no stratum random effect" in n for n in names)

    # Every variant must keep both poles, or the contrast it reports is not
    # the contrast this deposit exists to provide.
    for name, sub, _ in got:
        arms = set(sub["habitat"])
        assert {"settlement", "non_built"} <= arms, name

    # The purest reading really is the park arm against the village arm.
    _, park_only, _ = next(x for x in got if "semi-intact forest alone" in x[0])
    wild = park_only[park_only.habitat == "non_built"]
    assert list(wild.habitat_published) == ["Semi-intact forest"]
