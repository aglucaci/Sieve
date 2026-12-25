"""The manuscript's claims must match the repository and its artifacts.

Two defects motivated these tests, and both are replayed below so the checks
cannot quietly stop working:

* a sensitivity dimension declared in config that no code path reads, so the
  methods advertised an analysis the results did not contain; and
* a count in the prose that drifted from the artifacts when later revisions
  added fits.

The replay tests matter as much as the forward ones.  The disclosure check
passed its first forward test and still missed the defect it was written for,
because the phrase it looked for also occurs innocently in a figure legend.
Only injecting the defect exposed that.
"""

from __future__ import annotations

import re
import sys
import tempfile
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

import verify_manuscript as vm  # noqa: E402


@pytest.fixture
def manuscript_text() -> str:
    return vm.MANUSCRIPT.read_text(encoding="utf-8")


@pytest.fixture
def swapped_manuscript(monkeypatch):
    """Point the checker at a mutated copy of the manuscript."""

    def _swap(text: str) -> None:
        tmp = Path(tempfile.mkstemp(suffix=".md")[1])
        tmp.write_text(text, encoding="utf-8")
        monkeypatch.setattr(vm, "MANUSCRIPT", tmp)

    return _swap


# --------------------------------------------------------------------------
# Forward: the repository as it stands is consistent.
# --------------------------------------------------------------------------

def test_every_declared_dimension_is_delivered_or_declared_dead():
    assert vm.check_declared_dimensions_are_delivered() == []


def test_unimplemented_dimensions_are_disclosed_in_the_manuscript():
    assert vm.check_unimplemented_dimensions_are_disclosed() == []


def test_prose_counts_trace_to_artifacts():
    if not vm.artifacts_available():  # pragma: no cover - results/ is untracked
        pytest.skip("results/ not built in this checkout")
    assert vm.check_prose_counts_trace_to_artifacts() == []


def test_registry_counts_match_the_manuscript():
    assert vm.check_registry_counts() == []


# --------------------------------------------------------------------------
# Replay: each check still catches the defect it was written for.
# --------------------------------------------------------------------------

def test_a_stale_variant_count_is_caught(manuscript_text, swapped_manuscript):
    """The defect: section 2.9 said twenty-nine; the artifacts held more."""
    if not vm.artifacts_available():  # pragma: no cover
        pytest.skip("results/ not built in this checkout")
    stale = manuscript_text.replace("Thirty-seven\nvariants", "Twenty-nine\nvariants")
    assert stale != manuscript_text, "the sentence this test injects into has moved"
    swapped_manuscript(stale)
    failures = vm.check_prose_counts_trace_to_artifacts()
    assert any("29" in f and "37" in f for f in failures), failures


def test_dead_config_is_caught(monkeypatch):
    """The defect: lineage_resolutions declared, never read, never disclosed."""
    monkeypatch.setattr(vm, "NOT_IMPLEMENTED", {})
    failures = vm.check_declared_dimensions_are_delivered()
    assert any("lineage_resolutions" in f for f in failures), failures


def test_a_stale_exemption_is_caught(monkeypatch):
    """An exemption for a key the code *does* read must fail too."""
    monkeypatch.setattr(
        vm, "NOT_IMPLEMENTED", {"prior_variants": "pretend this is dead"}
    )
    failures = vm.check_declared_dimensions_are_delivered()
    assert any("prior_variants" in f and "does read it" in f for f in failures), failures


def test_an_exemption_for_an_unknown_key_is_caught(monkeypatch):
    monkeypatch.setattr(vm, "NOT_IMPLEMENTED", {"no_such_dimension": "why"})
    failures = vm.check_declared_dimensions_are_delivered()
    assert any("stale" in f for f in failures), failures


def test_deleting_the_disclosure_is_caught(manuscript_text, swapped_manuscript):
    """Naming the dimension is not disclosure.

    'lineage resolution' also appears in the Figure 1D legend in its ordinary
    sense, so the check must look for the disclaimer, not just the phrase.
    """
    stripped = re.sub(
        r"\n\nThe configuration also declares three alternative lineage.*?resolution\.\n",
        "\n",
        manuscript_text,
        flags=re.S,
    )
    assert stripped != manuscript_text, "the disclosure paragraph has moved"
    assert "lineage resolution" in stripped.lower(), (
        "the innocent mention must survive, or this test proves nothing"
    )
    swapped_manuscript(stripped)
    failures = vm.check_unimplemented_dimensions_are_disclosed()
    assert any("lineage_resolutions" in f for f in failures), failures


def test_a_wrong_registry_count_is_caught(manuscript_text, swapped_manuscript):
    wrong = manuscript_text.replace(
        "Twenty-five\ncandidates were screened", "Twenty-four\ncandidates were screened"
    )
    assert wrong != manuscript_text, "the sentence this test injects into has moved"
    swapped_manuscript(wrong)
    failures = vm.check_registry_counts()
    assert any("24" in f for f in failures), failures
