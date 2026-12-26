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


def test_the_prose_agrees_with_itself():
    assert vm.check_prose_is_internally_consistent() == []


def test_every_pinned_claim_is_still_parseable(manuscript_text):
    """A claim that stops matching must fail, never silently skip."""
    values, failures = vm._parse_prose_counts(manuscript_text)
    assert failures == []
    assert set(values) == set(vm._PROSE_CLAIMS)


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


def test_the_historical_defect_is_caught_without_any_artifacts(
    manuscript_text, swapped_manuscript
):
    """The defect that motivated these files, caught from the prose alone.

    Before the fix, section 2.9 said twenty-nine variants while the Figure 4A
    legend on the same page said thirty-five rows.  The two describe one set
    of fits, so the manuscript contradicted itself with no artifacts needed —
    which is what lets this check run in CI, where ``results/`` never exists.
    """
    broken = manuscript_text.replace("thirty-five were fitted", "twenty-nine were fitted")
    assert broken != manuscript_text, "the sentence this test injects into has moved"
    assert "35 rows over 5" in re.sub(r"\s+", " ", broken), (
        "the Figure 4A legend must keep its own count, or this test proves nothing"
    )
    swapped_manuscript(broken)

    failures = vm.check_prose_is_internally_consistent()
    assert any("Figure 4A legend says 35 rows" in f for f in failures), failures
    # It is caught twice over: the stated total no longer matches its parts.
    assert any("attempted=37" in f and "= 31" in f for f in failures), failures


def test_the_check_needs_no_results_tree(monkeypatch):
    """It must not quietly depend on artifacts; CI has none."""
    monkeypatch.setattr(vm, "_sensitivity_frames", list)
    monkeypatch.setattr(vm, "_figure4a", lambda: None)
    assert not vm.artifacts_available()
    assert vm.check_prose_is_internally_consistent() == []


def test_broken_registry_arithmetic_is_caught(manuscript_text, swapped_manuscript):
    broken = manuscript_text.replace(
        "Five reached a fitted model; twenty did not",
        "Five reached a fitted model; nineteen did not",
    )
    assert broken != manuscript_text, "the sentence this test injects into has moved"
    swapped_manuscript(broken)
    failures = vm.check_prose_is_internally_consistent()
    assert any("candidates_screened=25" in f for f in failures), failures


def test_rewording_a_pinned_claim_is_caught(manuscript_text, swapped_manuscript):
    """Editing the prose out of a pattern must fail loudly, not skip."""
    reworded = manuscript_text.replace(
        "variants were attempted across the five deposits",
        "variants were run across the five deposits",
    )
    assert reworded != manuscript_text, "the sentence this test injects into has moved"
    swapped_manuscript(reworded)
    failures = vm.check_prose_is_internally_consistent()
    assert any("no longer states" in f for f in failures), failures


def test_a_wrong_registry_count_is_caught(manuscript_text, swapped_manuscript):
    wrong = manuscript_text.replace(
        "Twenty-five\ncandidates were screened", "Twenty-four\ncandidates were screened"
    )
    assert wrong != manuscript_text, "the sentence this test injects into has moved"
    swapped_manuscript(wrong)
    failures = vm.check_registry_counts()
    assert any("24" in f for f in failures), failures


# --------------------------------------------------------------------------
# The generative AI commit count.
#
# This is the one claim in the manuscript that goes stale without anyone
# touching the prose, so it gets the same defect-injection treatment as the
# rest: a forward test that it passes today proves very little on its own.
# --------------------------------------------------------------------------


def test_the_ai_commit_count_is_true_of_this_repository():
    assert vm.history_available(), "the working checkout should not be shallow"
    assert vm.check_ai_commit_count() == []


def test_the_count_is_a_floor_below_the_real_number():
    """The claim is 'more than N': N must be under the true count, never equal."""
    actual = vm.ai_commit_count()
    assert actual > 0, "no commits credit an AI assistant; the claim is wrong"
    assert vm.expected_floor(actual) < actual


@pytest.mark.parametrize(
    ("count", "floor"),
    [(1, 0), (10, 0), (11, 10), (90, 80), (91, 90), (99, 90), (100, 90), (101, 100)],
)
def test_the_floor_never_equals_or_exceeds_the_count(count, floor):
    assert vm.expected_floor(count) == floor
    assert vm.expected_floor(count) < count


@pytest.mark.parametrize(
    "word", ["ninety", "ninety-two", "forty", "one hundred", "two hundred thirty"]
)
def test_the_words_the_check_emits_can_be_read_back(word):
    assert vm._in_words(vm._as_int(word)) == word


def test_an_inflated_count_is_caught(manuscript_text, swapped_manuscript):
    """A claim above the true count is false, not merely stale."""
    inflated = manuscript_text.replace(
        "more than ninety commits", "more than two hundred commits"
    )
    assert inflated != manuscript_text, "the AI statement's wording has moved"
    swapped_manuscript(inflated)
    failures = vm.check_ai_commit_count()
    assert any("false" in f for f in failures), failures


def test_a_stale_count_is_caught(manuscript_text, swapped_manuscript):
    """A floor left behind by a decade of new commits is reported as stale."""
    stale = manuscript_text.replace("more than ninety commits", "more than ten commits")
    assert stale != manuscript_text, "the AI statement's wording has moved"
    swapped_manuscript(stale)
    failures = vm.check_ai_commit_count()
    assert any("stale" in f for f in failures), failures


def test_deleting_the_ai_disclosure_is_caught(manuscript_text, swapped_manuscript):
    """Dropping the statement must fail loudly rather than vacuously pass."""
    stripped = manuscript_text.split("## 10 Generative AI statement")[0]
    assert stripped != manuscript_text, "the AI statement's heading has moved"
    swapped_manuscript(stripped)
    failures = vm.check_ai_commit_count()
    assert any("no longer claims a commit count" in f for f in failures), failures


def test_a_shallow_clone_skips_rather_than_lies(monkeypatch):
    """In a shallow clone the count is a fiction, so the check must not run."""
    monkeypatch.setattr(vm, "_git", lambda *a: "true\n" if a[:2] == ("rev-parse", "--is-shallow-repository") else "")
    assert vm.history_available() is False
