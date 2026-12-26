"""Check that the manuscript's claims match the repository and its artifacts.

Two classes of defect motivated this script, both found by reading rather
than by running the pipeline, and neither visible to the existing checks:

1. The methods declared a sensitivity dimension (``lineage_resolutions``)
   that no code path reads, so the manuscript advertised an analysis the
   results did not contain.  ``check_declared_dimensions_are_delivered``
   is a static check: it needs no ``results/`` tree and fails the moment
   dead configuration is added.

2. A count in the prose ("twenty-nine variants were fitted") drifted away
   from the artifacts when later revisions added variants.  The existing
   verification recomputed numbers that appear *in* artifacts; it could
   not catch a prose number with no artifact behind it.
   ``check_prose_counts_trace_to_artifacts`` pins the counts that describe
   the analysis as a whole.

That second defect was also visible without any artifacts at all: section
2.9 said twenty-nine variants while the Figure 4A legend on the same page
said thirty-five rows, and the two describe one set of fits.
``check_prose_is_internally_consistent`` asks only whether the manuscript
agrees with itself, so unlike the artifact checks it runs anywhere — in CI,
where ``results/`` is gitignored and only a synthetic tree is ever built,
it is the one of the three that can still catch a drifted count.

Run standalone::

    python scripts/verify_manuscript.py

Exit status is 0 when every check passes, 1 otherwise.  ``tests/
test_manuscript_claims.py`` runs the same functions under pytest.
"""

from __future__ import annotations

import glob
import re
import subprocess
from pathlib import Path

import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[1]
MANUSCRIPT = ROOT / "docs" / "FRONTIERS_MANUSCRIPT.md"
SOURCE_DIR = ROOT / "scripts" / "sieve"

# Config mappings whose keys each declare an analysis dimension.  A key here
# is a promise that the pipeline does something; this file checks the promise
# is kept.  Extend the tuple as new declarative blocks are added.
DECLARED_DIMENSION_BLOCKS: tuple[tuple[str, str], ...] = (
    ("model_comparisons", "sensitivity"),
)

# Dimensions knowingly declared but not implemented.  The reason is required,
# and the manuscript must say so too.  The check is two-way: a key listed
# here that the code *does* read is a stale exemption and also fails.
NOT_IMPLEMENTED: dict[str, str] = {
    "lineage_resolutions": (
        "Declared for a planned resolution sweep that was never fitted. "
        "No code path reads the key; section 2.9 of the manuscript states "
        "that these variants were not fitted."
    ),
}

NUMBER_WORDS = {
    "zero": 0, "one": 1, "two": 2, "three": 3, "four": 4, "five": 5,
    "six": 6, "seven": 7, "eight": 8, "nine": 9, "ten": 10,
    "eleven": 11, "twelve": 12, "thirteen": 13, "fourteen": 14,
    "fifteen": 15, "sixteen": 16, "seventeen": 17, "eighteen": 18,
    "nineteen": 19, "twenty": 20, "twenty-one": 21, "twenty-two": 22,
    "twenty-three": 23, "twenty-four": 24, "twenty-five": 25,
    "twenty-six": 26, "twenty-seven": 27, "twenty-eight": 28,
    "twenty-nine": 29, "thirty": 30, "thirty-one": 31, "thirty-two": 32,
    "thirty-three": 33, "thirty-four": 34, "thirty-five": 35,
    "thirty-six": 36, "thirty-seven": 37, "thirty-eight": 38,
    "thirty-nine": 39, "forty": 40,
}


_TENS = {
    "twenty": 20, "thirty": 30, "forty": 40, "fifty": 50,
    "sixty": 60, "seventy": 70, "eighty": 80, "ninety": 90,
}


def _as_int(token: str) -> int:
    """Read '37' or 'thirty-seven' as 37."""
    token = token.strip().lower().replace(",", "")
    if token.isdigit():
        return int(token)
    if token in NUMBER_WORDS:
        return NUMBER_WORDS[token]
    # Compounds the explicit table does not enumerate: "ninety-two",
    # "one hundred", "two hundred thirty". The table stays authoritative for
    # everything it does list, so existing callers are unaffected.
    if "-" in token:
        tens, _, units = token.partition("-")
        if tens in _TENS and NUMBER_WORDS.get(units, 99) < 10:
            return _TENS[tens] + NUMBER_WORDS[units]
    if token in _TENS:
        return _TENS[token]
    head, sep, rest = token.partition(" hundred")
    if sep and head in NUMBER_WORDS and NUMBER_WORDS[head] < 10:
        rest = rest.replace(" and ", " ").strip()
        return NUMBER_WORDS[head] * 100 + (_as_int(rest) if rest else 0)
    raise AssertionError(f"cannot read {token!r} as a number")


def _source_text() -> str:
    return "\n".join(
        p.read_text(encoding="utf-8")
        for p in sorted(SOURCE_DIR.rglob("*.py"))
    )


def _load_block(config_name: str, block: str) -> dict:
    data = yaml.safe_load((ROOT / "config" / f"{config_name}.yaml").read_text())
    node = data.get(block)
    assert isinstance(node, dict), (
        f"config/{config_name}.yaml has no mapping at {block!r}; "
        "DECLARED_DIMENSION_BLOCKS is out of date"
    )
    return node


# --------------------------------------------------------------------------
# Check 1: every declared analysis dimension is delivered, or declared dead.
# --------------------------------------------------------------------------

def check_declared_dimensions_are_delivered() -> list[str]:
    """Each key of a declarative config block must be read by the code.

    Needs no ``results/`` tree, so it runs in any checkout.
    """
    failures: list[str] = []
    source = _source_text()
    seen: set[str] = set()

    for config_name, block in DECLARED_DIMENSION_BLOCKS:
        for key in _load_block(config_name, block):
            seen.add(key)
            is_read = f'"{key}"' in source or f"'{key}'" in source
            exempt = key in NOT_IMPLEMENTED
            if exempt and is_read:
                failures.append(
                    f"{config_name}.{block}.{key} is listed in NOT_IMPLEMENTED "
                    "but the code does read it; remove the exemption"
                )
            elif not exempt and not is_read:
                failures.append(
                    f"{config_name}.{block}.{key} is declared in config but no "
                    f"code under {SOURCE_DIR.relative_to(ROOT)} reads it. Either "
                    "implement it, delete it, or add it to NOT_IMPLEMENTED with "
                    "a reason and say so in the manuscript."
                )

    stale = set(NOT_IMPLEMENTED) - seen
    if stale:
        failures.append(
            f"NOT_IMPLEMENTED names {sorted(stale)}, which no declarative "
            "config block declares; the exemption is stale"
        )
    return failures


# Wording that disclaims a dimension, rather than merely naming it.
_DISCLAIMERS = ("not fitted", "never fitted", "were not run", "not run")
_DISCLOSURE_WINDOW = 400


def check_unimplemented_dimensions_are_disclosed() -> list[str]:
    """Anything in NOT_IMPLEMENTED must be *disclaimed* in the manuscript.

    Naming the dimension is not enough.  "lineage resolution" also occurs in
    a figure legend in its ordinary sense, so a bare substring test passes
    even with the disclosure deleted — which is how this check first failed
    its own replay.  Require the phrase and a disclaimer close together.
    """
    if not MANUSCRIPT.exists():  # pragma: no cover
        return [f"{MANUSCRIPT} is missing"]
    text = re.sub(r"\s+", " ", MANUSCRIPT.read_text(encoding="utf-8")).lower()
    failures = []
    for key in NOT_IMPLEMENTED:
        # The manuscript names the dimension in prose, not by its config key.
        prose = key.replace("_", " ").rstrip("s")
        disclosed = any(
            any(
                d in text[m.start(): m.start() + _DISCLOSURE_WINDOW]
                for d in _DISCLAIMERS
            )
            for m in re.finditer(re.escape(prose), text)
        )
        if not disclosed:
            failures.append(
                f"{key} is declared-but-not-implemented, and the manuscript "
                f"never says so: no {_DISCLAIMERS} within "
                f"{_DISCLOSURE_WINDOW} characters of {prose!r}. An "
                "undisclosed gap between what the methods promise and what ran."
            )
    return failures


# --------------------------------------------------------------------------
# Check 2: the prose agrees with itself.
# --------------------------------------------------------------------------

# What the manuscript states about its own analysis.  The first group of each
# pattern is a count, written as a word or as digits.  Both the artifact check
# and the internal-consistency check read §2.9 through this one table, so they
# cannot drift apart.
_PROSE_CLAIMS: dict[str, str] = {
    "attempted": r"([A-Za-z\-]+|\d+) variants were attempted",
    "fitted": (
        r"variants were attempted across the five deposits: "
        r"([A-Za-z\-]+|\d+) were fitted"
    ),
    "not_estimable": r"were fitted and ([A-Za-z\-]+|\d+)\s*[\u2014-]\s*no-pools",
    "figure4a_rows": r"(\d+) rows over \d+\s*deposits",
    "figure4a_deposits": r"\d+ rows over (\d+)\s*deposits",
    "candidates_screened": r"([A-Za-z\-]+) candidates were screened",
    "deposits_fitted": r"([A-Za-z\-]+) reached a fitted model",
    "candidates_unfitted": r"reached a fitted model; ([a-z\-]+) did not",
}


def _parse_prose_counts(text: str) -> tuple[dict[str, int], list[str]]:
    """Read the counts the manuscript states about itself.

    Returns the values it could read and a failure for each it could not.
    A claim that stops matching is a failure, not a silent skip: the prose
    and this table are meant to be edited together.
    """
    flat = re.sub(r"\s+", " ", text)
    values: dict[str, int] = {}
    failures: list[str] = []
    for key, pattern in _PROSE_CLAIMS.items():
        match = re.search(pattern, flat)
        if match is None:
            failures.append(
                f"the manuscript no longer states {key!r} in the form this "
                f"check reads (pattern {pattern!r}); the prose and "
                "_PROSE_CLAIMS are meant to be edited together"
            )
            continue
        values[key] = _as_int(match.group(1))
    return values, failures


def check_prose_is_internally_consistent() -> list[str]:
    """The manuscript's own numbers must add up, with no artifacts needed.

    This is the check that would have caught the defect these files exist
    for.  Before the fix, section 2.9 said twenty-nine variants while the
    Figure 4A legend in the same file said thirty-five rows: the two describe
    the same set, so the manuscript contradicted itself on its own page.  No
    ``results/`` tree is required to see that, which is why this check runs
    everywhere, CI included, where the artifact checks cannot.
    """
    if not MANUSCRIPT.exists():  # pragma: no cover
        return [f"{MANUSCRIPT} is missing"]
    values, failures = _parse_prose_counts(MANUSCRIPT.read_text(encoding="utf-8"))

    def compare(left: str, right: tuple[str, ...], why: str) -> None:
        """Fail when a stated total disagrees with the parts it is made of."""
        if left not in values or any(k not in values for k in right):
            return  # the parse failure above already says so
        total, parts = values[left], [values[k] for k in right]
        if total != sum(parts):
            joined = " + ".join(f"{k}={v}" for k, v in zip(right, parts))
            failures.append(
                f"the manuscript contradicts itself: {left}={total} but "
                f"{joined} = {sum(parts)}. {why}"
            )

    compare(
        "attempted", ("fitted", "not_estimable"),
        "Section 2.9 states a total and its two parts; they must agree.",
    )
    compare(
        "candidates_screened", ("deposits_fitted", "candidates_unfitted"),
        "Section 2.1 splits the registry into the deposits that reached a "
        "model and those that did not.",
    )

    # The assertion that matters most: section 2.9's fitted count and the
    # Figure 4A legend's row count describe the same set of fits, and these
    # two are exactly what drifted apart before.
    if "fitted" in values and "figure4a_rows" in values:
        if values["fitted"] != values["figure4a_rows"]:
            failures.append(
                f"section 2.9 says {values['fitted']} variants were fitted but "
                f"the Figure 4A legend says {values['figure4a_rows']} rows; the "
                "two describe the same set of fits. This is the disagreement "
                "that stood in the submitted draft (twenty-nine against 35)."
            )

    if "deposits_fitted" in values and "figure4a_deposits" in values:
        if values["deposits_fitted"] != values["figure4a_deposits"]:
            failures.append(
                f"section 2.1 says {values['deposits_fitted']} deposits reached "
                f"a model but the Figure 4A legend groups "
                f"{values['figure4a_deposits']}"
            )
    return failures


# --------------------------------------------------------------------------
# Check 3: counts in the prose trace to artifacts on disk.
# --------------------------------------------------------------------------

def _sensitivity_frames() -> list[pd.DataFrame]:
    paths = sorted(glob.glob(str(ROOT / "results" / "*" / "analysis" / "sensitivity.parquet")))
    paths += sorted(glob.glob(str(ROOT / "results" / "*" / "bayesian" / "sensitivity.parquet")))
    return [pd.read_parquet(p) for p in paths]


def artifacts_available() -> bool:
    """results/ is gitignored; the artifact checks need a built tree."""
    return bool(_sensitivity_frames())


def sensitivity_counts() -> dict[str, int]:
    """Attempted, fitted and not-estimable variants, from the artifacts."""
    attempted = fitted = not_estimable = 0
    for frame in _sensitivity_frames():
        attempted += len(frame)
        if "status" in frame.columns:
            n_bad = int((frame["status"].astype(str) == "not_estimable").sum())
        else:  # stratum fits record no status; every row was fitted
            n_bad = 0
        not_estimable += n_bad
        fitted += len(frame) - n_bad
    return {
        "attempted": attempted,
        "fitted": fitted,
        "not_estimable": not_estimable,
    }


def _figure4a() -> pd.DataFrame | None:
    path = ROOT / "results" / "report" / "tables" / "Figure4a_sensitivity.parquet"
    return pd.read_parquet(path) if path.exists() else None


def check_prose_counts_trace_to_artifacts() -> list[str]:
    """Counts describing the analysis as a whole must match the artifacts.

    These are the numbers that have no single artifact cell behind them, so
    the per-quantity verification cannot reach them, and they are exactly the
    ones that drift when later revisions add fits.
    """
    failures: list[str] = []
    # Parse failures are not repeated here: check_prose_is_internally_consistent
    # reports them, runs in every invocation, and needs no artifacts, so an
    # unparseable manuscript already fails loudly exactly once.
    values, _ = _parse_prose_counts(MANUSCRIPT.read_text(encoding="utf-8"))
    counts = sensitivity_counts()

    for key in ("attempted", "fitted", "not_estimable"):
        if key in values and values[key] != counts[key]:
            failures.append(
                f"manuscript says {values[key]} {key} sensitivity variants; "
                f"the artifacts hold {counts[key]}"
            )

    # Figure 4A's legend counts the estimable rows and the deposits.  Whether
    # that row count agrees with section 2.9 is a question about the prose
    # alone, and is asked by check_prose_is_internally_consistent.
    frame = _figure4a()
    if frame is not None:
        if "figure4a_rows" in values and values["figure4a_rows"] != len(frame):
            failures.append(
                f"Figure 4A legend says {values['figure4a_rows']} rows; the "
                f"figure table holds {len(frame)}"
            )
        n_deposits = int(frame["dataset"].nunique())
        if "figure4a_deposits" in values and values["figure4a_deposits"] != n_deposits:
            failures.append(
                f"Figure 4A legend says {values['figure4a_deposits']} deposits; "
                f"the figure table holds {n_deposits}"
            )
    return failures


def check_registry_counts() -> list[str]:
    """"Twenty-five candidates ... five reached a model" must match config."""
    failures: list[str] = []
    text = MANUSCRIPT.read_text(encoding="utf-8")
    flat = re.sub(r"\s+", " ", text)

    spec = yaml.safe_load((ROOT / "config" / "screening_candidates.yaml").read_text())
    n_candidates = len(spec["candidates"])

    for pattern in (
        r"([A-Za-z\-]+) candidates were screened",
        r"all ([a-z\-]+) with the fields that decided",
        r"registry of ([a-z\-]+) candidate datasets",
    ):
        match = re.search(pattern, flat)
        if match is None:
            failures.append(f"manuscript no longer matches {pattern!r}")
            continue
        claimed = _as_int(match.group(1))
        if claimed != n_candidates:
            failures.append(
                f"manuscript says {claimed} candidates; the registry holds "
                f"{n_candidates}"
            )

    frame = _figure4a()
    if frame is not None:
        match = re.search(r"([A-Za-z\-]+) reached a fitted model", flat)
        if match is not None:
            claimed = _as_int(match.group(1))
            fitted = frame["dataset"].nunique()
            if claimed != fitted:
                failures.append(
                    f"manuscript says {claimed} deposits reached a model; the "
                    f"artifacts carry {fitted}"
                )
    return failures


# --------------------------------------------------------------------------

# --------------------------------------------------------------------------
# Check 6: the manuscript's count of AI-assisted commits is still true.
#
# Section 10 states how many commits credit an AI assistant. That number is
# the one claim in the manuscript which goes stale on its own, without anyone
# touching the prose, because every further assisted commit raises it. So the
# claim is written as a floor -- "more than ninety" -- and this check holds
# the floor to the largest round decade strictly below the real count. A floor
# can then never be false, and never drifts more than ten behind.
# --------------------------------------------------------------------------

_AI_TRAILER = "Co-Authored-By: Claude"
_AI_CLAIM = re.compile(r"more than ([a-z]+(?:[- ][a-z]+)*) commits crediting it")


def _git(*args: str) -> str | None:
    """Run git in the repository; None if it cannot answer."""
    try:
        done = subprocess.run(
            ("git", "-C", str(ROOT), *args),
            capture_output=True, text=True, timeout=30, check=False,
        )
    except (OSError, subprocess.SubprocessError):  # pragma: no cover
        return None
    return done.stdout if done.returncode == 0 else None


def history_available() -> bool:
    """False in a shallow clone, where the commit count would be a fiction."""
    if _git("rev-parse", "--git-dir") is None:
        return False
    shallow = _git("rev-parse", "--is-shallow-repository")
    return shallow is not None and shallow.strip() != "true"


def ai_commit_count() -> int:
    out = _git("log", "--fixed-strings", f"--grep={_AI_TRAILER}", "--format=%H")
    assert out is not None, "git log failed in a repository that is not shallow"
    return len([line for line in out.splitlines() if line.strip()])


def expected_floor(count: int) -> int:
    """The largest round decade strictly below count."""
    return max(0, (count - 1) // 10 * 10)


def check_ai_commit_count() -> list[str]:
    text = MANUSCRIPT.read_text(encoding="utf-8")
    match = _AI_CLAIM.search(text)
    if match is None:
        return [
            "the generative AI statement no longer claims a commit count; "
            f"expected a phrase matching {_AI_CLAIM.pattern!r}. If the claim "
            "was removed on purpose, remove this check with it."
        ]

    stated = _as_int(match.group(1))
    actual = ai_commit_count()
    wanted = expected_floor(actual)
    if stated == wanted:
        return []

    direction = "false" if stated >= actual else "stale"
    return [
        f"the generative AI statement says 'more than {match.group(1)}' "
        f"commits credit an AI assistant, but the history holds {actual}, so "
        f"the claim is {direction}. Write 'more than {_in_words(wanted)}'."
    ]


def _in_words(value: int) -> str:
    """Inverse of _as_int, for telling the author what to write instead."""
    for word, number in {**NUMBER_WORDS, **_TENS}.items():
        if number == value:
            return word
    if value < 100:
        tens, units = divmod(value, 10)
        return f"{_in_words(tens * 10)}-{_in_words(units)}"
    hundreds, rest = divmod(value, 100)
    head = f"{_in_words(hundreds)} hundred"
    return f"{head} {_in_words(rest)}" if rest else head


STATIC_CHECKS = (
    ("declared dimensions are delivered", check_declared_dimensions_are_delivered),
    ("unimplemented dimensions are disclosed", check_unimplemented_dimensions_are_disclosed),
    ("the prose agrees with itself", check_prose_is_internally_consistent),
)

HISTORY_CHECKS = (
    ("the AI commit count is still true", check_ai_commit_count),
)

ARTIFACT_CHECKS = (
    ("prose counts trace to artifacts", check_prose_counts_trace_to_artifacts),
    ("registry counts match the manuscript", check_registry_counts),
)


def main() -> int:
    failures: list[str] = []

    for label, check in STATIC_CHECKS:
        found = check()
        print(f"{'FAIL' if found else 'PASS'}  {label}")
        failures += found

    if history_available():
        for label, check in HISTORY_CHECKS:
            found = check()
            print(f"{'FAIL' if found else 'PASS'}  {label}")
            failures += found
    else:
        print("SKIP  history checks (shallow clone: no commit history to count)")

    if artifacts_available():
        for label, check in ARTIFACT_CHECKS:
            found = check()
            print(f"{'FAIL' if found else 'PASS'}  {label}")
            failures += found
    else:
        print("SKIP  artifact checks (results/ not built in this checkout)")

    if failures:
        print(f"\n{len(failures)} failure(s):")
        for line in failures:
            print(f"  - {line}")
        return 1
    print("\nall manuscript claims check out")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
