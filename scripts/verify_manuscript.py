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

Run standalone::

    python scripts/verify_manuscript.py

Exit status is 0 when every check passes, 1 otherwise.  ``tests/
test_manuscript_claims.py`` runs the same functions under pytest.
"""

from __future__ import annotations

import glob
import re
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


def _as_int(token: str) -> int:
    """Read '37' or 'thirty-seven' as 37."""
    token = token.strip().lower().replace(",", "")
    if token.isdigit():
        return int(token)
    try:
        return NUMBER_WORDS[token]
    except KeyError:  # pragma: no cover - a word outside the table
        raise AssertionError(f"cannot read {token!r} as a number") from None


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
# Check 2: counts in the prose trace to artifacts on disk.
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
    text = MANUSCRIPT.read_text(encoding="utf-8")
    flat = re.sub(r"\s+", " ", text)

    counts = sensitivity_counts()

    # Section 2.9: "Thirty-seven variants were attempted across the five
    # deposits: thirty-five were fitted and two ... not estimable".
    claims = [
        (r"([A-Za-z\-]+|\d+) variants were attempted", "attempted"),
        (r"attempted across the five deposits: ([A-Za-z\-]+|\d+) were fitted", "fitted"),
        (r"were fitted and ([A-Za-z\-]+|\d+)\s*[\u2014-]\s*no-pools", "not_estimable"),
    ]
    for pattern, key in claims:
        match = re.search(pattern, flat)
        if match is None:
            failures.append(
                f"section 2.9 no longer states the {key} variant count in the "
                f"form this check reads (pattern {pattern!r}); update both "
                "together so the claim stays pinned"
            )
            continue
        claimed = _as_int(match.group(1))
        if claimed != counts[key]:
            failures.append(
                f"manuscript says {claimed} {key} sensitivity variants; the "
                f"artifacts hold {counts[key]}"
            )

    # Figure 4A's legend counts the estimable rows and the deposits.
    frame = _figure4a()
    if frame is not None:
        match = re.search(r"(\d+) rows over (\d+)\s*deposits", flat)
        if match is None:
            failures.append(
                "the Figure 4A legend no longer states 'N rows over M deposits'"
            )
        else:
            rows, deposits = int(match.group(1)), int(match.group(2))
            if rows != len(frame):
                failures.append(
                    f"Figure 4A legend says {rows} rows; the figure table holds "
                    f"{len(frame)}"
                )
            n_deposits = frame["dataset"].nunique()
            if deposits != n_deposits:
                failures.append(
                    f"Figure 4A legend says {deposits} deposits; the figure "
                    f"table holds {n_deposits}"
                )
            # The legend's row count and section 2.9's fitted count describe
            # the same set, and drifted apart once before.
            if rows != counts["fitted"]:
                failures.append(
                    f"Figure 4A shows {rows} fitted rows but section 2.9 "
                    f"implies {counts['fitted']}; the two describe the same set"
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

STATIC_CHECKS = (
    ("declared dimensions are delivered", check_declared_dimensions_are_delivered),
    ("unimplemented dimensions are disclosed", check_unimplemented_dimensions_are_disclosed),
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
