"""Emit the screening registry as the manuscript's supplementary table.

A reviewer cannot judge whether conclusions about "public virome data"
generalize from a survey whose membership is not visible. This writes every
candidate the registry holds -- not only the five that were fitted -- with the
fields that decide suitability, so the exclusions can be audited one by one.

The table is generated from `config/screening_candidates.yaml` rather than
maintained by hand, so it cannot drift from the registry the scan reproduces.
"""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parent.parent
SRC = ROOT / "config" / "screening_candidates.yaml"
OUT_MD = ROOT / "docs" / "SUPPLEMENTARY_TABLE_S1.md"
OUT_CSV = ROOT / "docs" / "screening_registry.csv"

# Why each status did or did not reach a model, in the reviewer's terms:
# a structural deficiency cannot be repaired from what is published, a
# recoverable one could be with a table the authors already hold.
RECOVERABILITY = {
    "verified_suitable": "n/a (suitable)",
    "suitable_after_repair": "recoverable (repair documented)",
    "verified_unsuitable": "structural",
    "unsuitable_as_retrieved": "unknown (retrieval incomplete)",
    "reachable": "unknown (not screened)",
    "blocked": "recoverable (manual download)",
    "no_artifact": "recoverable (authors hold the table)",
    "literature_only": "structural (nothing to screen)",
}


def _arm(value) -> str:
    """Render an arm flag for a reader rather than for a parser."""
    if isinstance(value, bool):
        return "yes" if value else "no"
    text = str(value).strip().lower()
    return {"true": "yes", "false": "no", "none": "unknown",
            "nan": "unknown", "": "unknown"}.get(text, str(value))


def _clip(text: str, limit: int) -> str:
    """Cut at a word boundary: a sentence severed mid-word reads as damage."""
    if len(text) <= limit:
        return text
    cut = text[:limit].rsplit(" ", 1)[0]
    return cut.rstrip(" ,;:") + " \u2026"


def rows() -> pd.DataFrame:
    reg = yaml.safe_load(SRC.read_text())
    out = []
    for key, c in reg["candidates"].items():
        a = c.get("assessment") or {}
        reason = c.get("rejected_because") or c.get("note") or a.get("evidence") or ""
        out.append({
            "key": key,
            "title": (c.get("title") or "").strip(),
            "doi": c.get("doi") or c.get("preprint_doi") or "",
            "country": a.get("country", ""),
            "region": a.get("region", ""),
            "observation_unit": a.get("unit", ""),
            "response_states": a.get("response", ""),
            "habitat_axis": (c.get("habitat_axis") or "").strip(),
            "habitat_arms": a.get("habitat_arms", ""),
            "urban_arm": _arm(c.get("urban_arm", "")),
            "wild_arm": _arm(c.get("wild_arm", "")),
            "panel_type": a.get("lineage_type", ""),
            "n_lineages": a.get("lineages", ""),
            "depth_source": a.get("depth_source", ""),
            "sample_size": " ".join((c.get("sample_size") or "").split()),
            "status": c["status"],
            "fitted": bool(c.get("fitted", False)),
            "deficiency": RECOVERABILITY.get(c["status"], "unclassified"),
            "reason": _clip(" ".join(str(reason).split()), 700),
        })
    frame = pd.DataFrame(out).sort_values(
        ["fitted", "status", "key"], ascending=[False, True, True])
    return frame.reset_index(drop=True)


def main() -> int:
    frame = rows()
    OUT_CSV.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(OUT_CSV, index=False)

    fitted = int(frame.fitted.sum())
    lines = [
        "# Supplementary Table S1 — the screening registry",
        "",
        f"Every one of the {len(frame)} candidate datasets considered, "
        f"of which {fitted} were fitted. Generated from "
        "`config/screening_candidates.yaml` by "
        "`scripts/make_screening_table.py`; the machine-readable form is "
        "`docs/screening_registry.csv`.",
        "",
        "| # | Dataset | Country | Unit | Response states | Habitat axis | "
        "Panel | Status | Fitted | Deficiency |",
        "|---|---|---|---|---|---|---|---|---|---|",
    ]
    for i, r in frame.iterrows():
        lines.append(
            f"| {i + 1} | {r.key} | {r.country} | {r.observation_unit} | "
            f"{r.response_states} | {r.habitat_axis or '—'} | {r.panel_type} | "
            f"{r.status} | {'yes' if r.fitted else 'no'} | {r.deficiency} |")
    lines += ["", "## Why each candidate was or was not fitted", ""]
    for i, r in frame.iterrows():
        lines.append(f"**{i + 1}. {r.key}** — {r.title}")
        lines.append("")
        if r.doi:
            lines.append(f"- DOI: {r.doi}")
        if r.sample_size:
            lines.append(f"- Sampling: {r.sample_size}")
        lines.append(f"- Arms present: urban — {r.urban_arm}; "
                     f"wild/non-built — {r.wild_arm}")
        lines.append(f"- Panel: {r.panel_type}"
                     + (f", {r.n_lineages} lineages" if r.n_lineages != "" else ""))
        lines.append(f"- Depth: {r.depth_source}")
        if r.reason:
            lines.append(f"- Assessment: {r.reason}")
        lines.append("")
    OUT_MD.write_text("\n".join(lines) + "\n")

    counts = frame.status.value_counts().to_dict()
    print(f"wrote {OUT_MD.relative_to(ROOT)} and "
          f"{OUT_CSV.relative_to(ROOT)}: {len(frame)} candidates, "
          f"{fitted} fitted", file=sys.stderr)
    for k, v in sorted(counts.items()):
        print(f"  {k}: {v}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
