"""Put the generated figures next to the manuscript, in docs/figures/.

The figures are build outputs: `sieve report` writes them under `results/`,
which is not tracked. The manuscript is in `docs/`, which is. Submitting or
sending the manuscript means sending its figures with it, so they have to
exist somewhere a reader of `docs/` can find them.

Copying them by hand is what this script exists to prevent. A hand copy is
right exactly once and silently wrong after the next re-render -- the same
defect that left `sensitivity.parquet` unreproducible and the suitability
scan two commits behind. So the copy is a command, it records where each
file came from, and it refuses to pretend a placeholder is a figure.

What is copied:

  PDF   tracked. Vector, small, and what a journal asks for.
  PNG   copied for viewing, but listed in .gitignore. At about half a
        megabyte each they would add several megabytes to history on every
        re-render, which is a poor trade for a raster copy of a vector file
        anybody can regenerate with one command.

A figure the manifest marks `not_generated` is NOT copied. Those render as
a placeholder saying what is missing, and a placeholder sitting in the
manuscript folder under a figure's name is the one file here that could be
submitted by mistake. They are listed in the manifest below instead.

Run:  python scripts/sync_manuscript_figures.py
      python scripts/sync_manuscript_figures.py --results-dir results/report
"""
from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import sys
from datetime import UTC, datetime
from pathlib import Path

DEST = Path("docs/figures")
FORMATS = ("pdf", "png")

#: The report numbers its own figures in the order it draws them; the
#: manuscript numbers the supplementary ones separately. Copying under the
#: report's name left `Figure6.pdf` in the manuscript folder as the file the
#: text calls Figure S1, which no reader could match up.
MANUSCRIPT_NAME = {"Figure6": "FigureS1", "Figure7": "FigureS2"}

#: Two supplementary figures are written by their own scripts rather than by
#: `sieve report`, into two other directories. They were cited in the text
#: and absent from this folder, which is how the manuscript came to travel
#: without two of the figures it refers to.
STANDALONE = (
    {"label": "FigureS3",
     "stem": Path("results/simulation/FigureS3_design"),
     "build": "python scripts/figure_simulation.py"},
    {"label": "FigureS4",
     "stem": Path("results/shandong_vector_surveillance/report/figures"
                  "/FigureS4_shandong"),
     "build": "PYTHONPATH=scripts python scripts/figure_shandong.py"},
)


def digest(path: Path) -> str:
    h = hashlib.sha256()
    h.update(path.read_bytes())
    return h.hexdigest()[:16]


def sync(report_dir: Path, dest: Path = DEST) -> dict:
    manifest_path = report_dir / "figure_manifest.json"
    if not manifest_path.exists():
        raise SystemExit(
            f"no figure manifest at {manifest_path}. Build the figures first:\n"
            "  python scripts/sieve/cli.py report --results-dir "
            "results/he2022_game_animals \\\n"
            "    --compare results/wuhan_shenzhen_megacities \\\n"
            "    --compare results/shandong_vector_surveillance \\\n"
            "    --compare results/cambodia_rodent_interfaces \\\n"
            "    --compare results/madagascar_marojejy_landuse \\\n"
            "    --out-dir results/report"
        )
    manifest = json.loads(manifest_path.read_text())
    dest.mkdir(parents=True, exist_ok=True)

    copied: list[dict] = []
    skipped: list[dict] = []
    for name, entry in sorted(manifest.items()):
        if entry.get("status") != "ok":
            # Named as the manuscript names it, so a reader checking the
            # text against this folder is not sent looking for "Figure7".
            skipped.append({"figure": MANUSCRIPT_NAME.get(name, name),
                            "report_name": name,
                            "why": entry.get("missing") or entry.get("status")})
            continue
        label = MANUSCRIPT_NAME.get(name, name)
        files = []
        for ext in FORMATS:
            src = report_dir / "figures" / f"{name}.{ext}"
            if not src.exists():
                continue
            shutil.copy2(src, dest / f"{label}.{ext}")
            files.append({"file": f"{label}.{ext}", "sha256_16": digest(src),
                          "bytes": src.stat().st_size})
        copied.append({"figure": label, "report_name": name,
                       "n": entry.get("n"), "files": files})

    # The supplementary figures that `sieve report` does not draw.
    for extra in STANDALONE:
        files = []
        for ext in FORMATS:
            src = extra["stem"].with_suffix(f".{ext}")
            if not src.exists():
                continue
            shutil.copy2(src, dest / f"{extra['label']}.{ext}")
            files.append({"file": f"{extra['label']}.{ext}",
                          "sha256_16": digest(src),
                          "bytes": src.stat().st_size})
        if files:
            copied.append({"figure": extra["label"],
                           "source": str(extra["stem"]), "files": files})
        else:
            skipped.append({"figure": extra["label"],
                            "why": f"not built; run: {extra['build']}"})

    # Any figure that is no longer generated must not linger here from an
    # earlier run, or the folder quietly keeps a figure the analysis has
    # stopped producing.
    live = {f["file"] for c in copied for f in c["files"]}
    removed = []
    for stale in sorted(dest.glob("Figure*.*")):
        if stale.name not in live:
            stale.unlink()
            removed.append(stale.name)

    record = {
        "generated_utc": datetime.now(UTC).isoformat(timespec="seconds"),
        "source": str(report_dir / "figures"),
        "note": ("Generated by scripts/sync_manuscript_figures.py. Do not edit "
                 "these files: re-render with `sieve report`, then re-run that "
                 "script. PNGs are untracked; PDFs are tracked."),
        "copied": copied,
        "not_generated": skipped,
        "removed_stale": removed,
    }
    (dest / "MANIFEST.json").write_text(json.dumps(record, indent=2) + "\n")
    return record


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--results-dir", default="results/report", type=Path)
    ap.add_argument("--dest", default=DEST, type=Path)
    args = ap.parse_args(argv)

    record = sync(args.results_dir, args.dest)
    for item in record["copied"]:
        names = ", ".join(f["file"] for f in item["files"])
        print(f"  {item['figure']:9} {names}")
    for item in record["not_generated"]:
        print(f"  {item['figure']:9} NOT COPIED -- {item['why']}", file=sys.stderr)
    for name in record["removed_stale"]:
        print(f"  removed stale {name}", file=sys.stderr)
    print(f"wrote {len(record['copied'])} figures to {args.dest}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
