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

#: Where the inline copies go. The manuscript embeds these, not the 400 dpi
#: originals: at about half a megabyte each those are untracked, so a
#: manuscript that referenced them would show broken images in a fresh
#: checkout and could not be rebuilt without re-running the whole pipeline.
INLINE_DIR = "inline"
INLINE_WIDTH_PX = 1500
#: Flat-colour plots quantise well. 256 colours keeps the text crisp and
#: costs a little banding on the continuous colour bars, which is a fair
#: trade for roughly a quarter of the bytes; the tracked PDFs are the
#: submission-grade copies and are untouched by this.
INLINE_COLOURS = 256
#: US Letter with the one-inch margins the Word build sets.
TEXT_WIDTH_IN = 6.5
MAX_HEIGHT_IN = 8.5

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


def write_inline(src: Path, dest: Path) -> dict:
    """Write a page-sized copy of a figure for embedding in the document.

    The DPI is chosen so that the image lands at the text width without any
    sizing attribute in the Markdown: pandoc reads the pHYs chunk and sizes
    the picture from it, so the figure fits the page by construction rather
    than by a number repeated in every image link.
    """
    from PIL import Image

    im = Image.open(src).convert("RGB")
    width_in = TEXT_WIDTH_IN
    height_in = im.height * width_in / im.width
    if height_in > MAX_HEIGHT_IN:
        width_in = MAX_HEIGHT_IN * im.width / im.height
        height_in = MAX_HEIGHT_IN
    height_px = round(im.height * INLINE_WIDTH_PX / im.width)
    small = im.resize((INLINE_WIDTH_PX, height_px), Image.LANCZOS)
    dpi = INLINE_WIDTH_PX / width_in
    dest.parent.mkdir(parents=True, exist_ok=True)
    small.quantize(colors=INLINE_COLOURS, method=Image.MEDIANCUT).save(
        dest, "PNG", optimize=True, dpi=(dpi, dpi))
    return {"file": f"{INLINE_DIR}/{dest.name}",
            "bytes": dest.stat().st_size,
            "renders_at_in": [round(width_in, 2), round(height_in, 2)]}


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
            if ext == "png":
                files.append(write_inline(
                    src, dest / INLINE_DIR / f"{label}.png"))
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
            if ext == "png":
                files.append(write_inline(
                    src, dest / INLINE_DIR / f"{extra['label']}.png"))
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
    for stale in sorted((dest / INLINE_DIR).glob("Figure*.png")):
        if f"{INLINE_DIR}/{stale.name}" not in live:
            stale.unlink()
            removed.append(f"{INLINE_DIR}/{stale.name}")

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
