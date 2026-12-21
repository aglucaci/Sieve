"""How informative could Guangdong's missing habitat labels possibly be?

Xin et al. 2025 is by a wide margin the largest deposit screening found:
1,168 unpooled libraries, 185,416 harmonized cells. It is not fitted, and
for one reason only -- no published file carries a per-library habitat
label. Every cell clears harmonization and every cell then drops at the
`known_habitat` step. The labels exist upstream, because the authors
analysed habitat themselves, so one email to the corresponding author would
in principle unlock the whole deposit.

This script asks whether that email is worth sending, before sending it.

The question is a partial-identification one. The per-library labels are
missing, but the libraries, their detections and their coordinates are all
published. So: over every possible assignment of libraries to a settlement
arm and a non-built arm, what values could the standardized contrast take?
If the extreme assignments still leave the contrast tightly bounded, the
labels would settle little. If they leave it spanning the whole range, the
labels carry real information and the email is worth sending.

The bound is sharp and needs no model. For a split that puts k libraries in
the settlement arm, the contrast is maximised by taking the k libraries with
the highest detection rate and minimised by taking the k lowest; no other
assignment of that size can beat either. Sweeping k traces the envelope.

Two versions are computed, because they bracket the truth.

The free bound lets any library go to either arm. It is the widest possible
and is certainly too wide: habitat is a property of place, so two libraries
from one animal at one coordinate cannot sit in opposite arms.

The site bound requires libraries sharing a coordinate to share an arm,
which is what habitat being a property of place implies. It is the honest
one. The authors' own design is what makes it bite: 693 animals sit on 81
distinct coordinate pairs, both arms at the same localities, so whole sites
must move together and the achievable contrasts shrink.

Neither is an estimate of a habitat effect. Both are statements about what
the published data could not rule out, which is the only thing that can be
said while the labels are missing.

Run:  PYTHONPATH=scripts python scripts/bound_guangdong.py
      Progress goes to stderr, the result to stdout as JSON.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

SRC = Path("data/external/xin2025_guangdong")
LIBRARIES = SRC / "41467_2025_66462_MOESM4_ESM.xlsx"
MATRIX = SRC / "41467_2025_66462_MOESM6_ESM.xlsx"
OUT = Path("results/xin2025_guangdong")

#: The header sits on the third row; the two above it are the table title.
HEADER_ROW = 3
#: Split sizes to sweep, as a fraction of libraries in the settlement arm.
FRACTIONS = np.round(np.arange(0.05, 0.96, 0.05), 2)


def read_libraries(path: Path) -> pd.DataFrame:
    frame = pd.read_excel(path, sheet_name="Libarary Information",
                          header=HEADER_ROW - 1)
    frame.columns = [str(c).strip() for c in frame.columns]
    keep = {"Library ID": "library", "Host Taxonomy": "host",
            "Animal ID": "animal", "Tissue": "tissue",
            "Longtitude": "lon", "Latitude": "lat", "Region": "region"}
    missing = [c for c in keep if c not in frame.columns]
    if missing:
        raise SystemExit(f"library table is missing {missing}")
    frame = frame[list(keep)].rename(columns=keep).dropna(subset=["library"])
    frame["library"] = frame["library"].astype(str).str.strip()
    return frame.reset_index(drop=True)


def read_detections(path: Path, libraries: list[str]) -> pd.DataFrame:
    """The virus-by-library matrix, oriented by matching the library ids.

    The sheet is wider than it is tall, so which axis is which is checked
    against the library table rather than assumed.
    """
    raw = pd.read_excel(path, sheet_name="Sheet1", header=None)
    known = set(libraries)

    def hits(values) -> int:
        return sum(1 for v in values if str(v).strip() in known)

    best_row = max(range(min(12, len(raw))),
                   key=lambda i: hits(raw.iloc[i].tolist()))
    best_col = max(range(min(12, raw.shape[1])),
                   key=lambda j: hits(raw.iloc[:, j].tolist()))
    by_row, by_col = hits(raw.iloc[best_row]), hits(raw.iloc[:, best_col])
    print(f"  libraries across a row: {by_row}, down a column: {by_col}",
          file=sys.stderr)
    if max(by_row, by_col) < 50:
        raise SystemExit("could not locate the library axis in the matrix")

    if by_row >= by_col:
        header = raw.iloc[best_row].astype(str).str.strip()
        body = raw.iloc[best_row + 1:]
        body.columns = header
        body = body.loc[:, [c for c in body.columns if c in known]]
        matrix = body.apply(pd.to_numeric, errors="coerce")
    else:
        header = raw.iloc[:, best_col].astype(str).str.strip()
        body = raw.iloc[:, best_col + 1:]
        body.index = header
        body = body.loc[[i for i in body.index if i in known]]
        matrix = body.apply(pd.to_numeric, errors="coerce").T
    return matrix.fillna(0.0)


def detection_rate(matrix: pd.DataFrame) -> pd.Series:
    """Per library, the fraction of viral cells that are a detection.

    The contrast the project estimates is on a detection probability, so
    the per-library quantity that the bound sorts on is that probability.
    """
    present = (matrix > 0).astype(float)
    return present.mean(axis=0) if present.shape[1] > present.shape[0] \
        else present.mean(axis=1)


def sweep(rate: np.ndarray, groups: np.ndarray | None) -> list[dict]:
    """The sharp envelope of the contrast over every assignment.

    With no grouping the extremes are the top-k and bottom-k libraries. With
    grouping, whole sites move, so the sort is over sites weighted by size
    and the achievable split sizes are whatever the sites happen to allow.
    """
    rows = []
    if groups is None:
        order = np.sort(rate)
        n = order.size
        for f in FRACTIONS:
            k = max(1, min(n - 1, round(f * n)))
            hi = order[n - k:].mean() - order[:n - k].mean()
            lo = order[:k].mean() - order[k:].mean()
            rows.append({"fraction_settlement": float(f), "n_settlement": k,
                         "max_contrast": float(hi),
                         "min_contrast": float(lo)})
        return rows

    frame = pd.DataFrame({"rate": rate, "site": groups})
    site = frame.groupby("site")["rate"].agg(["mean", "size"])
    site = site.sort_values("mean")
    total = int(site["size"].sum())
    for f in FRACTIONS:
        want = f * total
        # Take whole sites from each end until the arm is about the size
        # wanted; the split sizes are the design's to give, not ours.
        top = site.iloc[::-1]
        k_hi = int(np.searchsorted(top["size"].cumsum().to_numpy(), want) + 1)
        k_lo = int(np.searchsorted(site["size"].cumsum().to_numpy(), want) + 1)
        k_hi, k_lo = min(k_hi, len(site) - 1), min(k_lo, len(site) - 1)

        def contrast(chosen: pd.DataFrame, rest: pd.DataFrame) -> float:
            a = np.average(chosen["mean"], weights=chosen["size"])
            b = np.average(rest["mean"], weights=rest["size"])
            return float(a - b)

        hi = contrast(top.iloc[:k_hi], top.iloc[k_hi:])
        lo = contrast(site.iloc[:k_lo], site.iloc[k_lo:])
        rows.append({"fraction_settlement": float(f),
                     "n_settlement_sites": k_hi,
                     "max_contrast": hi, "min_contrast": lo})
    return rows


def main() -> int:
    for path in (LIBRARIES, MATRIX):
        if not path.exists():
            print(f"missing {path}", file=sys.stderr)
            return 1
    print("reading the library table", file=sys.stderr)
    libs = read_libraries(LIBRARIES)
    print(f"  {len(libs)} library rows, {libs['animal'].nunique()} animals",
          file=sys.stderr)
    if "habitat" in {c.lower() for c in libs.columns}:
        print("  a habitat column is present -- this script is obsolete, "
              "fit the deposit instead", file=sys.stderr)
        return 1

    print("reading the detection matrix", file=sys.stderr)
    matrix = read_detections(MATRIX, libs["library"].tolist())
    rate = detection_rate(matrix)
    shared = [lib for lib in libs["library"] if lib in set(rate.index)]
    rate = rate.loc[shared]
    libs = libs.set_index("library").loc[shared]
    print(f"  {len(rate)} libraries carry a detection rate", file=sys.stderr)

    site = (libs["lon"].round(2).astype(str) + "_"
            + libs["lat"].round(2).astype(str)).to_numpy()
    free = sweep(rate.to_numpy(), None)
    bound = sweep(rate.to_numpy(), site)

    OUT.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(free).to_parquet(OUT / "bounds_free.parquet", index=False)
    pd.DataFrame(bound).to_parquet(OUT / "bounds_by_site.parquet", index=False)

    widest_free = max(r["max_contrast"] - r["min_contrast"] for r in free)
    widest_site = max(r["max_contrast"] - r["min_contrast"] for r in bound)
    result = {
        "deposit": "xin2025_guangdong",
        "n_libraries": len(rate),
        "n_animals": int(libs["animal"].nunique()),
        "n_sites": int(pd.unique(site).size),
        "mean_detection_rate": float(rate.mean()),
        "free_bound_widest_span": float(widest_free),
        "site_bound_widest_span": float(widest_site),
        "free_bound": free,
        "site_bound": bound,
        "reading": (
            "The span is how much the published data leave undetermined. A "
            "span far wider than any contrast the five fitted deposits "
            "returned means the labels would decide the answer rather than "
            "refine it, and the email is worth sending. A narrow span means "
            "the deposit could not settle the question whatever the labels "
            "say."),
        "caveat": (
            "Not an estimate of a habitat effect. These are the values the "
            "data cannot rule out while the labels are missing. Both arms "
            "of this deposit are human-modified land, so even with labels "
            "the contrast would be a modification gradient, not settlement "
            "against wild."),
    }
    (OUT / "bounds.json").write_text(json.dumps(result, indent=2))
    print(json.dumps(result, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
