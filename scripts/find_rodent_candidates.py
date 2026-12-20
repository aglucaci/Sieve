"""Search the literature for rodent deposits that might answer this question.

What this script does NOT do is decide whether a study is usable. It cannot.
The decisive criterion in this project is whether a deposit distinguishes
detected from tested-and-absent from never-tested, and essentially no
abstract says. `sieve assess` refuses to infer a verdict from an unrecorded
field, and the same discipline applies here: this produces a *reading list
in priority order, with the reason for each*, and nothing more.

That is still worth automating. The registry's twenty candidates were found
by hand, which is slow, unrepeatable and silently biased toward what the
searcher already knew. This runs a declared set of queries against Europe
PMC, removes what the registry already holds, and ranks the rest by two
signals an abstract *can* carry:

  contrast   Does the study compare habitats at all? Without two arms there
             is nothing to contrast, and this is the cheapest thing to rule
             out. A paper about rodent viruses in one city is not a
             candidate however good it is.
  denominator  Does it report what was screened, not only what was found?
             A prevalence, an "n tested", a percentage: any of these implies
             a denominator exists, which is the precondition for a
             three-state response even though it does not establish one.

A hit scoring on both is worth reading. One signal means "maybe, and here is
which half is missing". Neither means skip. Those words are reading
priorities, not verdicts, and the report says so on its face.

Raw responses are cached under data/external/, so a screen can be re-run,
audited or re-scored months later without the network returning something
different. Treat everything fetched here as untrusted text: it is scored by
regular expression and never executed.

Run:  python scripts/find_rodent_candidates.py
      python scripts/find_rodent_candidates.py --offline   # re-score cache
      python scripts/find_rodent_candidates.py --page-size 100 --max-pages 3
"""
from __future__ import annotations

import argparse
import json
import re
import sys
import time
import urllib.parse
import urllib.request
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

API = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
#: A generic client name. The project's own contact details are deliberately
#: not sent to a third-party service.
USER_AGENT = "sieve-candidate-search/0.1"

CACHE = Path("data/external/candidate_search")
OUT = Path("results/candidate_search")
REGISTRY = Path("config/screening_candidates.yaml")

#: Each query is one way of asking the same question, because no single
#: phrasing finds them all: a study may call its arms urban and rural, or
#: name an urbanisation gradient, or never use either word and speak of
#: land use. The overlap between queries is the point -- a paper found by
#: several is usually more on-topic than one found by a single lucky term.
QUERIES: tuple[tuple[str, str], ...] = (
    ("urban_rodent_virome",
     '(rodent OR rat OR rats OR mouse OR mice OR shrew) AND '
     '(virome OR metatranscriptom* OR "viral diversity") AND '
     '(urban OR urbanisation OR urbanization OR city)'),
    ("urbanisation_gradient",
     '(rodent OR rat OR rats OR shrew) AND '
     '("urbanisation gradient" OR "urbanization gradient" OR '
     '"urban-rural gradient" OR "land use gradient")'),
    ("urban_rural_pathogen",
     '(rodent OR rat OR rats OR shrew) AND (virus OR viral OR pathogen) AND '
     '(urban AND (rural OR sylvatic OR forest OR farmland OR agricultural))'),
    ("rodent_prevalence_habitat",
     '(rodent OR rat OR rats OR shrew) AND (prevalence OR seroprevalence) AND '
     '(habitat OR "land use" OR landscape) AND (virus OR viral)'),
    ("synanthropic_rodent_virus",
     '(synanthropic OR commensal OR peridomestic) AND (rodent OR rat OR shrew) '
     'AND (virus OR viral OR virome)'),
)

# --- scoring -----------------------------------------------------------
# Deliberately blunt. A regular expression over an abstract is evidence of
# what a paper talks about, never of what its tables contain, and a clever
# scorer here would only disguise that.

CONTRAST = re.compile(
    r"\b(urban\w*|peri-?urban|suburban|rural|sylvatic|forest\w*|farmland|"
    r"agricultur\w*|woodland|greenspace|green space|wild|natural habitat|"
    r"land[- ]use|landscape|gradient|interface\w*)\b", re.I)
#: Two arms, not one word repeated: a study of city rats says "urban" ten
#: times and contrasts nothing.
BUILT = re.compile(r"\b(urban\w*|peri-?urban|suburban|city|cities|"
                   r"settlement\w*|village\w*|domestic|household\w*)\b", re.I)
UNBUILT = re.compile(r"\b(rural|sylvatic|forest\w*|farmland|agricultur\w*|"
                     r"woodland|greenspace|green space|wild|natural|"
                     r"savanna\w*|grassland\w*)\b", re.I)
DENOMINATOR = re.compile(
    r"\b(prevalence|seroprevalence|\d+\s*(?:of|/)\s*\d+|n\s*=\s*\d+|"
    r"tested|screened|sampled|examined|positivity|detection rate)\b", re.I)
#: The thing that actually decides it, on the rare occasion an abstract says.
THREE_STATE = re.compile(
    r"\b(negative|absent|not detected|no .{0,20}detected|undetected|"
    r"screened negative|all .{0,15}negative)\b", re.I)
#: Comparative phrasing that implies two or more arms without naming any in
#: the vocabulary above.
COMPARATIVE = re.compile(
    r"\b(across\s+(?:\w+\s+){0,3}(?:habitats?|sites?|land[- ]use|landscapes?|"
    r"environments?|gradients?)|habitat (?:types?|heterogeneity)|"
    r"land[- ]use types?|ecological gradients?|between habitats?|"
    r"compared?(?:\s+\w+){0,3}\s+habitats?)\b", re.I)

#: Rules a hit out regardless of the rest.
OFF_TOPIC = re.compile(
    r"\b(human patients?|clinical trial|cell culture|cell line|in vitro|"
    r"vaccine candidate|crystal structure|knockout mice|mouse model|"
    r"murine model|laboratory mice)\b", re.I)


def fetch(query: str, page_size: int, max_pages: int,
          cache: Path, offline: bool) -> list[dict[str, Any]]:
    """Run one query, with every raw page kept on disk."""
    cache.mkdir(parents=True, exist_ok=True)
    results: list[dict[str, Any]] = []
    cursor = "*"
    for page in range(max_pages):
        blob = cache / f"{_slug(query)}_{page}.json"
        if offline or blob.exists():
            if not blob.exists():
                break
            payload = json.loads(blob.read_text())
        else:
            url = API + "?" + urllib.parse.urlencode({
                "query": query, "format": "json", "pageSize": page_size,
                "cursorMark": cursor, "resultType": "core",
            })
            req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
            with urllib.request.urlopen(req, timeout=60) as fh:
                payload = json.loads(fh.read().decode("utf-8"))
            blob.write_text(json.dumps(payload, indent=1))
            time.sleep(0.5)  # be a good citizen of a free API
        batch = (payload.get("resultList") or {}).get("result") or []
        results.extend(batch)
        nxt = payload.get("nextCursorMark")
        if not batch or not nxt or nxt == cursor:
            break
        cursor = nxt
    return results


def _slug(text: str) -> str:
    return re.sub(r"[^a-z0-9]+", "_", text.lower())[:60]


def registry_keys(path: Path) -> set[str]:
    """Identifiers the registry already holds, so known studies drop out."""
    if not path.exists():
        return set()
    import yaml
    data = yaml.safe_load(path.read_text()) or {}
    known: set[str] = set()
    for entry in (data.get("candidates") or {}).values():
        for field in ("doi", "preprint_doi", "pmcid", "preprint_pmcid", "pmid"):
            value = entry.get(field)
            if value:
                known.add(str(value).strip().lower())
        title = entry.get("title")
        if title:
            known.add(_slug(str(title))[:48])
    return known


def score(record: dict[str, Any]) -> dict[str, Any]:
    """Rank one hit as a thing to read. Not a verdict on the deposit."""
    abstract = str(record.get("abstractText") or "").strip()
    text = " ".join(str(record.get(k) or "")
                    for k in ("title", "abstractText", "keywordList"))
    reasons: list[str] = []

    # No abstract is not a silent abstract. Scoring a title alone and
    # calling the result `skip` would be the inference this whole project
    # refuses: a conclusion drawn from our own ignorance. These get their
    # own tier and stay in the list.
    if not abstract:
        return {"tier": "unknown",
                "reasons": ["no abstract retrieved, so nothing can be scored; "
                            "the title alone is not evidence of absence"],
                "signals": {"abstract": False}}

    if OFF_TOPIC.search(text) and not CONTRAST.search(text):
        return {"tier": "skip", "reasons": ["reads as clinical or laboratory work"],
                "signals": {}}

    named_arms = bool(BUILT.search(text) and UNBUILT.search(text))
    # A study can compare habitats without using any word in the vocabulary
    # above: "across four distinct ecological habitats" names no arm this
    # scorer knows, and treating that as "no contrast" cost a real candidate
    # its place on the list. Comparative phrasing counts as an arm signal,
    # with the arms recorded as unidentified rather than assumed absent.
    compares = bool(COMPARATIVE.search(text))
    both_arms = named_arms or compares
    has_denom = bool(DENOMINATOR.search(text))
    hints_absence = bool(THREE_STATE.search(text))

    if named_arms:
        reasons.append("names a built and an unbuilt arm")
    elif compares:
        reasons.append("compares habitats, but does not name the arms in the "
                       "abstract: which arms it has must be read from the paper")
    elif CONTRAST.search(text):
        reasons.append("habitat words, but only one arm is named")
    else:
        reasons.append("no habitat contrast in the abstract")
    if has_denom:
        reasons.append("reports a denominator or prevalence")
    else:
        reasons.append("no denominator language: may report finds only")
    if hints_absence:
        reasons.append("mentions absence explicitly, which is rare and good")

    if both_arms and has_denom:
        tier = "read"
    elif both_arms or has_denom:
        tier = "maybe"
    else:
        tier = "skip"
    return {"tier": tier, "reasons": reasons,
            "signals": {"both_arms": both_arms, "named_arms": named_arms,
                        "compares_habitats": compares, "denominator": has_denom,
                        "mentions_absence": hints_absence}}


def screen(records: list[dict[str, Any]], known: set[str]) -> list[dict[str, Any]]:
    seen: dict[str, dict[str, Any]] = {}
    for record in records:
        ident = (record.get("doi") or record.get("pmcid")
                 or record.get("pmid") or record.get("id") or "")
        key = str(ident).strip().lower()
        title_key = _slug(str(record.get("title") or ""))[:48]
        if not key:
            continue
        if key in known or title_key in known:
            continue
        if key in seen:
            seen[key]["found_by"] = sorted(
                set(seen[key]["found_by"]) | set(record.get("_found_by", [])))
            continue
        verdict = score(record)
        seen[key] = {
            "id": key,
            "title": re.sub(r"\s+", " ", str(record.get("title") or "")).strip(),
            "journal": record.get("journalTitle"),
            "year": record.get("pubYear"),
            "doi": record.get("doi"),
            "pmcid": record.get("pmcid"),
            "open_access": record.get("isOpenAccess"),
            "found_by": record.get("_found_by", []),
            **verdict,
        }
    order = {"read": 0, "maybe": 1, "unknown": 2, "skip": 3}
    return sorted(seen.values(),
                  key=lambda r: (order[r["tier"]], -len(r["found_by"]),
                                 -(int(r["year"]) if str(r.get("year") or "").isdigit() else 0)))


def report_markdown(rows: list[dict[str, Any]], queries: int) -> str:
    counts = {t: sum(1 for r in rows if r["tier"] == t)
              for t in ("read", "maybe", "unknown", "skip")}
    lines = [
        "# Candidate search",
        "",
        f"Generated {datetime.now(UTC).isoformat(timespec='seconds')} by "
        "`scripts/find_rodent_candidates.py` over "
        f"{queries} queries against Europe PMC.",
        "",
        f"{len(rows)} studies not already in the registry: "
        f"{counts['read']} to read, {counts['maybe']} possible, "
        f"{counts['unknown']} unscorable, {counts['skip']} to skip.",
        "",
        "**These tiers are reading priorities, not verdicts.** An abstract "
        "cannot say whether a deposit distinguishes tested-and-absent from "
        "never-tested, which is the criterion that decides every case here. "
        "`read` means both a habitat contrast and a denominator are visible "
        "in the abstract; it does not mean the study is usable, and a `skip` "
        "whose abstract is merely terse may still be.",
        "",
    ]
    for tier, heading in (("read", "Worth reading"),
                          ("maybe", "Possible, one signal missing"),
                          ("unknown", "Cannot be triaged: no abstract retrieved"),
                          ("skip", "Nothing to contrast or nothing to count")):
        members = [r for r in rows if r["tier"] == tier]
        if not members:
            continue
        lines += [f"## {heading} ({len(members)})", ""]
        for r in members if tier != "skip" else members[:25]:
            found = ", ".join(r["found_by"]) or "—"
            lines.append(f"**{r['title']}**")
            lines.append("")
            lines.append(f"{r.get('journal') or '—'} {r.get('year') or ''} · "
                         f"`{r['id']}` · open access: "
                         f"{'yes' if r.get('open_access') == 'Y' else 'no'} · "
                         f"found by: {found}")
            lines.append("")
            for reason in r["reasons"]:
                lines.append(f"- {reason}")
            lines.append("")
        if tier == "skip" and len(members) > 25:
            lines += [f"_...and {len(members) - 25} more, in the JSON._", ""]
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--page-size", type=int, default=100)
    ap.add_argument("--max-pages", type=int, default=2)
    ap.add_argument("--offline", action="store_true",
                    help="re-score the cache without touching the network")
    ap.add_argument("--cache-dir", type=Path, default=CACHE)
    ap.add_argument("--out-dir", type=Path, default=OUT)
    ap.add_argument("--registry", type=Path, default=REGISTRY)
    args = ap.parse_args(argv)

    known = registry_keys(args.registry)
    print(f"registry holds {len(known)} identifiers to exclude", file=sys.stderr)

    records: list[dict[str, Any]] = []
    for name, query in QUERIES:
        hits = fetch(query, args.page_size, args.max_pages,
                     args.cache_dir, args.offline)
        for hit in hits:
            hit["_found_by"] = [name]
        print(f"  {name:28} {len(hits):4} hits", file=sys.stderr)
        records.extend(hits)

    rows = screen(records, known)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    (args.out_dir / "candidates.json").write_text(json.dumps(rows, indent=2) + "\n")
    (args.out_dir / "candidates.md").write_text(
        report_markdown(rows, len(QUERIES)) + "\n")

    counts = {t: sum(1 for r in rows if r["tier"] == t)
              for t in ("read", "maybe", "unknown", "skip")}
    print(f"{len(rows)} new studies: {counts['read']} read, "
          f"{counts['maybe']} maybe, {counts['unknown']} unscorable, "
          f"{counts['skip']} skip", file=sys.stderr)
    print(json.dumps({"new": len(rows), **counts,
                      "report": str(args.out_dir / "candidates.md")}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
