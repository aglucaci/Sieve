"""Tables S2 and S9 of Dubrulle et al. 2025, as a three-state stratum table.

This deposit is a published pair of supplementary tables, not a sequencing
archive, so there is no builder for it. What makes it worth transcribing is
that it is the only deposit in this registry holding BOTH POLES of the
estimand: traps inside village houses and traps inside semi-intact forest in
Marojejy National Park, with five land-use types between them.

All three states are published by the authors rather than inferred.

  Table S2 gives positives and animals screened for each of seven habitats.
  Its columns sum to 75/794, which is exactly the Rattus rattus line of
  Table S9, so the habitat rows are one host species across the whole
  gradient and the contrast is not confounded with species.

  Table S9 gives tested beside captured per species. The gap between them is
  the never-tested animal: 3 R. rattus, and for Coleura kibomalandy a single
  bat captured and never tested, for which the authors print a dash in the
  prevalence column rather than a zero.

What is NOT available, and the reason the fit carries no covariates: Table S2
publishes habitat, season, village, age and sex as separate MARGINALS of the
same 794 animals, not as a cross-tabulation. Season cannot be adjusted for
the way it is in the Cambodia fit, because no cell of habitat x season is
published. scripts/analyze_madagascar.py says what that costs.

Source: Ecology and Evolution 15(4):e70914, Tables S2 and S9.
DOI 10.1002/ece3.70914. PMC11975053. Licence CC BY.
sha256 of the files transcribed:
  ECE3-15-e70914-s002.xlsx
    3739d9eee802aca058ca52dc5768f658f600e209b6812bd2a898061b01320356
  ECE3-15-e70914-s009.xlsx
    748b566d6762577ab2732b708b61b32b78bc9d6bd6227b023fe5aa0a0a2123a5
"""
from pathlib import Path

import pandas as pd

# Table S2, "Habitat type". Published order is forest to village; it is kept.
HABITATS = ["Semi-intact forest", "Secondary forest", "Agroforest",
            "Brushy regrowth", "Agriculture", "Rice paddy", "Village"]

# Sieve's own habitat vocabulary.
#
# `village` is the settlement pole and is unambiguous: the authors trapped
# inside houses. The wild pole is the judgement call. Semi-intact forest
# inside the national park is the only arm that is wild in the sense the
# estimand means; secondary forest and brushy regrowth are regenerating from
# cultivation. All three are mapped to `non_built` because none of them is
# built or cultivated at the time of trapping, but the fit carries a variant
# that uses semi-intact forest ALONE as the reference, and that variant is
# the one to read if the pooled definition looks too generous.
SIEVE_HABITAT = {
    "Semi-intact forest": "non_built",
    "Secondary forest": "non_built",
    "Brushy regrowth": "non_built",
    "Agroforest": "agricultural",
    "Agriculture": "agricultural",
    "Rice paddy": "agricultural",
    "Village": "settlement",
}

# habitat: (animals screened, animals positive). Every cell was screened,
# so none of these is unassessable -- the never-tested animals are in
# Table S9 below and cannot be attributed to a habitat.
TABLE_S2_HABITAT = {
    "Semi-intact forest": (52, 0),
    "Secondary forest": (100, 5),
    "Agroforest": (116, 18),
    "Brushy regrowth": (118, 14),
    "Agriculture": (125, 15),
    "Rice paddy": (156, 20),
    "Village": (127, 3),
}

# The other marginals of the same 794 animals, transcribed so that the
# "these are marginals, not cells" claim above is checkable rather than
# asserted: each block must sum to the same total.
# level: (screened, positive, published percent positive)
TABLE_S2_OTHER = {
    "Village": {"Manantenina": (72, 6, 8.33), "Mandena": (557, 36, 6.46),
                "Sarahandrano": (165, 33, 20.0)},
    "Season": {"Dry": (244, 35, 14.34), "Wet": (146, 11, 7.53),
               "Transitional": (404, 28, 7.18)},
    "Age": {"Sub-adult": (137, 0, 0.0), "Adult": (595, 67, 11.26),
            "Unknown": (62, 8, 12.9)},
    "Sex": {"Male": (416, 51, 12.26), "Female": (375, 23, 6.13),
            "Unknown": (3, 1, 33.33)},
}

# A typo in the published Table S2, found by these checks and recorded here
# rather than silently repaired.
#
# The Season block's positive counts sum to 74, where every other block of
# the same 794 animals sums to 75. The authors' own percentage column
# settles which cell is wrong: 28/404 is 6.93%, but the printed percentage
# is 7.18%, and 7.18% of 404 is 29. With 29 the block reconciles.
#
# Nothing downstream depends on it, because habitat and season are separate
# marginals and the fit carries habitat alone. It is recorded because a
# deposit whose arithmetic was checked and found to have a flaw is a
# different object from one that was never checked.
SEASON_TYPO = {"level": "Transitional", "printed": 28, "implied_by_percent": 29}

# Table S9: species, (tested, captured). Tested < captured means animals
# that were caught and never screened: unassessable, not negative.
TABLE_S9 = {
    "Rattus rattus": (794, 797),
    "Mus musculus": (258, 259),
    "Suncus etruscus": (28, 28),
    "Suncus murinus": (133, 134),
    "Microgale brevicaudata": (324, 336),
    "Microgale longicaudata & prolixacaudata": (18, 18),
    "Microgale parvula": (4, 4),
    "Microgale talazaci": (4, 4),
    "Tenrec ecaudatus": (8, 8),
    "Setifer setosus": (50, 51),
    "Nesogale cf. talazaci": (6, 6),
    "Eliurus ellermani": (1, 1),
    "Eliurus grandidieri": (1, 1),
    "Eliurus minor": (3, 3),
    "Eliurus webbi": (21, 21),
    "Nesomys audeberti": (9, 9),
    "Nesomys rufus": (1, 1),
    "Paremballonura atrata": (16, 16),
    "Coleura kibomalandy": (0, 1),
    "Macronycteris commersoni": (4, 5),
    "Miniopterus brachytragos": (1, 3),
    "Miniopterus gleni": (1, 1),
    "Miniopterus griveaudi": (15, 25),
    "Chaerephon atsinanana": (25, 25),
    "Mops leucostigma": (6, 6),
    "Rousettus madagascariensis": (51, 123),
    "Myotis goudoti": (107, 144),
    "Laephotis matroka": (1, 1),
}

# Only R. rattus was ever found positive; every other species is a screened
# zero, which Table S9 states as a prevalence of 0 over a real denominator.
POSITIVE_SPECIES = {"Rattus rattus": 75}

rows = []
for habitat, (n, k) in TABLE_S2_HABITAT.items():
    rows.append({
        "dataset": "madagascar_marojejy_landuse",
        "pathogen": "hantavirus",            # ANJZV-like, one lineage
        "host_species": "Rattus rattus",
        "habitat_published": habitat,
        "habitat": SIEVE_HABITAT[habitat],
        "n_screened": n,
        "n_positive": k,
        "detection": "positive" if k > 0 else "negative",
    })
frame = pd.DataFrame(rows)

# --- arithmetic checks against the authors' own published totals -----------
#
# The identity that matters most: the habitat columns must reproduce the
# Rattus rattus line of Table S9. If they do not, the habitat rows are not
# one species and the contrast means something else entirely.
got_n = int(frame.n_screened.sum())
got_k = int(frame.n_positive.sum())
assert (got_n, got_k) == (794, 75), (got_n, got_k)
assert TABLE_S9["Rattus rattus"][0] == got_n
assert POSITIVE_SPECIES["Rattus rattus"] == got_k
assert round(100 * got_k / got_n, 2) == 9.45

# Every other S2 block is a marginal of the same animals, so each must sum
# to the same total. This is what licenses the claim that habitat and season
# are not crossed and season therefore cannot enter the model.
for block, levels in TABLE_S2_OTHER.items():
    tot_n = sum(n for n, _, _ in levels.values())
    tot_k = sum(k for _, k, _ in levels.values())
    expected_k = 75 - (1 if block == "Season" else 0)
    assert (tot_n, tot_k) == (794, expected_k), (block, tot_n, tot_k)
    # Every printed count must agree with its own printed percentage, to
    # within rounding. The one cell that does not is the typo above.
    for level, (n, k, pct) in levels.items():
        implied = round(pct * n / 100)
        if (block, level) == ("Season", SEASON_TYPO["level"]):
            assert k == SEASON_TYPO["printed"]
            assert implied == SEASON_TYPO["implied_by_percent"]
            continue
        assert implied == k, (block, level, k, pct, implied)

species = pd.DataFrame([
    {"dataset": "madagascar_marojejy_landuse",
     "host_species": s,
     "n_tested": tested,
     "n_captured": captured,
     "n_unassessable": captured - tested,
     "n_positive": POSITIVE_SPECIES.get(s, 0),
     "detection": ("unassessable" if tested == 0
                   else "positive" if POSITIVE_SPECIES.get(s, 0) else "negative")}
    for s, (tested, captured) in TABLE_S9.items()])
assert (species.n_unassessable >= 0).all()

# Published group totals from Table S9, as a second check on the species
# transcription.
GROUP_TOTALS = {
    "nonnative": (["Rattus rattus", "Mus musculus", "Suncus etruscus",
                   "Suncus murinus"], 1213, 1218),
    "endemic": (["Microgale brevicaudata",
                 "Microgale longicaudata & prolixacaudata",
                 "Microgale parvula", "Microgale talazaci", "Tenrec ecaudatus",
                 "Setifer setosus", "Nesogale cf. talazaci",
                 "Eliurus ellermani", "Eliurus grandidieri", "Eliurus minor",
                 "Eliurus webbi", "Nesomys audeberti", "Nesomys rufus"],
                450, 463),
    "bats": (["Paremballonura atrata", "Coleura kibomalandy",
              "Macronycteris commersoni", "Miniopterus brachytragos",
              "Miniopterus gleni", "Miniopterus griveaudi",
              "Chaerephon atsinanana", "Mops leucostigma",
              "Rousettus madagascariensis", "Myotis goudoti",
              "Laephotis matroka"], 227, 350),
}
for group, (members, tested, captured) in GROUP_TOTALS.items():
    sub = species[species.host_species.isin(members)]
    assert len(sub) == len(members), (group, len(sub), len(members))
    assert int(sub.n_tested.sum()) == tested, (group, int(sub.n_tested.sum()))
    assert int(sub.n_captured.sum()) == captured, (group,
                                                   int(sub.n_captured.sum()))

# Exactly one species was captured and never screened at all. That cell is
# the authors' own dash, and it is the reason this deposit clears the
# constraint that decides feasibility.
never = species[species.n_tested == 0]
assert list(never.host_species) == ["Coleura kibomalandy"], list(never.host_species)

# As with the Shandong transcription, everything above is arithmetic on
# constants, so importing this module IS the check. The writes stay under
# __main__ because `results/` is not tracked and an import that writes
# would fail in a fresh checkout.
if __name__ == "__main__":
    out = Path("results/madagascar_marojejy_landuse/processed")
    out.mkdir(parents=True, exist_ok=True)
    frame.to_parquet(out / "madagascar_habitat_detections.parquet", index=False)
    species.to_parquet(out / "madagascar_species_screening.parquet", index=False)
    frame.to_csv(out / "madagascar_habitat_detections.csv", index=False)
    print(frame.to_string(index=False))
    print()
    print(f"{int(species.n_unassessable.sum())} animals captured and never "
          f"screened, across {int((species.n_unassessable > 0).sum())} species")
    print("every published total reproduced from the transcribed cells")
