"""The figure palette is defined once, in config/palette.yaml.

config/figures.yaml maps those colours onto figure roles. Nothing stops the
two drifting apart except this file, so it checks that every colour the
figures draw with is one the palette actually declares, and that the
categorical order the palette records is the order the deposits are drawn in.

The separation properties the palette relies on were established with a
colour-vision validator and are recorded in config/palette.yaml; what is
checked here is that the figures keep using the order those results apply to.
"""

from __future__ import annotations

from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]


def _config(name: str) -> dict:
    return yaml.safe_load((ROOT / "config" / name).read_text(encoding="utf-8"))


@pytest.fixture(scope="module")
def palette() -> dict:
    return _config("palette.yaml")


@pytest.fixture(scope="module")
def figure_palette() -> dict:
    return _config("figures.yaml")["style"]["palette"]


def _hexes(palette: dict) -> set[str]:
    return {c["hex"].upper() for c in palette["colours"].values()}


def test_the_palette_declares_a_hex_and_a_use_for_every_colour(palette):
    for name, colour in palette["colours"].items():
        assert colour["hex"].startswith("#"), name
        assert len(colour["hex"]) == 7, name
        assert colour["use"].strip(), f"{name} has no stated use"


def test_every_figure_colour_comes_from_the_palette(palette, figure_palette):
    declared = _hexes(palette)
    for role, value in figure_palette.items():
        values = value if isinstance(value, list) else [value]
        for hex_ in values:
            assert hex_.upper() in declared, (
                f"figures.yaml role {role!r} uses {hex_}, which config/palette.yaml "
                "does not declare; add it there or use a declared colour"
            )


def test_the_categorical_order_is_a_permutation_of_the_colours(palette):
    assert sorted(palette["categorical_order"]) == sorted(palette["colours"])


def test_deposits_follow_the_validated_categorical_order(palette, figure_palette):
    """The deposit cycle must be a prefix of the validated order.

    Reordering it would invalidate the colour-blindness separation recorded in
    config/palette.yaml, which was measured on adjacent pairs in that order.
    """
    by_name = {n: c["hex"].upper() for n, c in palette["colours"].items()}
    wanted = [by_name[n] for n in palette["categorical_order"]]
    drawn = [h.upper() for h in figure_palette["deposits"]]
    assert drawn == wanted[: len(drawn)], (
        "the deposit colours are no longer a prefix of categorical_order; "
        "re-run the palette validator before changing this"
    )


def test_amber_and_orange_are_never_adjacent(palette):
    """The one pair the validator rejects outright: ΔE 5.2 under deuteranopia."""
    order = palette["categorical_order"]
    i, j = order.index("golden_amber"), order.index("burnt_orange")
    assert abs(i - j) > 1, (
        "golden_amber and burnt_orange are adjacent in categorical_order; "
        "they are indistinguishable to a deuteranope"
    )


def test_the_habitat_pair_is_the_load_bearing_contrast(figure_palette):
    """settlement vs wild carries the paper's result and must stay distinct."""
    assert figure_palette["settlement"].upper() != figure_palette["wild"].upper()
    assert figure_palette["settlement"].upper() == "#E76F51"
    assert figure_palette["wild"].upper() == "#264653"
