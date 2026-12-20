"""The rdchiral boundary, pinned.

rdchiral is widely used, which is not evidence about the version this project
imports. Every expectation here was established from the chemistry or from the
pinned library's observed behaviour, and the limitation these tests record is
the reason the error path is part of the contract rather than an accident.
"""

import pytest

from valence import (
    TEMPLATE_SETTINGS,
    TEMPLATE_SETTINGS_DIGEST,
    apply_template,
    extract_template,
)

# Primary alcohol to aldehyde, fully mapped. Four atoms, every map number on
# both sides, so nothing about the template depends on an unmapped atom.
OXIDATION = "[CH3:1][CH2:2][CH2:3][OH:4]>>[CH3:1][CH2:2][CH:3]=[O:4]"

# The retro template that encodes: an aldehyde carbon bearing one aliphatic
# carbon came from the corresponding primary alcohol.
OXIDATION_SMARTS = "[C:1]-[CH;D2;+0:2]=[O;H0;D1;+0:3]>>[C:1]-[CH2;D2;+0:2]-[OH;D1;+0:3]"

# Fischer esterification. The acid oxygen that leaves as water carries map 4 on
# the left and has no counterpart on the right, so the extracted retro template
# names an atom its own reactant pattern does not describe.
ESTERIFICATION = (
    "[CH3:1][C:2](=[O:3])[OH:4].[CH3:5][OH:6]>>[CH3:1][C:2](=[O:3])[O:6][CH3:5]"
)


def test_the_template_a_mapped_oxidation_encodes():
    got = extract_template(OXIDATION)
    assert got["status"] == "extracted"
    assert got["template"]["reaction_smarts"] == OXIDATION_SMARTS


def test_the_key_is_over_the_whole_template_not_the_smarts_alone():
    """intra_only and dimer_only change what matches, so they must be bound."""
    first = extract_template(OXIDATION)
    second = extract_template(
        "[CH3:1][CH2:2][CH2:3][CH2:4][OH:5]>>[CH3:1][CH2:2][CH2:3][CH:4]=[O:5]"
    )
    assert first["template"]["reaction_smarts"] == second["template"]["reaction_smarts"]
    assert set(first["template"]) == {
        "reaction_smarts",
        "intra_only",
        "dimer_only",
        "necessary_reagent",
    }
    assert first["key"] == second["key"]


def test_an_inconsistent_map_yields_its_own_answer_and_no_template():
    """A template extracted from a broken map would mean nothing.

    The validity answer is returned unchanged rather than flattened into a
    missing template, so a consumer cannot read "no template here" when what
    happened is that the map does not describe a reaction.
    """
    got = extract_template("[CH3:1][CH3:1]>>[CH3:1][CH3:1]")
    assert got["status"] == "invalid"
    assert "template" not in got


def test_an_element_change_across_the_arrow_is_caught_before_extraction():
    got = extract_template("[CH3:1][Br:2]>>[CH3:1][Cl:2]")
    assert got["status"] == "invalid"
    assert "template" not in got


def test_the_template_proposes_the_alcohol_for_an_aldehyde():
    got = apply_template(OXIDATION_SMARTS, "CCC=O")
    assert got["status"] == "applied"
    assert got["precursor_sets"] == [("CCCO",)]


def test_the_template_proposes_nothing_for_a_product_it_does_not_match():
    """Benzaldehyde's carbonyl neighbour is aromatic; the pattern wants aliphatic.

    No outcome is not an error and not a refutation: most templates do not
    apply to most products.
    """
    got = apply_template(OXIDATION_SMARTS, "c1ccccc1C=O")
    assert got["status"] == "no_outcome"
    assert got["precursor_sets"] == []
    assert got["unreadable_outcomes"] == []


def test_a_product_that_is_not_a_substance_never_reaches_the_toolkit():
    got = apply_template(OXIDATION_SMARTS, "not a molecule")
    assert got["status"] == "error"
    assert got["reason"] == "uninterpretable"


def test_precursors_come_back_as_identities_not_as_the_spelling_rdchiral_chose():
    """The same product written two ways proposes the same precursor set."""
    first = apply_template(OXIDATION_SMARTS, "CCC=O")
    second = apply_template(OXIDATION_SMARTS, "O=CCC")
    assert first["precursor_sets"] == second["precursor_sets"]


def test_a_retro_template_naming_an_atom_its_reactant_pattern_omits_cannot_replay():
    """Recorded limitation of the pinned rdchiral, not a statement about chemistry.

    Extraction succeeds and replay raises a bare lookup error on the orphaned
    map number. The failure stays an error status: a template that cannot be
    replayed is not a template that proposed nothing, and treating it as one
    would turn a tool failure into chemical evidence.
    """
    extracted = extract_template(ESTERIFICATION)
    assert extracted["status"] == "extracted"
    smarts = extracted["template"]["reaction_smarts"]
    left, right = smarts.split(">>")
    orphaned = {
        t for t in "123456" if f":{t}]" in right and f":{t}]" not in left
    }
    assert orphaned == {"4"}

    got = apply_template(smarts, "CC(=O)OC")
    assert got["status"] == "error"
    assert got["reason"] == "KeyError: 4"


def test_a_toolkit_failure_is_named_so_it_cannot_read_as_chemistry():
    """str() on that lookup error is the bare string "4"."""
    smarts = extract_template(ESTERIFICATION)["template"]["reaction_smarts"]
    got = apply_template(smarts, "CC(=O)OC")
    assert got["reason"] != "4"
    assert got["reason"].startswith("KeyError")


def test_an_unparseable_template_is_an_error_and_not_a_silent_no_outcome():
    got = apply_template("this is not smarts", "CCC=O")
    assert got["status"] == "error"
    assert got["precursor_sets"] == []


def test_every_answer_carries_the_settings_it_was_produced_under():
    for got in (
        apply_template(OXIDATION_SMARTS, "CCC=O"),
        apply_template(OXIDATION_SMARTS, "c1ccccc1C=O"),
        apply_template("this is not smarts", "CCC=O"),
    ):
        assert got["settings"] == TEMPLATE_SETTINGS


def test_enantiomers_are_not_combined():
    """identity-v1 calls them different substances, so the template must not pair them."""
    assert TEMPLATE_SETTINGS["combine_enantiomers"] is False


def test_map_numbers_are_not_kept_in_what_comes_back():
    assert TEMPLATE_SETTINGS["keep_mapnums"] is False
    got = apply_template(OXIDATION_SMARTS, "CCC=O")
    assert all(":" not in p for pset in got["precursor_sets"] for p in pset)


def test_the_settings_digest_moves_when_the_settings_do():
    from valence.verdict import digest

    assert TEMPLATE_SETTINGS_DIGEST == digest(TEMPLATE_SETTINGS)
    assert TEMPLATE_SETTINGS_DIGEST != digest({**TEMPLATE_SETTINGS, "keep_mapnums": True})


@pytest.mark.parametrize(
    "product, expected",
    [
        ("CCC=O", [("CCCO",)]),
        ("CCCC=O", [("CCCCO",)]),
        ("CC(C)CC=O", [("CC(C)CCO",)]),
    ],
)
def test_the_alcohol_each_aldehyde_came_from(product, expected):
    assert apply_template(OXIDATION_SMARTS, product)["precursor_sets"] == expected


def test_a_stereocentre_in_the_product_survives_into_the_precursor():
    """The template touches neither centre, so dropping stereo would be invention."""
    got = apply_template(OXIDATION_SMARTS, "C[C@H](Cl)CC=O")
    assert got["status"] == "applied"
    assert got["precursor_sets"] == [("C[C@H](Cl)CCO",)]
    flipped = apply_template(OXIDATION_SMARTS, "C[C@@H](Cl)CC=O")
    assert flipped["precursor_sets"] == [("C[C@@H](Cl)CCO",)]
    assert flipped["precursor_sets"] != got["precursor_sets"]


def test_a_set_the_template_reached_twice_is_reported_twice(monkeypatch):
    """How many ways the pattern matched is an observation, not noise.

    The pinned rdchiral collapses symmetric matches itself, so the multiset is
    injected here: what is under test is that this module does not collapse it
    a second time, which would hide a template that matched two ways.
    """
    from valence.l2_reactivity import templates

    monkeypatch.setattr(
        templates, "rdchiralRunText", lambda *a, **kw: ["CCCO", "CC.O", "CCCO"]
    )
    got = templates.apply_template(OXIDATION_SMARTS, "CCC=O")
    assert got["status"] == "applied"
    assert got["proposals"] == [("CCCO",), ("CC", "O"), ("CCCO",)]
    assert got["precursor_sets"] == [("CC", "O"), ("CCCO",)]


def test_the_two_views_of_the_outcomes_always_agree(monkeypatch):
    from valence.l2_reactivity import templates

    monkeypatch.setattr(
        templates, "rdchiralRunText", lambda *a, **kw: ["CCCO", "CC.O", "CCCO"]
    )
    got = templates.apply_template(OXIDATION_SMARTS, "CCC=O")
    assert set(got["proposals"]) == set(got["precursor_sets"])
    assert len(got["proposals"]) >= len(got["precursor_sets"])


def test_an_outcome_that_is_not_a_substance_is_reported_not_dropped(monkeypatch):
    """Silently dropping it would make an unusable outcome look like no outcome."""
    from valence.l2_reactivity import templates

    monkeypatch.setattr(
        templates, "rdchiralRunText", lambda *a, **kw: ["CCCO", "not a molecule"]
    )
    got = templates.apply_template(OXIDATION_SMARTS, "CCC=O")
    assert got["proposals"] == [("CCCO",)]
    assert got["unreadable_outcomes"] == [
        {"outcome": "not a molecule", "reason": "uninterpretable"}
    ]
