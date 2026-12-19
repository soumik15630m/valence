"""L1 conservation.

Two obligations tested together: a falsifier must fire on chemistry that cannot
happen, and it must stay silent on chemistry that does. A rule satisfying only
the first would refute the corpus, which is the failure mode that matters.
"""

from __future__ import annotations

import pytest

from valence.engine import assess_reaction
from valence.l0_perception.species import ChemistryError
from valence.l1_conservation.balance import (
    carbon_oxidation_total,
    charge_balance,
    check_closure,
    check_deficit,
    check_mapped_provenance,
    check_redox,
    closure,
    deficit,
    electron_balance,
    map_validity,
    mapped_provenance,
    oxidation_states,
    skeleton_elements,
)

# Reported chemistry. None of these may be refuted.
REAL = {
    "esterification": ("CCOC(C)=O", ("CCO", "CC(=O)O")),
    "amide coupling": ("CNC(C)=O", ("CC(=O)O", "CN")),
    "suzuki coupling": ("Cc1ccccc1-c1ccccc1", ("Cc1ccccc1Br", "OB(O)c1ccccc1")),
    "boc deprotection": ("NCc1ccccc1", ("CC(C)(C)OC(=O)NCc1ccccc1",)),
    "hydrogenolysis of biphenyl": ("c1ccccc1", ("c1ccccc1-c1ccccc1",)),
    "ketone reduction": ("CC(O)c1ccccc1", ("CC(=O)c1ccccc1",)),
    "ester hydrolysis": ("OC(=O)CCC(=O)O", ("CCOC(=O)CCC(=O)OCC",)),
    "dimerisation": ("c1ccccc1-c1ccccc1", ("c1ccccc1",)),
    "buchwald amination": ("CNc1ccccc1", ("Brc1ccccc1", "CN")),
    "nitrile reduction": ("NCc1ccccc1", ("N#Cc1ccccc1",)),
}

# The product needs an element nothing supplies. Refutable without stoichiometry.
UNSOURCED = {
    "nitrogen from nowhere": ("c1ccncc1", ("c1ccccc1",)),
    "sulfur from nowhere": ("c1ccsc1", ("C=CC=C",)),
    "fluorine from nowhere": ("Fc1ccccc1", ("c1ccccc1",)),
    "phosphorus from nowhere": ("CP(C)C", ("C",)),
    "carbon-13 label from nowhere": ("[13CH4]", ("C",)),
}


@pytest.mark.parametrize("label", sorted(REAL))
def test_reported_chemistry_is_not_refuted(label):
    product, precursors = REAL[label]
    assert deficit(product, precursors)["status"] == "sourced"
    assert assess_reaction(product, precursors).outcome != "refuted"


@pytest.mark.parametrize("label", sorted(UNSOURCED))
def test_an_unsourced_enforced_element_is_refuted(label):
    product, precursors = UNSOURCED[label]
    assert deficit(product, precursors)["status"] == "unsourced"
    result = assess_reaction(product, precursors)
    assert result.outcome == "refuted"
    assert [v.rule for v in result.refutations] == ["L1.balance.deficit"]


def test_a_deficit_refutation_names_the_element_and_its_derivation():
    verdict = check_deficit("Fc1ccccc1", ("c1ccccc1",))[0]
    assert verdict.kind == "refutation"
    assert verdict.data["unsourced"] == ["F"]
    assert "F" in verdict.claim
    assert len(verdict.derivation) == 4


def test_an_isotope_label_needs_a_labelled_source():
    assert deficit("[13CH4]", ("C",))["status"] == "unsourced"
    assert deficit("[13CH4]", ("[13CH4]",))["status"] == "sourced"


def test_hydrogen_is_omittable_so_a_reduction_survives():
    assert "H" not in skeleton_elements("CC(O)c1ccccc1", ("CC(=O)c1ccccc1",))
    assert deficit("CC(O)c1ccccc1", ("CC(=O)c1ccccc1",))["status"] == "sourced"


def test_halide_is_omittable_so_a_substitution_survives():
    assert deficit("CCOc1ccccc1", ("CCBr", "Oc1ccccc1"))["status"] == "sourced"


def test_deuterium_is_not_refuted_because_heavy_water_is_routinely_unlisted():
    assert deficit("[2H]c1ccccc1", ("c1ccccc1",))["status"] == "sourced"


def test_fluorine_is_enforced_because_its_source_is_always_listed():
    assert "F" in skeleton_elements("Fc1ccccc1", ("c1ccccc1",))


def test_deficit_requires_a_precursor():
    with pytest.raises(ChemistryError):
        deficit("CCO", ())


def test_counting_cannot_refute_an_invented_carbon():
    """The limitation that shapes this layer.

    Toluene from benzene alone is impossible, but benzene does supply carbon, so
    the count-level rule cannot refute it. A closed balance would refute it and
    would also refute Boc deprotection, where carbon genuinely leaves in an
    unlisted by-product. Catching this needs an atom map, not arithmetic.
    """
    assert deficit("Cc1ccccc1", ("c1ccccc1",))["status"] == "sourced"
    assert assess_reaction("Cc1ccccc1", ("c1ccccc1",)).outcome != "refuted"
    # The closure observation still flags it, without refuting.
    assert closure("Cc1ccccc1", ("c1ccccc1",))["status"] == "open"


def test_the_atom_map_rule_catches_what_counting_cannot():
    mapped = "[cH:1]1[cH:2][cH:3][cH:4][cH:5][cH:6]1>>[CH3:7][c:1]1[cH:2][cH:3][cH:4][cH:5][cH:6]1"
    result = assess_reaction("Cc1ccccc1", ("c1ccccc1",), mapped_reaction=mapped)
    assert result.outcome == "refuted"
    assert [v.rule for v in result.refutations] == ["L1.provenance.atom_map"]


def test_closure_is_open_when_a_byproduct_carries_skeleton_away():
    result = closure("NCc1ccccc1", ("CC(C)(C)OC(=O)NCc1ccccc1",))
    assert result["status"] == "open"
    assert result["surplus_at_unit_coefficients"]["C"] == 5


def test_closure_is_closed_for_a_balanced_dimerisation():
    result = closure("c1ccccc1-c1ccccc1", ("c1ccccc1",))
    assert result["status"] == "closed"
    assert result["coefficients"]["c1ccccc1"] == 2


def test_closure_never_refutes():
    verdicts = check_closure("NCc1ccccc1", ("CC(C)(C)OC(=O)NCc1ccccc1",))
    assert [v.kind for v in verdicts] == ["estimate"]
    assert "unlisted by-product" in verdicts[0].claim


def test_closure_is_unknown_with_no_enforced_element():
    result = closure("O", ("O",))
    assert result["status"] == "unknown"
    assert result["reason"] == "no_skeleton_element_outside_the_omittable_set"


def test_oxidation_states_follow_the_electronegativity_convention():
    assert sorted(oxidation_states("C").values()) == [-4, 1, 1, 1, 1]
    assert sorted(oxidation_states("O=C=O").values()) == [-2, -2, 4]


def test_total_oxidation_state_is_identically_zero_so_carbon_is_summed_instead():
    for smiles in ("CC(=O)c1ccccc1", "CC(O)c1ccccc1", "CCO"):
        assert sum(oxidation_states(smiles).values()) == 0
    assert carbon_oxidation_total("CC(=O)c1ccccc1") != carbon_oxidation_total("CC(O)c1ccccc1")


def test_a_reduction_shows_a_negative_carbon_oxidation_change():
    result = electron_balance("CC(O)c1ccccc1", ("CC(=O)c1ccccc1",))
    assert result["net_change"] == -2


def test_an_oxidation_shows_a_positive_carbon_oxidation_change():
    result = electron_balance("CC(=O)c1ccccc1", ("CC(O)c1ccccc1",))
    assert result["net_change"] == 2


def test_redox_is_an_observation_and_never_refutes():
    verdicts = check_redox("CC(O)c1ccccc1", ("CC(=O)c1ccccc1",))
    assert [v.kind for v in verdicts] == ["estimate"]
    assert "no listed reductant" in verdicts[0].claim


def test_redox_reports_an_error_for_an_element_without_a_pinned_value():
    assert check_redox("[U]", ("[U]",))[0].kind == "error"


def test_charge_change_is_recorded():
    assert charge_balance("CC(=O)[O-]", ("CC(=O)O",))["net_change"] == -1
    assert charge_balance("CCO", ("CCO",))["net_change"] == 0


def test_complete_map_with_an_unsourced_product_atom_is_refuted():
    mapped = "[CH4:1].[CH4:2]>>[CH3:1][CH2:2][CH3:3]"
    assert mapped_provenance(mapped)["status"] == "unsourced"
    verdict = check_mapped_provenance("CCC", ("C", "C"), mapped_reaction=mapped)[0]
    assert verdict.kind == "refutation"
    assert verdict.data["unsourced_product_maps"] == [3]


def test_complete_and_sourced_map_is_consistent():
    mapped = "[CH4:1].[CH4:2]>>[CH3:1][CH3:2]"
    assert mapped_provenance(mapped)["status"] == "complete"
    assert check_mapped_provenance("CC", ("C", "C"), mapped_reaction=mapped)[0].kind == (
        "consistency"
    )


def test_an_unmapped_product_atom_yields_no_finding():
    mapped = "[CH4:1].[CH4:2]>>[CH3:1]C"
    assert mapped_provenance(mapped)["status"] == "incomplete"
    assert check_mapped_provenance("CC", ("C", "C"), mapped_reaction=mapped)[0].kind == "unknown"


def test_duplicate_product_map_numbers_are_not_a_refutation():
    mapped = "[CH4:1].[CH4:2]>>[CH3:1][CH3:1]"
    result = mapped_provenance(mapped)
    assert result["status"] == "invalid"
    assert result["duplicates"] == [1]
    assert check_mapped_provenance("CC", ("C",), mapped_reaction=mapped)[0].kind == "unknown"


def test_no_map_supplied_yields_no_finding():
    assert check_mapped_provenance("CC", ("C",))[0].kind == "unknown"


def test_a_malformed_map_does_not_crash_the_rule():
    assert check_mapped_provenance("CC", ("C",), mapped_reaction="not a reaction")[0].kind == (
        "unknown"
    )


MAPPED_ESTERIFICATION = "[CH3:1][C:2](=[O:3])[OH:4].[CH3:5][OH:6]>>[CH3:1][C:2](=[O:3])[O:6][CH3:5]"


def test_a_complete_map_is_valid():
    assert map_validity(MAPPED_ESTERIFICATION)["status"] == "valid"


def test_a_map_that_labels_one_product_atom_twice_is_invalid():
    broken = "[CH3:1][OH:2]>>[CH3:1][O:1][CH3:1]"
    answer = map_validity(broken)
    assert answer["status"] == "invalid"
    assert answer["reason"] == "duplicate_product_map_numbers"
    assert answer["duplicates"] == [1]


def test_a_map_that_labels_one_reactant_atom_twice_is_invalid():
    broken = "[CH3:1][CH2:1][OH:2]>>[CH3:3][CH:4]=[O:2]"
    answer = map_validity(broken)
    assert answer["status"] == "invalid"
    assert answer["reason"] == "duplicate_reactant_map_numbers"
    assert answer["duplicates"] == [1]


def test_a_map_whose_atom_changes_element_across_the_arrow_is_invalid():
    """One number names one atom, so carbon cannot become nitrogen under it."""
    broken = "[CH3:1][CH2:2][OH:3]>>[CH3:1][NH:2][OH:3]"
    answer = map_validity(broken)
    assert answer["status"] == "invalid"
    assert answer["reason"] == "mapped_element_or_isotope_changes_across_the_arrow"
    assert answer["transmuted"] == [2]


def test_a_map_whose_atom_changes_isotope_across_the_arrow_is_invalid():
    broken = "[13CH3:1][OH:2]>>[CH3:1][OH:2]"
    answer = map_validity(broken)
    assert answer["status"] == "invalid"
    assert answer["reason"] == "mapped_element_or_isotope_changes_across_the_arrow"


def test_an_unlabelled_product_atom_leaves_the_map_incomplete():
    partial = "[CH3:1][OH:2]>>[CH3:1][O:2]C"
    answer = map_validity(partial)
    assert answer["status"] == "incomplete"
    assert answer["reason"] == "unmapped_product_atoms"


def test_a_broken_map_never_reaches_provenance():
    """A map that proves nothing must not be allowed to refute a reaction."""
    broken = "[CH3:1][CH2:2][OH:3]>>[CH3:1][NH:2][OH:3]"
    finding = check_mapped_provenance("CNO", ("CCO",), mapped_reaction=broken)[0]
    assert finding.kind == "unknown"
    assert mapped_provenance(broken) == map_validity(broken)


def test_a_valid_map_still_reports_what_it_shows():
    answer = mapped_provenance(MAPPED_ESTERIFICATION)
    assert answer["status"] == "complete"
    assert answer["unsourced_product_maps"] == []


def test_map_validity_refuses_a_reaction_without_an_arrow():
    with pytest.raises(ChemistryError, match="'>>'"):
        map_validity("CCO")


def test_an_unsourced_isotope_label_of_an_enforced_element_is_a_finding():
    """Carbon's source is always listed, so a 13C label with no source is unsound."""
    assert deficit("[13CH3]O", ("CO",))["unsourced"] == ["13C"]
    assert deficit("[18OH]CC", ("OCC",))["status"] == "sourced"


def test_a_supplied_isotope_label_is_not_a_finding():
    assert deficit("[2H]C", ("C", "[2H]O"))["status"] == "sourced"
    assert deficit("[13CH3]O", ("[13CH3]O",))["status"] == "sourced"


def test_natural_hydrogen_and_oxygen_stay_omittable():
    """Demanding a listed source for these would refute ordinary chemistry."""
    assert deficit("CCO", ("CC",))["status"] == "sourced"
    assert "H" not in deficit("CCO", ("CC",))["enforced_elements"]
    assert "O" not in deficit("CCO", ("CC",))["enforced_elements"]
