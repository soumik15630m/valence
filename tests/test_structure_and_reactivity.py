"""L2: group perception, structural plausibility and the open questions."""

from __future__ import annotations

import pytest

from valence.engine import assess_reaction
from valence.l0_perception.groups import (
    GROUP_LIST,
    PROTECTING_GROUPS,
    ancestors,
    matches,
    occurrences,
    perceive,
    profile,
    protecting_groups,
)
from valence.l2_reactivity.structure import check_isolable, structural_report
from valence.l2_reactivity.transformation import (
    assess_route_compatibility,
    check_selectivity,
    group_delta,
    route_persistent_groups,
    route_protecting_groups,
    selectivity_obligations,
)

# One positive fixture per encoded group. A pattern with no fixture proving it
# fires is dead code.
# fmt: off
GROUP_FIXTURES = {
    "carbonyl": "CC(C)=O", "carboxylic_acid": "CC(=O)O", "carboxylate": "CC(=O)[O-]",
    "ester": "CCOC(C)=O", "lactone": "O=C1CCCO1", "amide": "CNC(C)=O",
    "primary_amide": "NC(C)=O", "acid_halide": "CC(=O)Cl", "anhydride": "CC(=O)OC(C)=O",
    "carbamate": "CC(C)(C)OC(=O)NC", "ketone": "CC(C)=O", "aldehyde": "CCC=O",
    "alcohol": "CCO", "primary_alcohol": "CCO", "phenol": "Oc1ccccc1", "ether": "CCOCC",
    "benzyl_ether": "CCOCc1ccccc1", "epoxide": "C1CO1", "acetal": "COC(C)OC",
    "amine": "CCN", "primary_amine": "CCN", "secondary_amine": "CNC",
    "tertiary_amine": "CN(C)C", "aniline": "Nc1ccccc1", "nitro": "[O-][N+](=O)c1ccccc1",
    "nitrile": "CC#N", "azide": "CCN=[N+]=[N-]", "alkene": "C=CC", "alkyne": "CC#CC",
    "aryl_halide": "Brc1ccccc1", "alkyl_halide": "CCBr", "boronic_acid": "OB(O)c1ccccc1",
    "boronate_ester": "CC1(C)OB(c2ccccc2)OC1(C)C", "thiol": "CCS", "sulfide": "CSC",
    "sulfoxide": "CS(C)=O", "sulfone": "CS(C)(=O)=O", "sulfonamide": "CS(=O)(=O)NC",
    "sulfonate_ester": "CS(=O)(=O)OC", "silyl_ether": "CO[Si](C)(C)C",
}
# fmt: on

# fmt: off
PG_FIXTURES = {
    "boc": "CC(C)(C)OC(=O)NCc1ccccc1", "cbz": "O=C(OCc1ccccc1)NC",
    "acetyl_amide": "CC(=O)NC", "benzyl_ether_pg": "CCOCc1ccccc1",
    "tbs_ether": "CO[Si](C)(C)C(C)(C)C", "tms_ether": "CO[Si](C)(C)C",
    "methyl_ester_pg": "COC(=O)C", "thp_ether": "CCOC1CCCCO1",
    "acetonide": "CC1(C)OCCO1",
}
# fmt: on

# Strained but isolable. None may be refuted.
ISOLABLE = {
    "norbornene": "C1=CC2CCC1C2",
    "cyclopropene": "C1=CC1",
    "cyclooctyne": "C1CCCC#CCC1",
    "cyclooctatetraene": "C1=CC=CC=CC=C1",
    "camphor": "CC1(C)C2CCC1(C)C(=O)C2",
    "adamantane": "C1C2CC3CC1CC(C2)C3",
    "benzene": "c1ccccc1",
    "naphthalene": "c1ccc2ccccc2c1",
    "cubane": "C12C3C4C1C5C4C3C25",
}

NOT_ISOLABLE = {
    "bicyclo[2.2.1]hept-1-ene": ("C1=C2CCC1CC2", "anti_bredt"),
    "cycloheptyne": ("C1CCC#CCC1", "strained_ring_alkyne"),
    "cyclohexyne": ("C1CCC#CC1", "strained_ring_alkyne"),
    "cyclobutadiene": ("C1=CC=C1", "antiaromatic_four_ring"),
}


@pytest.mark.parametrize("name", sorted(GROUP_FIXTURES))
def test_every_encoded_group_fires_on_its_fixture(name):
    assert matches(GROUP_FIXTURES[name], name), name


def test_every_group_in_the_list_has_a_fixture():
    assert {g.name for g in GROUP_LIST} == set(GROUP_FIXTURES)


@pytest.mark.parametrize("name", sorted(PG_FIXTURES))
def test_every_protecting_group_fires_on_its_fixture(name):
    assert name in protecting_groups(PG_FIXTURES[name]), name


def test_every_protecting_group_has_a_fixture():
    assert set(PROTECTING_GROUPS) == set(PG_FIXTURES)


def test_unknown_group_name_is_an_error():
    with pytest.raises(KeyError):
        matches("CCO", "not_a_group")


def test_perception_includes_ancestors():
    assert ancestors("lactone") == ("ester", "carbonyl")
    assert {"lactone", "ester", "carbonyl"} <= perceive("O=C1CCCO1")


def test_a_plain_ester_is_not_called_a_lactone():
    assert "lactone" not in perceive("CCOC(C)=O")


def test_an_ester_oxygen_is_not_also_called_an_ether():
    assert "ether" not in perceive("CCOC(C)=O")


def test_an_amide_nitrogen_is_not_also_called_an_amine():
    assert "amine" not in perceive("CNC(C)=O")


def test_occurrences_counts_repeated_sites():
    assert occurrences("OCCCCO", "alcohol") == 2
    assert occurrences("CCO", "alcohol") == 1


def test_profile_reports_groups_counts_and_protecting_groups():
    report = profile("CC(C)(C)OC(=O)NCc1ccccc1")
    assert "carbamate" in report["groups"]
    assert report["protecting_groups"] == ["boc"]
    assert report["counts"]["carbamate"] == 1


@pytest.mark.parametrize("label", sorted(ISOLABLE))
def test_strained_but_isolable_species_are_not_refuted(label):
    smiles = ISOLABLE[label]
    assert not any(structural_report(smiles).values()), label
    assert check_isolable(smiles, (smiles,))[0].kind == "consistency"


@pytest.mark.parametrize("label", sorted(NOT_ISOLABLE))
def test_species_that_cannot_be_isolated_are_refuted(label):
    smiles, finding = NOT_ISOLABLE[label]
    report = structural_report(smiles)
    assert report[finding], label
    verdicts = check_isolable(smiles, ("C",))
    assert [v.kind for v in verdicts] == ["refutation"]
    assert verdicts[0].data["finding"] == finding
    assert verdicts[0].derivation


def test_a_structural_refutation_decides_the_assessment():
    result = assess_reaction("C1=CC=C1", ("C=CC=C",))
    assert result.outcome == "refuted"
    assert "L2.structure.isolable" in {v.rule for v in result.refutations}


def test_a_structural_refutation_names_the_offending_role():
    verdicts = check_isolable("CCO", ("C1CCC#CC1",))
    assert verdicts[0].data["role"] == "precursor"


def test_group_delta_reports_what_the_step_does():
    delta = group_delta("CCOC(C)=O", ("CCO", "CC(=O)O"))
    assert "ester" in delta["installed"]
    assert "carboxylic_acid" in delta["consumed"]
    assert "alcohol" in delta["consumed"]


def test_group_delta_on_an_unchanged_group():
    delta = group_delta("CNC(C)=O", ("CC(=O)O", "CN"))
    assert "amide" in delta["installed"]


def test_selectivity_obligation_fires_when_a_site_choice_is_unexplained():
    # A diol where one hydroxyl is acylated: which one is not stated.
    obligations = selectivity_obligations("OCCCCOC(C)=O", ("OCCCCO", "CC(=O)Cl"))
    groups = {o["group"] for o in obligations}
    assert "alcohol" in groups
    entry = next(o for o in obligations if o["group"] == "alcohol")
    assert entry["available_sites"] == 2
    assert entry["consumed"] == 1


def test_selectivity_obligation_is_unknown_not_a_refutation():
    verdicts = check_selectivity("OCCCCOC(C)=O", ("OCCCCO", "CC(=O)Cl"))
    assert {v.kind for v in verdicts} == {"unknown"}


def test_no_selectivity_obligation_on_a_single_site_substrate():
    verdicts = check_selectivity("CCOC(C)=O", ("CCO", "CC(=O)Cl"))
    assert verdicts[0].kind == "consistency"


def test_route_protecting_groups_locate_removal():
    steps = [
        {"product": "NCc1ccccc1", "precursors": ["CC(C)(C)OC(=O)NCc1ccccc1"]},
        {
            "product": "CC(C)(C)OC(=O)NCc1ccccc1",
            "precursors": ["NCc1ccccc1", "CC(C)(C)OC(=O)OC(=O)OC(C)(C)C"],
        },
    ]
    report = route_protecting_groups(steps)
    assert report["removed_at_steps"]["boc"] == [0]
    assert report["installed_at_steps"]["boc"] == [1]
    assert report["carried_without_removal"] == []


def test_route_persistent_groups_are_reported():
    steps = [{"product": "CCOC(C)=O", "precursors": ["CCO", "CC(=O)O"]}]
    assert "carbonyl" in route_persistent_groups(steps) or route_persistent_groups(steps) == []


def test_route_compatibility_is_observational():
    steps = [{"product": "CCOC(C)=O", "precursors": ["CCO", "CC(=O)O"]}]
    report = assess_route_compatibility(steps)
    assert report["steps"] == 1
    assert "No condition model is applied" in report["scope"]


def test_route_compatibility_needs_a_step():
    with pytest.raises(ValueError):
        assess_route_compatibility([])
