"""Does the bond the step forms join an atom that attacks to one attacked.

The expectations are chemical. Each consistency below is a named reaction whose
polarity is not in dispute - a phenol displacing bromide, an amine acylated by an
acid chloride, an active methylene adding to a ketone - and the atom said to be
attacked is the one a mechanism arrow points at. Nothing here was derived by
running the code and recording what came out.

The Diels-Alder is the important case. Both partners are perceived as
nucleophiles and neither as an electrophile, so the rule finds no complementary
pair for a bond that certainly forms. The required answer is `unknown`. A
version of this rule that refuted there would be refuting Diels and Alder, and
the measurement in `docs/reactivity-scope.md` is what says how often that
happens.
"""

from __future__ import annotations

import pytest

from valence import assess_reaction
from valence.l0_perception.roles import ROLE_TABLE_DIGEST, ROLE_TABLE_VERSION
from valence.l0_perception.species import ChemistryError
from valence.l2_reactivity.polarity import check_polar_pair, formed_bonds, polar_pairing
from valence.ruleset import RULES

WILLIAMSON = (
    "[OH:1][c:2]1[cH:3][cH:4][cH:5][cH:6][cH:7]1.[CH3:8][CH2:9][Br:10]"
    ">>[CH3:8][CH2:9][O:1][c:2]1[cH:3][cH:4][cH:5][cH:6][cH:7]1"
)
WILLIAMSON_STEP = ("CCOc1ccccc1", ("Oc1ccccc1", "CCBr"))

ACYLATION = (
    "[CH3:1][C:2](=[O:3])[Cl:4].[CH3:5][NH2:6]>>[CH3:1][C:2](=[O:3])[NH:6][CH3:5]"
)
ACYLATION_STEP = ("CNC(C)=O", ("CC(=O)Cl", "CN"))

KNOEVENAGEL = (
    "[CH3:1][C:2](=[O:3])[CH3:4].[N:5]#[C:6][CH2:7][C:8]#[N:9]"
    ">>[CH3:1][C:2]([CH3:4])=[C:7]([C:6]#[N:5])[C:8]#[N:9]"
)
KNOEVENAGEL_STEP = ("CC(C)=C(C#N)C#N", ("CC(=O)C", "N#CCC#N"))

DIELS_ALDER = (
    "[CH2:1]=[CH:2][CH:3]=[CH2:4].[CH2:5]=[CH2:6]"
    ">>[CH2:1]1[CH:2]=[CH:3][CH2:4][CH2:5][CH2:6]1"
)
DIELS_ALDER_STEP = ("C1=CCCCC1", ("C=CC=C", "C=C"))

CYCLISATION = (
    "[OH:1][CH2:2][CH2:3][CH2:4][CH2:5][Br:6]>>[O:1]1[CH2:2][CH2:3][CH2:4][CH2:5]1"
)
CYCLISATION_STEP = ("C1CCOC1", ("OCCCCBr",))

# Each case names the attacked and the attacking element, which is the claim.
COMPLEMENTARY = {
    "a phenol displaces bromide": (WILLIAMSON_STEP, WILLIAMSON, "alkyl_halide_carbon"),
    "an amine is acylated by an acid chloride": (
        ACYLATION_STEP,
        ACYLATION,
        "acyl_halide_carbon",
    ),
    "an active methylene adds to a ketone": (
        KNOEVENAGEL_STEP,
        KNOEVENAGEL,
        "carbonyl_carbon",
    ),
}


def verdicts_for(step, mapped_reaction):
    product, precursors = step
    return check_polar_pair(product, precursors, mapped_reaction=mapped_reaction)


@pytest.mark.parametrize("name", sorted(COMPLEMENTARY))
def test_a_polar_step_reports_the_pair_it_joined(name):
    step, mapped, attacked_site = COMPLEMENTARY[name]
    [verdict] = verdicts_for(step, mapped)
    assert verdict.kind == "consistency", name
    assert attacked_site in verdict.data["complementary"][0]["attacked_sites"]
    assert verdict.derivation
    assert any("Attacking" in line for line in verdict.derivation)
    assert "do not establish that the step proceeds" in " ".join(verdict.derivation)


def test_a_consistency_is_not_a_claim_that_the_step_works():
    [verdict] = verdicts_for(WILLIAMSON_STEP, WILLIAMSON)
    assert "no conditions are supplied" in verdict.scope
    assessment = assess_reaction(*WILLIAMSON_STEP, mapped_reaction=WILLIAMSON)
    assert assessment.feasibility == "unresolved"


def test_the_pericyclic_case_is_unknown_and_never_a_refutation():
    """Butadiene and ethene form two bonds and the table perceives no
    electrophile in either partner. Refuting here would refute the Diels-Alder."""
    verdicts = verdicts_for(DIELS_ALDER_STEP, DIELS_ALDER)
    assert len(verdicts) == 2, "both new bonds are assessed"
    assert {v.kind for v in verdicts} == {"unknown"}
    assert all("no complementary perceived roles" in v.claim for v in verdicts)
    assert all(v.data["complementary"] == [] for v in verdicts)

    assessment = assess_reaction(*DIELS_ALDER_STEP, mapped_reaction=DIELS_ALDER)
    assert not assessment.refutations
    assert assessment.outcome != "refuted"


ALKANE_COUPLING = (
    "[CH3:1][CH2:2][CH2:3][CH3:4].[CH3:5][CH2:6][CH2:7][CH2:8][CH3:9]"
    ">>[CH3:1][CH2:2][CH2:3][CH2:4][CH2:5][CH2:6][CH2:7][CH2:8][CH3:9]"
)


def test_the_narrowest_candidate_for_a_refutation_is_still_unknown():
    """Butane and pentane claimed to couple: no atom in either carries any
    perceived role, which is the narrowest case a scoped refutation would have
    been built on. The answer is `unknown`, because an empty perception is an
    incomplete table failing to find a site and not a proof that none exists."""
    [verdict] = check_polar_pair(
        "CCCCCCCCC", ("CCCC", "CCCCC"), mapped_reaction=ALKANE_COUPLING
    )
    assert verdict.kind == "unknown"
    assert verdict.data["complementary"] == []
    assessment = assess_reaction(
        "CCCCCCCCC", ("CCCC", "CCCCC"), mapped_reaction=ALKANE_COUPLING
    )
    assert not assessment.refutations


def test_the_rule_cannot_refute():
    """Declared, so that a future edit adding a refutation fails here first."""
    assert "refutation" not in RULES.rule("L2.reactivity.polar_pair").emits
    for step, mapped, _site in COMPLEMENTARY.values():
        assert all(v.kind != "refutation" for v in verdicts_for(step, mapped))


def test_the_scope_names_the_families_the_table_does_not_encode():
    scope = RULES.rule("L2.reactivity.polar_pair").scope
    for family in ("radical", "pericyclic", "organometallic", "redox"):
        assert family in scope


def test_without_a_map_the_rule_decides_nothing():
    [verdict] = check_polar_pair(*WILLIAMSON_STEP)
    assert verdict.kind == "unknown"
    assert "No atom map was supplied" in verdict.claim
    assessment = assess_reaction(*WILLIAMSON_STEP)
    polar = [v for v in assessment.verdicts if v.rule == "L2.reactivity.polar_pair"]
    assert [v.kind for v in polar] == ["unknown"]


def test_a_map_for_a_different_product_is_refused():
    """An auxiliary input that silently describes another step would answer a
    question nobody asked, and the answer would read as being about this one."""
    [verdict] = check_polar_pair("CCO", ("Oc1ccccc1", "CCBr"), mapped_reaction=WILLIAMSON)
    assert verdict.kind == "unknown"
    assert "a different product" in verdict.claim


def test_an_incomplete_map_yields_no_finding():
    partial = WILLIAMSON.replace("[cH:7]1", "[cH]1")
    [verdict] = verdicts_for(WILLIAMSON_STEP, partial)
    assert verdict.kind == "unknown"
    assert "unmapped_product_atoms" in verdict.claim


def test_an_unreadable_map_yields_no_finding():
    [verdict] = verdicts_for(WILLIAMSON_STEP, "not a reaction")
    assert verdict.kind == "unknown"
    assert ">>" in verdict.claim
    with pytest.raises(ChemistryError):
        formed_bonds("no arrow here")


def test_an_intramolecular_closure_is_outside_the_scope():
    """One precursor closing on itself forms a bond, but not between two
    molecules, which is the only thing this rule claims to examine."""
    assert formed_bonds(CYCLISATION)["bonds"] == []
    [verdict] = verdicts_for(CYCLISATION_STEP, CYCLISATION)
    assert verdict.kind == "unknown"
    assert "two different precursors" in verdict.claim
    assert "intramolecular bond formation is outside this scope" in verdict.scope


def test_only_bonds_absent_from_the_reactants_count_as_formed():
    """The aromatic ring and the ethyl group survive the Williamson intact, so
    the one bond reported is the one the reaction made."""
    bonds = formed_bonds(WILLIAMSON)["bonds"]
    assert len(bonds) == 1
    [bond] = bonds
    assert {bond["left_map"], bond["right_map"]} == {1, 9}
    assert bond["left_precursor"] != bond["right_precursor"]


def test_both_directions_are_considered_before_reporting_no_pair():
    """Which end of the bond attacks is not assumed from the order the atoms are
    written in. This map spells the product oxygen first, so the attacked carbon
    is the second atom of the bond and only the reversed assignment finds it.
    The same step written the other way round is already covered above."""
    oxygen_first = (
        "[OH:1][c:2]1[cH:3][cH:4][cH:5][cH:6][cH:7]1.[CH3:8][CH2:9][Br:10]"
        ">>[O:1]([c:2]1[cH:3][cH:4][cH:5][cH:6][cH:7]1)[CH2:9][CH3:8]"
    )
    [bond] = formed_bonds(oxygen_first)["bonds"]
    assert bond["left_map"] == 1, "the oxygen is the first atom of the bond here"

    [verdict] = verdicts_for(WILLIAMSON_STEP, oxygen_first)
    assert verdict.kind == "consistency"
    direction = verdict.data["complementary"][0]
    assert "alkyl_halide_carbon" in direction["attacked_sites"]
    assert "hydroxyl_oxygen" in direction["attacking_sites"]

    [forward] = verdicts_for(WILLIAMSON_STEP, WILLIAMSON)
    assert forward.data["complementary"][0]["attacked_sites"] == direction["attacked_sites"]


def test_every_finding_records_the_role_table_it_rests_on():
    for verdict in verdicts_for(DIELS_ALDER_STEP, DIELS_ALDER):
        assert verdict.data["role_table"] == ROLE_TABLE_VERSION
        assert verdict.data["role_table_digest"] == ROLE_TABLE_DIGEST


def test_the_pairing_helper_reports_each_bond_once():
    result = polar_pairing(DIELS_ALDER)
    assert result["status"] == "read"
    assert len(result["bonds"]) == 2
    assert all("complementary" in bond for bond in result["bonds"])
