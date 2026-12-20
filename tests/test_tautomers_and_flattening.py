"""Tautomer relation, stereo flattening and mapped bond edits.

Three questions a consumer used to answer for itself, each with its own bounds
or its own notion of sameness. Every expectation below is ordinary structural
chemistry, established from the molecules and not from what the code returns.
"""

import pytest

from valence import (
    ChemistryError,
    bond_edits,
    identity,
    tautomer_relation,
    without_stereo,
)
from valence.l0_perception.species import CONVENTIONS

# Keto-enol: the proton sits on carbon or on oxygen, the skeleton is the same.
ACETONE = "CC(C)=O"
PROPEN_2_OL = "CC(O)=C"

# The classic amide-iminol pair of a heteroaromatic ring.
PYRIDONE = "O=c1cccc[nH]1"
HYDROXYPYRIDINE = "Oc1ccccn1"


def test_one_substance_is_exactly_itself():
    assert tautomer_relation(ACETONE, ACETONE) == "exact"


def test_two_spellings_of_one_substance_are_exact_not_merely_tautomers():
    """Canonicalisation settles this before any enumeration runs."""
    assert tautomer_relation("OCC", "CCO") == "exact"


def test_the_keto_and_enol_forms_of_acetone_share_a_tautomer():
    assert tautomer_relation(ACETONE, PROPEN_2_OL) == "shared_tautomer"


def test_pyridone_and_hydroxypyridine_share_a_tautomer():
    assert tautomer_relation(PYRIDONE, HYDROXYPYRIDINE) == "shared_tautomer"


def test_the_relation_does_not_depend_on_the_order_asked():
    for left, right in ((ACETONE, PROPEN_2_OL), (PYRIDONE, HYDROXYPYRIDINE)):
        assert tautomer_relation(left, right) == tautomer_relation(right, left)


@pytest.mark.parametrize(
    "left, right",
    [
        ("CCO", "CCCO"),  # different formula
        ("c1ccccc1", "Cc1ccccc1"),  # benzene and toluene
        ("CC(C)=O", "CCC=O"),  # acetone and propanal: isomers, not tautomers
        ("CCO", "CC=O"),  # differ by two hydrogens, an oxidation
    ],
)
def test_substances_that_are_not_tautomers_of_each_other(left, right):
    assert tautomer_relation(left, right) == "different_tautomer"


def test_a_specified_stereocentre_puts_the_question_outside_scope():
    """The enumerator is configured not to touch stereo, so it cannot answer.

    Reporting different_tautomer here would be a refutation the bounds do not
    support, so the honest answer is that the question was not asked.
    """
    assert tautomer_relation("C[C@H](O)CC(C)=O", ACETONE) == "outside_scope"


def test_an_isotope_label_puts_the_question_outside_scope():
    """Where a proton sits is the whole question, so a labelled one changes it."""
    assert tautomer_relation("[2H]OC(C)=C", ACETONE) == "outside_scope"


def test_the_bounds_are_pinned_and_not_a_caller_choice():
    """Two callers with two bounds would disagree about one pair of molecules."""
    assert CONVENTIONS["max_tautomers"] == 64
    assert CONVENTIONS["max_transforms"] == 128
    assert CONVENTIONS["remove_bond_stereo"] is False
    assert CONVENTIONS["remove_sp3_stereo"] is False


def test_an_uninterpretable_side_is_refused_rather_than_called_different():
    with pytest.raises(ChemistryError):
        tautomer_relation("not a molecule", ACETONE)


# --- flattening -------------------------------------------------------------


def test_flattening_drops_every_stereo_assignment():
    assert without_stereo("C[C@H](O)CC") == without_stereo("C[C@@H](O)CC")


def test_the_two_enantiomers_remain_different_substances():
    """Flattening names a question; it is never an identity."""
    assert identity("C[C@H](O)CC").smiles != identity("C[C@@H](O)CC").smiles


def test_flattening_drops_double_bond_geometry():
    assert without_stereo("C/C=C/C") == without_stereo(r"C/C=C\C")


def test_a_molecule_with_no_stereo_flattens_to_its_own_identity():
    assert without_stereo("CCO") == identity("CCO").smiles


def test_flattening_preserves_what_is_not_stereochemistry():
    """Charge, isotope and fragments are not stereo and must survive."""
    flat = without_stereo("[13CH3][C@H](O)C(=O)[O-].[Na+]")
    assert "13C" in flat
    assert "-]" in flat and "Na+" in flat
    assert "@" not in flat


def test_flattening_refuses_what_is_not_a_substance():
    with pytest.raises(ChemistryError):
        without_stereo("not a molecule")


# --- mapped bond edits ------------------------------------------------------

# Hydroxide displaces bromide at a primary carbon. One bond broken, one formed.
SUBSTITUTION = "[CH3:1][Br:2].[OH-:3]>>[CH3:1][OH:3]"


def test_the_bonds_a_substitution_makes_and_breaks():
    got = bond_edits(SUBSTITUTION)
    assert got["status"] == "observed"
    assert got["formed"] == [{"maps": [1, 3], "order": "SINGLE"}]
    assert got["broken"] == [{"maps": [1, 2], "order": "SINGLE"}]
    assert got["order_changed"] == []


def test_the_leaving_group_is_reported_as_absent_from_the_product():
    """Bromide leaves; its atom has no product counterpart and that must show."""
    assert bond_edits(SUBSTITUTION)["reactant_atoms_absent_from_product"] == [2]


def test_the_charge_change_on_the_attacking_oxygen():
    got = bond_edits(SUBSTITUTION)
    assert got["formal_charge_changes"] == [{"map": 3, "before": -1, "after": 0}]


def test_an_inconsistent_map_yields_its_validity_answer_unchanged():
    """A map that does not describe a reaction cannot describe an edit either."""
    got = bond_edits("[CH3:1][CH3:1]>>[CH3:1][CH3:1]")
    assert got["status"] == "invalid"
    assert "formed" not in got


def test_a_reaction_with_no_edits_reports_none():
    got = bond_edits("[CH3:1][CH2:2][OH:3]>>[CH3:1][CH2:2][OH:3]")
    assert got["status"] == "observed"
    assert got["formed"] == []
    assert got["broken"] == []


def test_bond_order_changes_are_separate_from_bonds_made_and_broken():
    """An alkene becoming an alkane keeps the bond and changes its order."""
    got = bond_edits("[CH2:1]=[CH2:2]>>[CH3:1][CH3:2]")
    assert got["status"] == "observed"
    assert got["formed"] == []
    assert got["broken"] == []
    assert got["order_changed"] == [
        {"maps": [1, 2], "before": "DOUBLE", "after": "SINGLE"}
    ]


def test_an_enumeration_that_cannot_finish_is_indeterminate_not_different(monkeypatch):
    """Bounds too tight to settle the question must not look like an answer.

    Reporting different_tautomer on an unfinished enumeration would be a
    refutation the search never earned. The bounds are squeezed here because
    the pinned ones complete on everything in this suite.
    """
    from rdkit.Chem.MolStandardize import rdMolStandardize

    from valence.l0_perception import species

    def tight():
        enumerator = rdMolStandardize.TautomerEnumerator()
        enumerator.SetMaxTautomers(1)
        enumerator.SetMaxTransforms(1)
        enumerator.SetRemoveBondStereo(False)
        enumerator.SetRemoveSp3Stereo(False)
        return enumerator

    monkeypatch.setattr(species, "_tautomer_enumerator", tight)
    assert species.tautomer_relation(ACETONE, PROPEN_2_OL) == "indeterminate"


def test_a_mapped_reaction_with_explicit_hydrogen_is_outside_scope():
    """Mixed explicit and implicit hydrogens give bond sets that do not compare.

    Hydrogenation written with dihydrogen is the case that reaches this: H2 has
    no heavy atom to hide its hydrogens behind, so they stay in the graph while
    the product's are implicit. Answering would compare two different pictures.
    """
    got = bond_edits("[H:1][H:2].[CH2:3]=[CH2:4]>>[H:1][CH2:3][CH2:4][H:2]")
    assert got["status"] == "outside_scope"
    assert got["reason"] == "explicit_hydrogen_in_a_mapped_reaction"
    assert "formed" not in got


def test_an_unmapped_reactant_atom_leaves_the_reading_incomplete():
    """Water here is unlabelled, so no bond of its can be placed either way.

    The product atoms are all mapped, so the map itself is valid; what is
    missing is the provenance needed to call the edit list complete.
    """
    got = bond_edits("[CH3:1][Br:2].[OH-:3].O>>[CH3:1][OH:3]")
    assert got["status"] == "incomplete"
    assert got["reason"] == "unmapped_reactant_atoms"
    assert "formed" not in got


def test_labelling_that_same_spectator_makes_the_reading_complete():
    """The guard is about missing labels, not about spectators being present."""
    got = bond_edits("[CH3:1][Br:2].[OH-:3].[OH2:4]>>[CH3:1][OH:3]")
    assert got["status"] == "observed"
    assert got["formed"] == [{"maps": [1, 3], "order": "SINGLE"}]
