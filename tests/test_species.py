"""L0: identity, composition and the reactive-state ensemble."""

from __future__ import annotations

import pytest
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

from valence.l0_perception.species import (
    CONVENTIONS,
    CONVENTIONS_DIGEST,
    IDENTITY_POLICY,
    IDENTITY_POLICY_DIGEST,
    ChemistryError,
    composition,
    elements,
    heavy_atoms,
    hill_formula,
    identity,
    species,
    stereo_relation,
)

FORMULA_CASES = [
    "CCO",
    "c1ccccc1",
    "CC(=O)[O-]",
    "C[NH3+]",
    "CC(C)(C)OC(=O)NCc1ccccc1",
    "CC(=O)O.Cl",
    "[13CH4]",
    "FC(F)(F)c1ccccc1",
    "O=S(=O)(N)c1ccccc1",
]


@pytest.mark.parametrize("smiles", FORMULA_CASES)
def test_formula_matches_an_independent_implementation(smiles):
    """Checked against RDKit rather than against our own composition code."""
    expected = rdMolDescriptors.CalcMolFormula(Chem.MolFromSmiles(smiles))
    assert identity(smiles).formula == expected


def test_hill_formula_orders_carbon_then_hydrogen_then_alphabetically():
    counts = composition("O=S(=O)(N)c1ccccc1")
    assert hill_formula(counts, 0) == "C6H7NO2S"


def test_hill_formula_renders_multiple_charges():
    assert hill_formula(composition("CCO"), 2).endswith("2+")
    assert hill_formula(composition("CCO"), -2).endswith("2-")


def test_identity_strips_atom_maps_but_keeps_everything_else():
    assert identity("[CH3:1][OH:2]").smiles == identity("CO").smiles
    assert identity("C[C@H](N)O").smiles != identity("C[C@@H](N)O").smiles
    assert identity("CC(=O)O.Cl").smiles != identity("CC(=O)O").smiles
    assert identity("[13CH4]").smiles != identity("C").smiles
    assert identity("CC(=O)[O-]").charge == -1


def test_a_salt_is_not_stripped():
    assert "." in identity("CC(=O)[O-].[Na+]").smiles


def test_composition_counts_hydrogen():
    counts = composition("CCO")
    assert counts[("C", 0)] == 2
    assert counts[("H", 0)] == 6
    assert counts[("O", 0)] == 1


def test_composition_separates_isotopes():
    counts = composition("[13CH4]")
    assert counts[("C", 13)] == 1
    assert counts[("C", 0)] == 0


def test_elements_and_heavy_atom_count():
    assert elements("CCO") == frozenset({"C", "H", "O"})
    assert heavy_atoms("CCO") == 3


def test_an_uninterpretable_input_is_an_error_not_a_guess():
    for bad in ("not_a_molecule", "C(C", "[Xx]"):
        with pytest.raises(ChemistryError):
            identity(bad)


def test_the_species_ensemble_exposes_the_reactive_tautomer():
    """The enol attacks; the canonical keto form does not."""
    ensemble = species("CC(=O)CC(=O)C")
    assert len(ensemble.tautomers) > 1
    assert any("C=C(O)" in state for state in ensemble.states())
    assert ensemble.smiles in ensemble.states()


def test_species_records_radical_electrons():
    assert species("CCO").radical_electrons == 0
    assert species("C[CH2]").radical_electrons == 1


def test_species_payload_is_serialisable_and_counts_states():
    payload = species("CC(=O)CC(=O)C").payload()
    assert payload["formula"] == "C5H8O2"
    assert payload["tautomer_count"] >= 1
    assert payload["charge"] == 0


def test_perception_conventions_are_pinned_and_hashed():
    assert CONVENTIONS["aromaticity"] == "rdkit"
    assert CONVENTIONS["version"] == "valence-perception-v1"
    assert len(CONVENTIONS_DIGEST) == 64


def test_identity_refuses_a_wildcard_atom():
    """A polymer attachment point is not a substance and has no identity."""
    with pytest.raises(ChemistryError, match="not substances"):
        identity("*CCO")


def test_identity_refuses_a_query_pattern_at_the_parser():
    """Query syntax beyond the wildcard never reaches the wildcard guard."""
    with pytest.raises(ChemistryError, match="Uninterpretable"):
        identity("[c,n]1ccccc1")


def test_a_bracketed_atomic_number_is_a_substance_not_a_query():
    """Brackets fix the hydrogen count, so this is a carbene and not propanol."""
    assert identity("[#6]CCO").smiles == "[C]CCO"
    assert identity("[#6]CCO").smiles != identity("CCCO").smiles


def test_identity_refuses_an_enhanced_stereo_group():
    """|o1:1| says "one of these epimers"; canonicalising it picks one silently."""
    with pytest.raises(ChemistryError, match="outside identity"):
        identity("C[C@H](N)C(=O)O |o1:1|")


def test_identity_refuses_any_cxsmiles_extension():
    with pytest.raises(ChemistryError, match="outside identity"):
        identity("CCO |$;;OH$|")


@pytest.mark.parametrize(
    "smiles",
    [
        "CCO",
        "C[C@H](N)C(=O)O",
        "O=C(O)[C@]1(O)C[C@@H](O)[C@@H](O)[C@H](O)C1",
        "CC(=O)O.Cl",
        "[13CH4]",
        "C[CH2]",
        "CC(=O)[O-].[Na+]",
        "F/C=C/F",
    ],
)
def test_a_canonical_identity_is_its_own_fixed_point(smiles):
    once = identity(smiles)
    assert identity(once.smiles).smiles == once.smiles


def test_identity_reports_whether_stereo_is_specified():
    assert identity("C[C@H](N)C(=O)O").specified_stereo
    assert not identity("C[C@H](N)C(=O)O").unspecified_stereo
    assert identity("CC(N)C(=O)O").unspecified_stereo
    assert not identity("CC(N)C(=O)O").specified_stereo
    assert not identity("CCO").specified_stereo
    assert not identity("CCO").unspecified_stereo


def test_identity_strips_map_numbers_but_keeps_everything_else():
    assert identity("[CH3:1][CH2:2][OH:3]").smiles == identity("CCO").smiles
    assert identity("[13CH3:1]O").smiles == identity("[13CH3]O").smiles
    assert identity("CC(=O)[O-]").charge == -1


def test_the_identity_policy_is_pinned_and_hashed():
    assert IDENTITY_POLICY["version"] == "valence-identity-v1"
    assert len(IDENTITY_POLICY_DIGEST) == 64
    assert IDENTITY_POLICY_DIGEST != CONVENTIONS_DIGEST


def test_the_same_substance_spelled_two_ways_is_exact():
    assert stereo_relation("OCC", "CCO") == "exact"
    assert stereo_relation("C[C@H](N)C(=O)O", "N[C@@H](C)C(=O)O") == "exact"


def test_opposite_specified_stereoisomers_are_different():
    assert stereo_relation("C[C@H](N)C(=O)O", "C[C@@H](N)C(=O)O") == "different"
    assert stereo_relation("F/C=C/F", "F/C=C\\F") == "different"


def test_a_different_skeleton_is_different_whatever_its_stereo():
    assert stereo_relation("CCO", "CCCO") == "different"
    assert stereo_relation("C[C@H](N)C(=O)O", "C[C@H](O)C(=O)O") == "different"


def test_an_unspecified_centre_is_compatible_not_equal():
    """Weaker than agreement: it must never be reported as a match."""
    assert stereo_relation("CC(N)C(=O)O", "C[C@H](N)C(=O)O") == "compatible_missing_stereo"
    assert stereo_relation("C[C@@H](N)C(=O)O", "CC(N)C(=O)O") == "compatible_missing_stereo"


def test_two_different_skeletons_are_different_even_when_unenumerable():
    """The skeleton decides first, so a clear difference is never downgraded."""
    left = "Br" + "C(Cl)" * 12 + "F"
    right = "Br" + "C(Cl)" * 12 + "CF"
    assert stereo_relation(left, right) == "different"


def test_too_many_unassigned_centres_are_not_guessed_at():
    """A limit of the procedure, reported as such rather than as a finding."""
    flat = "Br" + "C(Cl)" * 12 + "F"
    resolved = Chem.MolFromSmiles(flat)
    for atom in resolved.GetAtoms():
        if atom.GetSymbol() == "C" and atom.GetDegree() == 3:
            atom.SetChiralTag(Chem.ChiralType.CHI_TETRAHEDRAL_CW)
    relation = stereo_relation(flat, Chem.MolToSmiles(resolved))
    assert relation == "indeterminate"


def test_stereo_relation_refuses_what_identity_refuses():
    with pytest.raises(ChemistryError):
        stereo_relation("*CCO", "CCO")


#: Three fused-ring substances from the URSA building-block catalogue. On each
#: of them `Chem.FindPotentialStereo` reorders the stereo descriptors in place,
#: so a canonicalisation that reads the stereo flags off the live molecule
#: before emitting SMILES publishes a spelling plain RDKit never produces.
REORDERED_BY_STEREO_PERCEPTION = [
    "C1NC[C@H]2[C@H]3CC[C@H](CC3)[C@@H]12",
    "N[C@H]1[C@H]2c3ccccc3[C@H](c3ccccc32)[C@@H]1N",
    "O=C(O)[C@]1(O)C[C@@H](O)[C@@H](O)[C@H](O)C1",
]


@pytest.mark.parametrize("smiles", REORDERED_BY_STEREO_PERCEPTION)
def test_stereo_perception_never_moves_the_canonical_spelling(smiles):
    plain = Chem.MolToSmiles(Chem.MolFromSmiles(smiles))
    assert identity(smiles).smiles == plain == smiles


@pytest.mark.parametrize("smiles", REORDERED_BY_STEREO_PERCEPTION)
def test_the_reordered_spelling_is_the_same_substance_read_back(smiles):
    """Both spellings name one substance, which is why only one may be the key."""
    moved = Chem.MolFromSmiles(smiles)
    Chem.AssignStereochemistry(moved, cleanIt=True, force=True)
    list(Chem.FindPotentialStereo(moved))
    reordered = Chem.MolToSmiles(moved)
    assert reordered != smiles
    assert Chem.MolToInchiKey(Chem.MolFromSmiles(reordered)) == Chem.MolToInchiKey(
        Chem.MolFromSmiles(smiles)
    )
    assert identity(reordered).smiles == smiles


def test_identity_does_not_depend_on_a_sanitiser_stereo_pass_of_its_own():
    """The parser has already cleaned non-stereogenic marks; nothing re-cleans."""
    assert identity("C[C@H](C)CC").smiles == "CCC(C)C"
    assert not identity("C[C@H](C)CC").specified_stereo


#: A real URSA building block whose canonical spelling oscillates between two
#: forms under the pinned RDKit. Neither is a fixed point, so neither can key it.
TWO_CYCLE = "O[C@H]1C2OC3OC1[C@@H](O)[C@H](O3)[C@@H]2O"


def test_a_substance_with_no_fixed_point_is_refused_not_rekeyed():
    with pytest.raises(ChemistryError, match="not a fixed point") as caught:
        identity(TWO_CYCLE)
    assert caught.value.reason == "not_a_fixed_point"


def test_the_two_cycle_really_does_oscillate():
    """Pins the dependency behaviour the refusal exists for."""
    first = Chem.MolToSmiles(Chem.MolFromSmiles(TWO_CYCLE))
    second = Chem.MolToSmiles(Chem.MolFromSmiles(first))
    third = Chem.MolToSmiles(Chem.MolFromSmiles(second))
    assert first != second
    assert third == first


def test_every_refusal_carries_a_reason_a_consumer_can_branch_on():
    reasons = {}
    for case in ("((", "*CCO", "C[C@H](N)C(=O)O |o1:1|", TWO_CYCLE):
        with pytest.raises(ChemistryError) as caught:
            identity(case)
        reasons[case] = caught.value.reason
    assert reasons["(("] == "uninterpretable"
    assert reasons["*CCO"] == "not_a_substance"
    assert reasons["C[C@H](N)C(=O)O |o1:1|"] == "outside_identity"
    assert reasons[TWO_CYCLE] == "not_a_fixed_point"


def test_identity_says_whether_the_input_carried_atom_map_numbers():
    assert identity("[CH3:1][CH2:2][OH:3]").was_mapped
    assert not identity("CCO").was_mapped
    assert identity("[CH3:1][CH2:2][OH:3]").smiles == identity("CCO").smiles


@pytest.mark.parametrize("entry", [composition, elements, heavy_atoms, identity, species])
@pytest.mark.parametrize("refused", ["", "*CCO", "C[C@H](N)C(=O)O |o1:1|", "(("])
def test_every_entry_point_shares_one_admission_gate(entry, refused):
    """A composition of a wildcard would be a count nobody may read as chemistry."""
    with pytest.raises(ChemistryError):
        entry(refused)


# A ring double bond's configuration is reported against whichever neighbours
# carried a direction flag, which need not be the ring. Admission asks about the
# ring path, so each of these spells the same two molecules differently.
RING_PATH_CONFIGURATION = {
    "marker on the ring, trans": ("C1C/C=C/CCC1", True),
    "marker on the ring, cis": ("C1C/C=C\\CCC1", False),
    "marker on the substituent, ring trans": ("C1CC(/C)=C/CCC1", True),
    "marker on the substituent, ring cis": ("C1C/C=C(/C)CCC1", False),
    "substituent first, ring trans": ("C(/C)1=C/CCCCC1", True),
    "substituent first, ring cis": ("C(/C)1=C\\CCCCC1", False),
    "ring spelled in reverse, trans": ("C(/CCCCC1)=C\\1", True),
    "backslash spelling, trans": ("C1C\\C=C\\CCC1", True),
    "mixed markers, cis": ("C1C\\C=C/CCC1", False),
}

# Accepted, and the canonical form is the answer. The configuration is either
# preserved, or dropping it says the same thing a different way.
REPRESENTABLE = {
    "cis-cycloheptene, cis is the only option": "C1C/C=C\\CCC1",
    "trans-cyclooctene, above the threshold": "C1CC/C=C/CCC1",
    "cis-cyclooctene": "C1CC/C=C\\CCC1",
    "trans-cyclodecene": "C1CCC/C=C/CCCC1",
    "cycloheptene, configuration unstated": "C1CC=CCCC1",
    # Markers elsewhere, so the cheap pre-check does not short-circuit: the
    # ring bond itself states nothing and silence is not a claim of trans.
    "unstated ring bond beside a stated acyclic one": "C/C=C/CC1CC=CCCC1",
    "(E)-2-butene, acyclic": "C/C=C/C",
    "ethylidene-2-methylcyclohexane, exocyclic": "C/C=C1\\CCCCC1C",
    "benzene": "c1ccccc1",
    "a plain ester": "CC(=O)OCC",
}


@pytest.mark.parametrize("label", sorted(RING_PATH_CONFIGURATION))
def test_admission_reads_the_ring_path_not_the_flagged_neighbour(label):
    smiles, refused = RING_PATH_CONFIGURATION[label]
    if refused:
        with pytest.raises(ChemistryError) as caught:
            identity(smiles)
        assert caught.value.reason == "unrepresentable_stereo"
    else:
        assert identity(smiles).smiles


@pytest.mark.parametrize("label", sorted(REPRESENTABLE))
def test_a_configuration_that_survives_canonicalisation_is_admitted(label):
    assert identity(REPRESENTABLE[label]).smiles


def test_a_trans_ring_bond_is_refused_rather_than_quietly_reshaped():
    """The refusal exists because the alternative is answering about another
    substance.

    Canonicalisation turns trans-cycloheptene into cycloheptene, which is
    isolable, so accepting the input would have the engine assess a molecule
    nobody proposed. There is no canonical form to give, so admission refuses.
    """
    with pytest.raises(ChemistryError) as caught:
        identity("C1C/C=C/CCC1")
    assert caught.value.reason == "unrepresentable_stereo"
    assert "trans" in str(caught.value)
    assert "7" in str(caught.value)
    # The molecule it would otherwise have become is itself perfectly ordinary.
    assert identity("C1CC=CCCC1").smiles == "C1=CCCCCC1"


def test_the_refusal_reaches_every_entry_point_that_needs_an_identity():
    """Admission is one gate, so nothing downstream has to repeat the check."""
    from valence import assess_mixture, assess_molecule, assess_reaction, without_stereo

    written = "C1C/C=C/CCC1"
    for call in (
        lambda: assess_molecule(written),
        lambda: assess_reaction(written, ["C1CC=CCCC1"]),
        lambda: assess_reaction("C1CC=CCCC1", [written]),
        lambda: assess_mixture([written, "CCO"]),
        lambda: without_stereo(written),
        lambda: species(written),
    ):
        with pytest.raises(ChemistryError) as caught:
            call()
        assert caught.value.reason == "unrepresentable_stereo"


def test_a_smaller_ring_is_refused_too():
    for smiles in ("C1/C=C/CCC1", "C1/C=C/CC1"):
        with pytest.raises(ChemistryError):
            identity(smiles)


def test_a_fused_bond_is_judged_by_the_ring_that_constrains_it():
    """The smallest ring holding the bond, not the largest.

    At the fusion of a six- and an eight-membered ring the six-ring
    continuations cannot be trans whatever the eight-ring could accommodate.
    Reading the largest would admit it on the strength of a ring that is not the
    constraint.
    """
    with pytest.raises(ChemistryError) as caught:
        identity("C1CC/C2=C(\\CCCCCC2)C1")
    assert "6" in str(caught.value)
    assert identity("C1CC/C2=C(/CCCCCC2)C1").smiles


def test_the_toolkit_discards_the_configuration_admission_reads():
    """Why admission reads the written input, pinned against the toolkit.

    RDKit drops the configuration of a ring double bond below an eight-membered
    ring, which is the whole range where trans is not a substance. If a future
    version keeps it, this fails and the written-input parse can go.
    """
    cis = Chem.MolFromSmiles("C1C/C=C\\CCC1")
    plain = Chem.MolFromSmiles("C1CC=CCCC1")
    assert Chem.MolToSmiles(cis) == Chem.MolToSmiles(plain) == "C1=CCCCCC1"
    # Above the threshold it is kept, so admission is not compensating for a
    # loss that happens everywhere.
    assert Chem.MolToSmiles(Chem.MolFromSmiles("C1CC/C=C/CCC1")) != Chem.MolToSmiles(
        Chem.MolFromSmiles("C1CC/C=C\\CCC1")
    )


def test_the_policy_names_the_refusal():
    assert "unrepresentable_stereo" in IDENTITY_POLICY["refuses"]
