"""L0: identity, composition and the reactive-state ensemble."""

from __future__ import annotations

import itertools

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
from valence.l0_perception.written_stereo import _lone_pairs, stereogenic_cumulenes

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
    for case in (
        "((",
        "*CCO",
        "C[C@H](N)C(=O)O |o1:1|",
        TWO_CYCLE,
        "C1C/C=C/CCC1",
        "C/C=C=C/CCO",
        "[Co@OH1](N)(N)(N)(N)(Cl)Cl",
    ):
        with pytest.raises(ChemistryError) as caught:
            identity(case)
        reasons[case] = caught.value.reason
    assert reasons["(("] == "uninterpretable"
    assert reasons["*CCO"] == "not_a_substance"
    assert reasons["C[C@H](N)C(=O)O |o1:1|"] == "outside_identity"
    assert reasons[TWO_CYCLE] == "not_a_fixed_point"
    # Dropped and unstable are two different failures. One has no canonical form
    # to give, the other has too many, and a consumer reporting why an input was
    # refused cannot say either from the text of the message.
    assert reasons["C1C/C=C/CCC1"] == "unrepresentable_stereo"
    assert reasons["C/C=C=C/CCO"] == "unrepresentable_stereo"
    assert reasons["[Co@OH1](N)(N)(N)(N)(Cl)Cl"] == "noncanonical_stereo"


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


# A cumulated run loses its configuration at every size, so unlike a ring there
# is no spelling of it that survives. Stated is refused; unstated is admitted and
# reported unspecified.
CUMULENE_CONFIGURATION = {
    "allene, markers at both ends": ("C/C=C=C/CCO", True),
    "keteniminium, markers at both ends": ("CC/C(C)=C=[N+](/C)CC", True),
    "keteniminium, configuration unstated": ("CCC(C)=C=[N+](C)CC", False),
    "allene, markers opposed": ("C/C=C=C\\CCO", True),
    "allene, tag on the interior atom": ("FC(Cl)=[C@]=C(Cl)F", True),
    "allene, explicit allene class": ("FC(Cl)=[C@AL1]=C(Cl)F", True),
    "butatriene, markers at both ends": ("F/C(Cl)=C=C=C(Cl)/F", True),
    "allene, configuration unstated": ("CC=C=CCCO", False),
    "allene, branched spelling, unstated": ("CC(=C=CC)", False),
    "butatriene, configuration unstated": ("FC(Cl)=C=C=C(Cl)F", False),
    # One marker states nothing on its own. Here it belongs to the ordinary
    # double bond it sits beside, whose end is also the allene's.
    "marked alkene sharing an end with an allene": ("C/C=C/C=C=CC", False),
    # Both of the allene's ends are marked and neither marker is the allene's:
    # each belongs to the stated alkene across it. A real corpus row, and the
    # case that caught the first version of this reading.
    "allene between two stated alkenes": ("CC(=O)/C=C/C=C=C/C=C/C(=O)O", False),
    "one end marked only": ("C/C=C=CCCO", False),
}

# Cumulated, and no configuration to lose: one end carries two of the same thing,
# or is not a carbon at all. Refusing these would reject isocyanates wholesale.
NOT_STEREOGENIC_CUMULENES = {
    "tetramethylallene": "CC(C)=C=C(C)C",
    "one end unsubstituted": "CC=C=C",
    "one end gem-dimethyl": "CC(C)=C=CC",
    "isocyanate": "O=C=NCc1ccccc1",
    "isothiocyanate": "c1ccc(N=C=S)cc1",
    "ketene": "C=C=O",
    "carbon dioxide": "O=C=O",
    # Fewer than two substituents at an end: one substituent defines no
    # configuration, and nothing at all must not be compared with nothing.
    "a radical end": "CC=C=[CH]",
    "a carbene end": "CC=C=[C]",
    # A lone pair at an end marks a position that inverts, and an interior
    # heteroatom may not hold the two orthogonal pi systems the axis needs.
    "a ketenimine": "CC=C=NC",
    "a carbodiimide": "CC(C)N=C=NC(C)C",
    "a 2-azaallenium": "CN(C)C=[N+]=CN(C)C",
    "equal substituents on a keteniminium": "CCC(C)=C=[N+](C)C",
    "one substituent and nothing else": "CC=C=[C+]C",
}

# One per condition an end has to meet, so dropping any one changes an answer.
# Two substituents that differ is not enough on its own: the position left over
# has to be a substituent too, not a lone pair or an unpaired electron. These
# are kept apart from the set above because the sanitiser perceives a potential
# centre at the heteroatom itself, so `unspecified_stereo` is true for its own
# reasons and only the cumulene reading can be asserted.
END_CONDITIONS = {
    "two substituents beside a lone pair": "CC=C=S(C)CC",
    "two substituents beside an unpaired electron": "CC=C=[P](C)CC",
}

# Written geometries the writer keeps but does not reduce to one key.
NONCANONICAL_GEOMETRY = {
    "square planar": "[Pt@SP1](N)(N)(Cl)Cl",
    "trigonal bipyramidal": "[P@TB1](F)(F)(F)(F)Cl",
    "octahedral": "[Co@OH1](N)(N)(N)(N)(Cl)Cl",
}

# Centres whose tag the writer does canonicalise. These must not be swept up:
# the refusal is about the permutation index moving, not about unusual elements.
STABLE_CENTRES = {
    "tetrahedral carbon": "C[C@H](N)C(=O)O",
    "sulfoxide sulfur": "C[S@](=O)CC",
    "phosphine phosphorus": "C[P@](CC)CCC",
    "quaternary nitrogen": "CC[N@+](C)(CCC)CCCC",
    "a metal with no geometry written": "N[Pt](N)(Cl)Cl",
}


@pytest.mark.parametrize("label", sorted(CUMULENE_CONFIGURATION))
def test_a_stated_cumulene_configuration_is_refused(label):
    smiles, refused = CUMULENE_CONFIGURATION[label]
    if refused:
        with pytest.raises(ChemistryError) as caught:
            identity(smiles)
        assert caught.value.reason == "unrepresentable_stereo"
    else:
        assert identity(smiles).smiles


@pytest.mark.parametrize("label", sorted(NOT_STEREOGENIC_CUMULENES))
def test_a_cumulene_with_nothing_to_state_is_admitted(label):
    smiles = NOT_STEREOGENIC_CUMULENES[label]
    read = identity(smiles)
    assert read.smiles
    # And is not reported as having a configuration nobody gave: a flag raised
    # for every cumulene would say nothing about any of them.
    assert not read.unspecified_stereo
    assert not stereogenic_cumulenes(smiles, Chem.MolFromSmiles(smiles))


def test_an_unstated_cumulene_is_unspecified_rather_than_absent():
    """The companion to the refusal, and the reason it is coherent.

    Refusing the stated spelling while reporting the unstated one as having no
    stereochemistry would answer two ways about one molecule. FindPotentialStereo
    reports no centre on a cumulene at all, so the flag has to come from here.
    """
    unstated = identity("CC=C=CCCO")
    assert unstated.smiles == "CC=C=CCCO"
    assert unstated.unspecified_stereo
    assert not unstated.specified_stereo
    # Not every cumulene: one with nothing to state must stay quiet, or the flag
    # would mean nothing.
    assert not identity("O=C=NCc1ccccc1").unspecified_stereo


def test_both_sides_of_one_molecule_are_read_separately():
    """An unstated allene beside a stated alkene is both at once."""
    read = identity("C/C=C/C=C=CC")
    assert read.specified_stereo
    assert read.unspecified_stereo


def test_substituent_equivalence_is_by_rank_not_by_element():
    """Methyl and ethyl are both carbon, and the allene between them is chiral.

    Comparing element symbols would call these ends identical and admit a stated
    configuration that the canonical form drops.
    """
    with pytest.raises(ChemistryError) as caught:
        identity("CC/C(C)=C=C(C)/CC")
    assert caught.value.reason == "unrepresentable_stereo"
    assert identity("CCC(C)=C=C(C)CC").unspecified_stereo


def test_the_parity_of_the_run_names_the_configuration():
    """An even count of double bonds twists the ends apart, an odd one does not."""
    allene = stereogenic_cumulenes("CC=C=CCCO", Chem.MolFromSmiles("CC=C=CCCO"))
    butatriene = stereogenic_cumulenes("FC(Cl)=C=C=C(Cl)F", Chem.MolFromSmiles("FC(Cl)=C=C=C(Cl)F"))
    assert [(e["double_bonds"], e["configuration"]) for e in allene] == [(2, "axial")]
    assert [(e["double_bonds"], e["configuration"]) for e in butatriene] == [(3, "cis/trans")]


@pytest.mark.parametrize("label", sorted(END_CONDITIONS))
def test_the_position_left_over_has_to_be_a_substituent(label):
    """Two differing substituents do not make an axis on their own.

    A sulfur holding two of them also holds a lone pair and is pyramidal rather
    than planar; a phosphorus holding two here holds an unpaired electron. Both
    are admitted, and the cumulene reading finds no axis in either.
    """
    smiles = END_CONDITIONS[label]
    assert identity(smiles).smiles
    assert not stereogenic_cumulenes(smiles, Chem.MolFromSmiles(smiles))


def test_lone_pairs_are_counted_from_the_charge_as_well_as_the_bonds():
    """The arithmetic the end test rests on, pinned directly.

    Dropping the charge term is what makes a keteniminium look like an amine, and
    no molecule fixture separates the two: integer division hides a one-electron
    error at nitrogen. Here it is visible, on a carbanion where the term is worth
    a whole pair.
    """
    expected = {
        "CC=C=CC": {"C": 0},
        "CC=C=NC": {"N": 1},
        "C=C=O": {"O": 2},
        "CC=C=[N+](C)CC": {"N": 0},
        "CC=C=[C-]C": {"C": 1},
    }
    for smiles, wanted in expected.items():
        mol = Chem.MolFromSmiles(smiles)
        for symbol, pairs in wanted.items():
            ends = [
                atom
                for atom in mol.GetAtoms()
                if atom.GetSymbol() == symbol and atom.GetDegree() <= 3
            ]
            assert any(_lone_pairs(atom) == pairs for atom in ends), (smiles, symbol, pairs)


def test_a_keteniminium_end_is_an_allene_end():
    """The end test counts substituents and lone pairs, not elements.

    A keteniminium nitrogen holds two substituents and no lone pair, which is an
    allene end in every way that matters here, and the toolkit drops its
    configuration the same way: both spellings below give
    `CCC(C)=C=[N+](C)CC`. Reading carbon only would have admitted the stated
    spelling and flattened it.
    """
    left, right = "CC/C(C)=C=[N+](/C)CC", "CC/C(C)=C=[N+](\\C)CC"
    assert Chem.MolToSmiles(Chem.MolFromSmiles(left)) == Chem.MolToSmiles(Chem.MolFromSmiles(right))
    for stated in (left, right):
        with pytest.raises(ChemistryError) as caught:
            identity(stated)
        assert caught.value.reason == "unrepresentable_stereo"
    unstated = identity("CCC(C)=C=[N+](C)CC")
    assert unstated.unspecified_stereo
    # Two of the same thing on the nitrogen is no axis, as on a carbon.
    assert not identity("CCC(C)=C=[N+](C)C").unspecified_stereo


def test_an_inverting_end_is_left_alone_and_the_limit_is_pinned():
    """Why a lone pair at an end is excluded, and what that still misses.

    A lone pair marks a position that inverts, so a ketenimine or carbodiimide
    nitrogen interconverts its two readings the way a tertiary amine does - which
    is why the toolkit flattens that nitrogen and why this engine accepts it.
    Carbodiimides are the reason this matters in practice: DCC and DIC are
    ordinary coupling reagents and 13,326 corpus rows carry one, so flagging them
    would be a claim about 13,326 reactions rather than a refinement.

    Phosphorus is the case this reasoning does not cover. A phosphine is
    configurationally stable at room temperature - which is why `C[P@](CC)CCC` is
    preserved and admitted - so a phosphaallene's axis is real and this check
    does not read it. The molecule is still reported as carrying an unspecified
    configuration, but by the sanitiser perceiving a potential centre at the
    phosphorus itself rather than by anything knowing about the axis, so the
    axial configuration as such is what remains uncarried.
    """
    for inverting in ("CC=C=NC", "CC(C)N=C=NC(C)C", "C1CCC(CC1)N=C=NC1CCCCC1"):
        read = identity(inverting)
        assert read.smiles
        assert not read.unspecified_stereo
    phosphaallene = "CC=C=PC"
    assert not stereogenic_cumulenes(phosphaallene, Chem.MolFromSmiles(phosphaallene))
    assert identity(phosphaallene).unspecified_stereo
    centres = Chem.FindPotentialStereo(Chem.MolFromSmiles(phosphaallene))
    assert [centre.centeredOn for centre in centres] == [3]


def test_an_interior_heteroatom_is_left_alone_and_the_limit_is_pinned():
    """The axis comes from two orthogonal pi systems on the interior atom.

    That is certain for an sp carbon. A 2-azaallenium flanked by amino donors is
    delocalised and may well be planar, so calling it an axis would report an
    unspecified configuration for a species that has none. One such entry sits in
    the pinned stock snapshot, `CN(C)C=[N+]=CN(C)C`, which is why this is decided
    rather than left to whichever answer fell out.
    """
    azaallenium = "CN(C)C=[N+]=CN(C)C"
    assert not stereogenic_cumulenes(azaallenium, Chem.MolFromSmiles(azaallenium))
    assert not identity(azaallenium).unspecified_stereo
    # The same nitrogen at an end, where the axis is not in doubt, is read.
    assert identity("CCC(C)=C=[N+](C)CC").unspecified_stereo


def test_the_toolkit_discards_a_cumulene_configuration_at_every_size():
    """Why the cumulene refusal has no size threshold, pinned against the toolkit.

    The ring refusal applies below eight atoms because above it the toolkit keeps
    the configuration. Here nothing is kept at any length, from either spelling,
    so there is no size at which stating one is safe.
    """
    for stated, partner in (
        ("F/C(Cl)=C=C(Cl)/F", "F/C(Cl)=C=C(Cl)\\F"),
        ("F/C(Cl)=C=C=C(Cl)/F", "F/C(Cl)=C=C=C(Cl)\\F"),
        ("FC(Cl)=[C@]=C(Cl)F", "FC(Cl)=[C@@]=C(Cl)F"),
    ):
        assert Chem.MolToSmiles(Chem.MolFromSmiles(stated)) == Chem.MolToSmiles(
            Chem.MolFromSmiles(partner)
        )


@pytest.mark.parametrize("label", sorted(NONCANONICAL_GEOMETRY))
def test_a_written_metal_geometry_is_refused(label):
    with pytest.raises(ChemistryError) as caught:
        identity(NONCANONICAL_GEOMETRY[label])
    assert caught.value.reason == "noncanonical_stereo"
    assert label in str(caught.value)


@pytest.mark.parametrize("label", sorted(STABLE_CENTRES))
def test_a_centre_the_writer_does_canonicalise_is_admitted(label):
    assert identity(STABLE_CENTRES[label]).smiles


@pytest.mark.parametrize("label", sorted(NONCANONICAL_GEOMETRY))
def test_the_geometry_refusal_is_what_the_fixed_point_guard_cannot_catch(label):
    """Why these are refused rather than trusted, pinned against the toolkit.

    One parsed molecule, atoms renumbered, must give one canonical string. These
    give several, and every one of them is its own fixed point - so
    not_a_fixed_point sees nothing wrong with any of them, and the substance ends
    up with as many identities as it has spellings. If a future version
    canonicalises the permutation index, this fails and the refusal can go.
    """
    mol = Chem.MolFromSmiles(NONCANONICAL_GEOMETRY[label])
    keys = set()
    for order in itertools.islice(itertools.permutations(range(mol.GetNumAtoms())), 60):
        keys.add(Chem.MolToSmiles(Chem.RenumberAtoms(mol, list(order))))
    assert len(keys) > 1
    for key in keys:
        assert Chem.MolToSmiles(Chem.MolFromSmiles(key)) == key


def test_a_stable_centre_really_is_stable_under_the_same_test():
    """The control: the renumbering test is not simply failing for everything."""
    mol = Chem.MolFromSmiles("C[C@H](N)C(=O)O")
    keys = {
        Chem.MolToSmiles(Chem.RenumberAtoms(mol, list(order)))
        for order in itertools.islice(itertools.permutations(range(mol.GetNumAtoms())), 60)
    }
    assert keys == {"C[C@H](N)C(=O)O"}


def test_the_new_refusals_reach_every_entry_point():
    from valence import assess_mixture, assess_molecule, assess_reaction, without_stereo

    for written, reason in (
        ("C/C=C=C/CCO", "unrepresentable_stereo"),
        ("[Co@OH1](N)(N)(N)(N)(Cl)Cl", "noncanonical_stereo"),
    ):
        for call in (
            lambda w=written: assess_molecule(w),
            lambda w=written: assess_reaction(w, ["CCO"]),
            lambda w=written: assess_reaction("CCO", [w]),
            lambda w=written: assess_mixture([w, "CCO"]),
            lambda w=written: without_stereo(w),
            lambda w=written: species(w),
            lambda w=written: composition(w),
        ):
            with pytest.raises(ChemistryError) as caught:
                call()
            assert caught.value.reason == reason


def test_the_policy_names_both_new_refusals():
    assert "noncanonical_stereo" in IDENTITY_POLICY["refuses"]
    assert "cumulene" in IDENTITY_POLICY["refuses"]
    # What SMILES cannot state at all is recorded separately: absence there is
    # not a claim, and a consumer keying on the policy needs to know which is
    # which.
    assert "atropisomerism" in IDENTITY_POLICY["outside_scope"]
