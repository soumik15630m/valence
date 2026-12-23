"""L2: group perception, structural plausibility and the open questions."""

from __future__ import annotations

import pytest
from rdkit import Chem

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
from valence.l2_reactivity.structure import (
    STRUCTURE_SCOPE,
    anti_bredt_bridgeheads,
    bridgehead_cycle_sizes,
    check_isolable,
    structural_report,
    trans_ring_alkenes,
)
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
    # Fused, not bridged. Every one of these is a reported compound the
    # bridgehead test refuted before it distinguished a bridge from a fusion;
    # they are the measured false refutations, kept as fixtures.
    "steroid_enone": "C[C@]12CCC(=O)C=C1CC[C@H]1[C@@H]3CCC(=O)[C@@]3(C)CC[C@@]12O",
    "fused_cyclohexene_anhydride": "O=C1OC(=O)C2=C1CCCC2",
    "fused_cyclohexene_imide": "O=C1C2=C(CCCC2)C(=O)N1c1cccc(O)c1",
    "dibenzoxepine_alcohol": "OC1CCC2=C(C1)c1ccccc1Oc1ccccc12",
    # Bridged, genuinely anti-Bredt, and isolable anyway: the alkene lies in a
    # cycle of eight atoms or more. Wiseman prepared the first of these in 1967,
    # which is what the ring-size guard exists to let through.
    "bicyclo[3.3.1]non-1-ene": "C1=C2CCCC1CCC2",
    "bicyclo[4.3.1]dec-1-ene": "C1=C2CCCCC1CCC2",
    "bicyclo[5.3.1]undec-1-ene": "C1=C2CCCCCC1CCC2",
    # trans in a ring is strain, not impossibility, once the ring is big enough.
    # Cope resolved trans-cyclooctene into enantiomers in 1953; the eight-ring
    # threshold is what the guard exists to let through.
    "trans-cyclooctene": "C1CC/C=C/CCC1",
    "cis-cyclooctene": "C1CC/C=C\\CCC1",
    "trans-cyclodecene": "C1CCC/C=C/CCCC1",
    # cis in a small ring is the ordinary case and must never be a finding.
    "cis-cycloheptene": "C1C/C=C\\CCC1",
}

# A bridged bicyclic shares three or more atoms between its rings; a fused one
# shares two and a spiro one shares a single atom. Only the first makes a
# bridgehead, and Bredt's rule is about bridgeheads.
NOT_ISOLABLE = {
    "bicyclo[2.2.1]hept-1-ene": ("C1=C2CCC1CC2", "anti_bredt"),
    "bicyclo[3.2.1]oct-1-ene": ("C1=C2CCCC1CC2", "anti_bredt"),
    "cycloheptyne": ("C1CCC#CCC1", "strained_ring_alkyne"),
    "cyclohexyne": ("C1CCC#CC1", "strained_ring_alkyne"),
    "cyclobutadiene": ("C1=CC=C1", "antiaromatic_four_ring"),
    "trans-cycloheptene": ("C1C/C=C/CCC1", "trans_ring_alkene"),
    "trans-cyclohexene": ("C1/C=C/CCC1", "trans_ring_alkene"),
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


BRIDGEHEAD_CYCLES = {
    # Bredt's rule needs a bridge, and the cycle that decides is the largest
    # one through the bridgehead. Both halves are asserted on named compounds
    # rather than on the arithmetic that produces them.
    "bicyclo[2.2.1]hept-1-ene": ("C1=C2CCC1CC2", [6]),
    "bicyclo[3.2.1]oct-1-ene": ("C1=C2CCCC1CC2", [7]),
    "bicyclo[3.3.1]non-1-ene": ("C1=C2CCCC1CCC2", [8]),
    "bicyclo[4.3.1]dec-1-ene": ("C1=C2CCCCC1CCC2", [9]),
    # The two-bridge arithmetic overstates a cage, where three rings meet at
    # the atom. test_the_rule_is_silent_on_cage_bridgeheads is why that is
    # harmless: the pattern never reaches one.
    "adamantane": ("C1C2CC3CC1CC(C2)C3", [8]),
    # Fused: two rings sharing one bond, so no pair qualifies.
    "fused_cyclohexene_anhydride": ("O=C1OC(=O)C2=C1CCCC2", []),
    "indene": ("C1=Cc2ccccc2C1", []),
    # Spiro: two rings sharing one atom.
    "spiro_enone": ("O=C1CCC2(CCCCC2)C1", []),
}


@pytest.mark.parametrize("name", sorted(BRIDGEHEAD_CYCLES))
def test_bridgehead_cycles_are_measured_on_bridges_only(name):
    smiles, expected = BRIDGEHEAD_CYCLES[name]
    mol = Chem.MolFromSmiles(smiles)
    found = sorted(
        size for atom in range(mol.GetNumAtoms()) for size in bridgehead_cycle_sizes(mol, atom)
    )
    # Each bridged pair is reported once per shared atom, so compare the set.
    assert sorted(set(found)) == expected, name


CAGE_ALKENES = {
    # Alkene carbons lying in three rings. Naming the cages is beside the
    # point; what matters is that three rings meet at the carbon, so the
    # two-bridge arithmetic does not describe it. Each test asserts that
    # property of its own fixture before asserting the rule's silence.
    "adamantene": "C1=C2CC3CC1CC(C2)C3",
    "cubane_type_cage": "C1=C2C3C4C1C1C4C3C21",
    "norbornane_type_cage": "C1=C2C3CC1CC23",
}


@pytest.mark.parametrize("label", sorted(CAGE_ALKENES))
def test_the_rule_is_silent_on_cage_bridgeheads(label):
    """A carbon where three rings meet is outside the rule's scope.

    These cage alkenes are not isolable, so the silence is a declared miss and
    not a claim about them. The alternative is applying two-bridge arithmetic
    to a cage, which misdescribes the cycle and would refute by accident
    rather than by rule: for two of these three it returns six.
    """
    smiles = CAGE_ALKENES[label]
    mol = Chem.MolFromSmiles(smiles)
    rings = mol.GetRingInfo().AtomRings()
    caged = [
        atom.GetIdx()
        for atom in mol.GetAtoms()
        if atom.GetHybridization() == Chem.HybridizationType.SP2
        and len([r for r in rings if atom.GetIdx() in r]) > 2
    ]
    assert caged, label
    assert not anti_bredt_bridgeheads(smiles), label


def test_the_anti_bredt_scope_says_cages_are_excluded():
    assert "cages" in STRUCTURE_SCOPE["anti_bredt"]


# A ring double bond's configuration is reported against whichever neighbours
# carried a direction flag, which need not be the ring. Strain is a property of
# the ring path, so each of these spells the same two molecules differently.
RING_PATH_CONFIGURATION = {
    "marker on the ring, trans": ("C1C/C=C/CCC1", True),
    "marker on the ring, cis": ("C1C/C=C\\CCC1", False),
    "marker on the substituent, ring trans": ("C1CC(/C)=C/CCC1", True),
    "marker on the substituent, ring cis": ("C1C/C=C(/C)CCC1", False),
    "substituent first, ring trans": ("C(/C)1=C/CCCCC1", True),
    "substituent first, ring cis": ("C(/C)1=C\\CCCCC1", False),
    "ring spelled in reverse, trans": ("C(/CCCCC1)=C\\1", True),
}


@pytest.mark.parametrize("label", sorted(RING_PATH_CONFIGURATION))
def test_the_finding_reads_the_ring_path_not_the_flagged_neighbour(label):
    smiles, strained = RING_PATH_CONFIGURATION[label]
    assert bool(trans_ring_alkenes(smiles)) is strained, label


def test_an_unstated_ring_configuration_is_not_a_finding():
    """Silence is not a claim of trans, and refuting it would refute cycloheptene."""
    assert trans_ring_alkenes("C1CC=CCCC1") == []
    assert trans_ring_alkenes("C1=CCCCC1") == []
    assert check_isolable("C1CC=CCCC1", ("C",))[0].kind == "consistency"


def test_an_exocyclic_double_bond_is_outside_the_finding():
    """E/Z on an exocyclic alkene describes substituents, not ring strain.

    Ethylidene-2-methylcyclohexane states a configuration and one of its alkene
    carbons is in a six-ring, so a finding that asked whether either end sits in
    a small ring would refute it. Both ends have to.
    """
    assert trans_ring_alkenes("C(=C/C)1CCCCC1") == []
    assert trans_ring_alkenes("C/C=C1\\CCCCC1C") == []
    assert trans_ring_alkenes("C/C=C/C") == []


def test_a_fused_bond_is_judged_by_the_ring_that_constrains_it():
    """The smallest ring holding the bond, not the largest.

    At the fusion of a six- and an eight-membered ring, the six-ring
    continuations cannot be trans whatever the eight-ring could accommodate, so
    the finding has to read the six. Reading the largest would let it through on
    the strength of a ring that is not the constraint.
    """
    found = trans_ring_alkenes("C1CC/C2=C(\\CCCCCC2)C1")
    assert [entry["ring_size"] for entry in found] == [6]
    assert trans_ring_alkenes("C1CC/C2=C(/CCCCCC2)C1") == []


def test_the_finding_reports_the_ring_it_measured():
    found = trans_ring_alkenes("C1C/C=C/CCC1")
    assert len(found) == 1
    assert found[0]["ring_size"] == 7
    assert len(found[0]["atoms"]) == 2


def test_the_scope_says_an_unstated_configuration_is_excluded():
    scope = STRUCTURE_SCOPE["trans_ring_alkene"]
    assert "states the configuration" in scope
    assert "makes no claim" in scope


def test_the_toolkit_discards_the_configuration_this_finding_reads():
    """Why the finding reads the written input, pinned against the toolkit.

    RDKit drops the configuration of a ring double bond below an eight-membered
    ring, which is the whole range where trans is not isolable. If a future
    version keeps it, this fails and the unsanitised parse can go.
    """
    trans = Chem.MolFromSmiles("C1C/C=C/CCC1")
    cis = Chem.MolFromSmiles("C1C/C=C\\CCC1")
    assert Chem.MolToSmiles(trans) == Chem.MolToSmiles(cis) == "C1=CCCCCC1"
    assert all(
        bond.GetStereo() == Chem.BondStereo.STEREONONE
        for bond in trans.GetBonds()
        if bond.GetBondType() == Chem.BondType.DOUBLE
    )
    # Above the threshold the toolkit does keep it, so the guard is not
    # compensating for a loss that happens everywhere.
    assert Chem.MolToSmiles(Chem.MolFromSmiles("C1CC/C=C/CCC1")) != Chem.MolToSmiles(
        Chem.MolFromSmiles("C1CC/C=C\\CCC1")
    )


def test_canonicalising_before_assessment_defeats_this_finding():
    """A recorded limitation, not a passing case.

    The finding reads the configuration as written, and identity canonicalisation
    discards it, so a caller that canonicalises first hands over a species this
    rule cannot refute. ChemLab does canonicalise first. Closing that is an
    identity-policy decision and is not made here; until it is made, this is the
    reach of the rule and the test says so out loud.
    """
    from valence import assess_molecule, identity

    written = "C1C/C=C/CCC1"
    assert assess_molecule(written).outcome == "refuted"
    canonical = identity(written).smiles
    assert canonical == "C1=CCCCCC1"
    assert assess_molecule(canonical).outcome == "consistent"
