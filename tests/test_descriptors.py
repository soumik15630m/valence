"""L0 descriptors: three kinds of number, kept apart.

The failure this guards against is not a wrong arithmetic result. It is a
descriptor table read as a property measurement: a caller who sees
`crippen_logp: 1.6` and records "logP = 1.6" has been misled by the shape of
the output, not by the number.

Expected values are established from the structures by hand - caffeine is
C8H10N4O2, aspirin has one ring, a hydrochloride salt has two fragments - or
from the cited definition, never by running the code and recording what it
said.
"""

from __future__ import annotations

import json

import pytest
from rdkit import Chem

from valence import describe_molecule
from valence.l0_perception.descriptors import (
    KIND_SCOPE,
    KINDS,
    Descriptor,
    descriptor_report,
    descriptors,
)
from valence.l0_perception.species import ChemistryError

CAFFEINE = "Cn1c(=O)c2c(ncn2C)n(C)c1=O"
ASPIRIN = "CC(=O)Oc1ccccc1C(=O)O"
GLYCINE = "NCC(=O)O"
PROPRANOLOL_HCL = "CC(C)NCC(O)COc1cccc2ccccc12.Cl"
LEVODOPA = "N[C@@H](Cc1ccc(O)c(O)c1)C(=O)O"
RACEMIC_ALANINE = "NC(C)C(=O)O"
DEUTERATED_METHANOL = "[2H]CO"


def value(smiles: str, name: str):
    found = {d.name: d.value for d in descriptors(smiles)}
    return found[name]


def kind(name: str) -> str:
    return {d.name: d.kind for d in descriptors(CAFFEINE)}[name]


def test_the_formula_is_the_structures_own_formula():
    assert value(CAFFEINE, "formula") == "C8H10N4O2"
    assert value(ASPIRIN, "formula") == "C9H8O4"
    assert value(GLYCINE, "formula") == "C2H5NO2"


def test_a_salt_is_reported_as_two_fragments_and_is_not_stripped():
    """identity-v1 forbids silent salt stripping, so the count must show it."""
    assert value(PROPRANOLOL_HCL, "fragments") == 2
    assert "Cl" in value(PROPRANOLOL_HCL, "formula")
    assert value(ASPIRIN, "fragments") == 1


def test_monoisotopic_and_average_mass_are_different_quantities():
    """Caffeine, C8H10N4O2, summed by hand from the two mass tables.

    Monoisotopic: 8(12.00000) + 10(1.00783) + 4(14.00307) + 2(15.99491).
    Average:      8(12.011)   + 10(1.008)   + 4(14.007)   + 2(15.999).
    They differ by more than a tenth of a Dalton, so one standing in for the
    other is a visible error rather than a rounding one.
    """
    assert value(CAFFEINE, "monoisotopic_mass") == pytest.approx(194.0804, abs=0.001)
    assert value(CAFFEINE, "average_mass") == pytest.approx(194.194, abs=0.01)
    assert value(CAFFEINE, "average_mass") - value(CAFFEINE, "monoisotopic_mass") > 0.1


def test_an_isotope_changes_the_mass_and_is_preserved():
    plain = value("CO", "monoisotopic_mass")
    heavy = value(DEUTERATED_METHANOL, "monoisotopic_mass")
    assert heavy > plain
    assert round(heavy - plain, 2) == 1.01


def test_the_charge_is_the_net_formal_charge():
    assert value("CC(=O)[O-]", "formal_charge") == -1
    assert value("C[NH3+]", "formal_charge") == 1
    assert value("C[NH3+].CC(=O)[O-]", "formal_charge") == 0
    assert value(GLYCINE, "formal_charge") == 0


def test_assigned_and_unassigned_stereocentres_are_counted_separately():
    """An unassigned centre is missing information, not absent stereochemistry."""
    assert value(LEVODOPA, "assigned_stereocentres") == 1
    assert value(LEVODOPA, "unassigned_stereocentres") == 0
    assert value(RACEMIC_ALANINE, "assigned_stereocentres") == 0
    assert value(RACEMIC_ALANINE, "unassigned_stereocentres") == 1


def test_ring_counts_match_the_structures():
    assert value(ASPIRIN, "rings") == 1
    assert value(ASPIRIN, "aromatic_rings") == 1
    assert value(CAFFEINE, "rings") == 2
    assert value(CAFFEINE, "aromatic_rings") == 2
    assert value("C1CCCCC1", "rings") == 1
    assert value("C1CCCCC1", "aromatic_rings") == 0
    assert value(GLYCINE, "rings") == 0


def test_heteroatoms_and_heavy_atoms_match_the_formula():
    # C8H10N4O2: 14 heavy atoms, 6 of them not carbon.
    assert value(CAFFEINE, "heavy_atoms") == 14
    assert value(CAFFEINE, "heteroatoms") == 6


def test_the_lipinski_counts_follow_the_cited_rule():
    # Glycine: one NH2 and one OH donate; the N, both O of the acid accept.
    assert value(GLYCINE, "hydrogen_bond_donors") == 2
    assert value(ASPIRIN, "hydrogen_bond_donors") == 1
    assert value("CCCCC", "hydrogen_bond_donors") == 0
    assert value("CCCCC", "hydrogen_bond_acceptors") == 0


def test_a_descriptor_that_stands_in_for_a_measurable_says_so():
    for name in ("crippen_logp", "topological_polar_surface_area"):
        found = {d.name: d for d in descriptors(CAFFEINE)}[name]
        assert found.kind == "proxy", name
        assert found.proxy_for, name
    logp = {d.name: d for d in descriptors(CAFFEINE)}["crippen_logp"]
    assert "octanol" in logp.proxy_for
    assert logp.name != "logp"


def test_every_descriptor_declares_a_kind_a_definition_and_a_citation():
    for found in descriptors(CAFFEINE):
        assert found.kind in KINDS, found.name
        assert found.definition.strip(), found.name
        assert found.citation.strip(), found.name


def test_all_three_kinds_are_actually_used():
    """A three-way split nothing populates is decoration."""
    used = {d.kind for d in descriptors(CAFFEINE)}
    assert used == set(KINDS)


def test_a_proxy_must_name_what_it_stands_in_for():
    with pytest.raises(ValueError):
        Descriptor("x", 1.0, "proxy", "d", "c")


def test_a_non_proxy_may_not_claim_to_stand_in_for_something():
    with pytest.raises(ValueError):
        Descriptor("x", 1.0, "exact", "d", "c", proxy_for="a measurement")


def test_a_descriptor_without_a_citation_is_refused():
    with pytest.raises(ValueError):
        Descriptor("x", 1.0, "exact", "d", "   ")


def test_an_unknown_kind_is_refused():
    with pytest.raises(ValueError):
        Descriptor("x", 1.0, "estimate", "d", "c")  # type: ignore[arg-type]


def test_an_unparseable_molecule_is_refused_rather_than_described():
    with pytest.raises(ChemistryError):
        descriptors("not a molecule")


def test_the_report_groups_by_kind_and_carries_every_descriptor():
    report = descriptor_report(ASPIRIN)
    assert set(report["descriptors"]) == set(KINDS)
    flattened = [d["name"] for group in report["descriptors"].values() for d in group]
    assert sorted(flattened) == sorted(d.name for d in descriptors(ASPIRIN))
    assert len(flattened) == len(set(flattened))


def test_the_report_states_that_nothing_in_it_is_measured_or_a_feasibility_claim():
    report = descriptor_report(ASPIRIN)
    limitation = report["limitation"].lower()
    for word in ("measured", "feasibility", "stability", "reactivity"):
        assert word in limitation
    assert report["kind_scope"] == KIND_SCOPE


def test_the_report_records_the_rdkit_it_was_computed_under():
    """A convention-dependent count is only reproducible against its toolkit."""
    report = descriptor_report(ASPIRIN)
    assert report["rdkit_version"]
    # Written back to front, so echoing the input would not pass.
    written_differently = "OC(=O)c1ccccc1OC(C)=O"
    assert written_differently != Chem.CanonSmiles(written_differently)
    other = descriptor_report(written_differently)
    assert other["identity"] == Chem.CanonSmiles(ASPIRIN) == report["identity"]


def test_the_public_entry_point_is_the_report_and_not_an_assessment():
    report = describe_molecule(ASPIRIN)
    assert report == descriptor_report(ASPIRIN)
    # A descriptor cannot refute anything, so it must not arrive adjudicated.
    assert "outcome" not in report
    assert "verdicts" not in report
    assert "chemical_feasibility" not in report


def test_a_descriptor_payload_carries_the_scope_of_its_kind():
    payloads = [d.payload() for d in descriptors(CAFFEINE)]
    for payload in payloads:
        assert payload["scope"] == KIND_SCOPE[payload["kind"]]
    convention = next(p for p in payloads if p["kind"] == "convention")
    assert "choice" in convention["scope"]


def test_the_descriptor_order_is_fixed_so_a_rerun_is_the_rerun():
    assert [d.name for d in descriptors(CAFFEINE)] == [d.name for d in descriptors(CAFFEINE)]


def test_the_whole_report_is_byte_stable_for_the_same_input():
    """Values are rounded to fixed precision so a report can be hashed."""
    first = json.dumps(descriptor_report(CAFFEINE), sort_keys=True)
    second = json.dumps(descriptor_report("CN1C=NC2=C1C(=O)N(C)C(=O)N2C"), sort_keys=True)
    assert first == second
