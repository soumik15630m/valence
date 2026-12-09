"""L0: identity, composition and the reactive-state ensemble."""

from __future__ import annotations

import pytest
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

from valence.l0_perception.species import (
    CONVENTIONS,
    CONVENTIONS_DIGEST,
    ChemistryError,
    composition,
    elements,
    heavy_atoms,
    hill_formula,
    identity,
    species,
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
