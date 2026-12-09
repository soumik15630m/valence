"""L1/L2: skeleton provenance - what the listed precursors actually account for.

The expected values here are derived from the chemistry of each step, not from
running the implementation: a Suzuki coupling forms one bond, a Boc removal
forms none, and a precursor that is a base contributes no product atoms.
"""

from __future__ import annotations

import pytest

from valence.engine import assess_reaction
from valence.l0_perception.species import ChemistryError
from valence.l1_conservation import skeleton
from valence.l1_conservation.skeleton import MCS_SETTINGS, check_roles, check_skeleton, coverage
from valence.ruleset import RULES

SUZUKI = ("CCOC(=O)c1ccc(-c2ccccc2)cc1", ["CCOC(=O)c1ccc(Br)cc1", "OB(O)c1ccccc1"])
AMIDE = ("CC(=O)Nc1ccccc1", ["CC(=O)O", "Nc1ccccc1"])
BOC_REMOVAL = ("NCCc1ccccc1", ["CC(C)(C)OC(=O)NCCc1ccccc1"])


def test_a_coupling_forms_exactly_the_bond_it_makes():
    found = coverage(*SUZUKI)
    assert found["status"] == "decided"
    # The biaryl C-C bond, and nothing else. Both aryl fragments survive intact.
    assert len(found["formed_bonds"]) == 1
    assert found["formed_bonds"][0]["elements"] == ["C", "C"]
    assert found["formed_bonds"][0]["in_ring"] is False
    assert found["new_rings"] == 0


def test_every_product_atom_of_a_coupling_has_a_source():
    """The regression the disjoint assignment exists for.

    Taking each precursor's first common-substructure embedding credits the
    boronic acid's phenyl to the ring that came from the aryl halide, leaving
    the new ring unsourced and inventing six formed bonds. Only an assignment
    that maximises coverage gets this right.
    """
    found = coverage(*SUZUKI)
    assert found["atoms_sourced"] == found["product_atoms"] == 17
    assert found["atoms_unsourced"] == []
    assert found["contribution"] == {"CCOC(=O)c1ccc(Br)cc1": 11, "OB(O)c1ccccc1": 6}


def test_an_amide_coupling_forms_one_carbon_nitrogen_bond():
    found = coverage(*AMIDE)
    assert len(found["formed_bonds"]) == 1
    assert found["formed_bonds"][0]["elements"] == ["C", "N"]
    assert found["atoms_unsourced"] == []


def test_a_deprotection_forms_no_bond_at_all():
    found = coverage(*BOC_REMOVAL)
    assert found["formed_bonds"] == []
    assert found["new_rings"] == 0
    assert found["atoms_sourced"] == found["product_atoms"]


def test_a_base_is_reported_as_contributing_nothing():
    product, precursors = "CC(=O)Nc1ccccc1", ["CC(=O)Cl", "Nc1ccccc1", "CCN(CC)CC"]
    found = coverage(product, precursors)
    assert found["contribution"]["CCN(CC)CC"] == 0
    assert found["non_contributing"] == ["CCN(CC)CC"]
    # Being a reagent is ordinary, so the finding carries no refutation.
    verdicts = check_roles(product, precursors)
    assert [v.kind for v in verdicts] == ["estimate"]


def test_a_product_skeleton_with_no_source_is_visible():
    """Element counting cannot object to this; coverage can."""
    found = coverage("c1ccc2[nH]ccc2c1", ["CCO"])
    assert found["atoms_sourced"] == 0
    assert found["new_rings"] == 2
    assert len(found["atoms_unsourced"]) == 9


def test_a_ring_formed_in_the_step_is_counted_once():
    # Fischer-type indole closure: the benzene ring survives, the pyrrole forms.
    found = coverage("c1ccc2[nH]ccc2c1", ["Nc1ccccc1", "CC=O"])
    assert found["status"] == "decided"
    assert found["new_rings"] == 1


def test_the_result_does_not_depend_on_precursor_order():
    product, precursors = SUZUKI
    forward = coverage(product, precursors)
    backward = coverage(product, list(reversed(precursors)))
    assert forward == backward


def test_a_duplicated_precursor_is_counted_once():
    """Coverage is a property of the listed set, not of how often it is listed."""
    product, precursors = AMIDE
    once = coverage(product, precursors)
    twice = coverage(product, [*precursors, precursors[0]])
    assert once == twice


def test_an_undecided_search_is_unknown_and_never_an_estimate(monkeypatch):
    monkeypatch.setattr(skeleton, "MAX_ASSIGNMENT_NODES", 0)
    found = coverage(*SUZUKI)
    assert found["status"] == "undecided"
    assert found["reason"] == "disjoint_assignment_search_space_exceeded"
    assert [v.kind for v in check_skeleton(*SUZUKI)] == ["unknown"]
    assert [v.kind for v in check_roles(*SUZUKI)] == ["unknown"]


def test_too_many_embeddings_is_undecided_not_a_guess(monkeypatch):
    monkeypatch.setattr(skeleton, "MAX_EMBEDDINGS", 1)
    found = coverage(*SUZUKI)
    assert found["status"] == "undecided"
    assert found["reason"] == "common_substructure_search_did_not_finish"


def test_the_matching_settings_travel_with_the_finding():
    found = coverage(*AMIDE)
    assert found["settings"] == MCS_SETTINGS
    assert MCS_SETTINGS["bond_compare"] == "CompareOrderExact"
    assert MCS_SETTINGS["ring_matches_ring_only"] is True


def test_an_uninterpretable_precursor_raises_rather_than_scoring_zero():
    with pytest.raises(ChemistryError):
        coverage("CCO", ["not a molecule"])


def test_both_rules_are_registered_advisory_and_refute_nothing():
    for rule_id in ("L1.provenance.skeleton", "L2.role.contribution"):
        declared = RULES.rule(rule_id)
        assert declared.promotion == "advisory"
        assert "refutation" not in declared.emits
        assert declared.citation.strip()
    # Each scope has to say in words that the finding is not a defect, because
    # a formed bond and a reagent are both ordinary chemistry.
    assert "never a defect" in RULES.rule("L1.provenance.skeleton").scope
    assert "not a defect" in RULES.rule("L2.role.contribution").scope


def test_the_engine_surfaces_the_finding_without_changing_the_outcome():
    assessment = assess_reaction(*SUZUKI)
    found = {v.rule: v for v in assessment.verdicts}
    assert found["L1.provenance.skeleton"].kind == "estimate"
    assert found["L1.provenance.skeleton"].data["new_rings"] == 0
    assert found["L2.role.contribution"].kind == "estimate"
    # An estimate can never make a step refuted.
    assert assessment.outcome != "refuted"


def test_a_crashing_coverage_call_becomes_an_error_verdict(monkeypatch):
    def explode(*_args, **_kwargs):
        raise RuntimeError("seeded failure")

    monkeypatch.setattr(skeleton, "coverage", explode)
    assessment = assess_reaction(*AMIDE)
    kinds = {v.rule: v.kind for v in assessment.verdicts}
    assert kinds["L1.provenance.skeleton"] == "error"
    assert kinds["L2.role.contribution"] == "error"
    assert assessment.outcome == "error"
