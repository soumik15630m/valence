"""Species put together, with no transformation claimed and no conditions.

The expectations here are chemical, not observational: each pairing below is a
textbook bimolecular step, and each non-pairing is a pair with no electrophile
for the nucleophile to reach. Nothing in this file was derived by running the
code and recording what came out.

The governing obligation is the same one L3's mechanism search carries. A
pairing says the components are not independent under the encoded library; it
never says the mixture reacts, because no barrier is computed and no conditions
are supplied. The rule may not refute, and that is asserted.
"""

from __future__ import annotations

import pytest

from valence import assess_mixture
from valence.l0_perception.species import ChemistryError
from valence.l3_mechanism.mixture import check_mixture, protonation_states, reactive_pairs
from valence.ruleset import OPTIONAL_LAYERS, RULES

METHANOL = "CO"
METHOXIDE = "C[O-]"
BROMOETHANE = "CCBr"
ACETALDEHYDE = "CC=O"
ETHANOL = "CCO"
ETHANE = "CC"
BENZENE = "c1ccccc1"
CYCLOBUTADIENE = "C1=CC=C1"
BROMOETHANOL = "OCCBr"

# Each pair is coupled by one encoded step, named from the chemistry.
COUPLED = {
    "methoxide displaces bromide": ([METHOXIDE, BROMOETHANE], "sn2_at_sp3_carbon"),
    "methanol displaces bromide": ([METHANOL, BROMOETHANE], "sn2_at_sp3_carbon"),
    "methanol adds to a carbonyl": (
        [METHANOL, ACETALDEHYDE],
        "nucleophilic_addition_to_carbonyl",
    ),
}

# No electrophile for a nucleophile to reach, so no encoded step couples them.
UNCOUPLED = {
    "two alkanes": [ETHANE, "CCC"],
    "an alkane and an arene": [ETHANE, BENZENE],
    "two alcohols": [METHANOL, ETHANOL],
}


def pairs_found(assessment):
    return [
        verdict.data
        for verdict in assessment.verdicts
        if verdict.rule == "L3.mixture.reactive_pair" and verdict.data.get("step")
    ]


@pytest.mark.parametrize("name", sorted(COUPLED))
def test_a_coupled_pair_is_reported_as_an_open_question(name):
    components, step = COUPLED[name]
    assessment = assess_mixture(components)
    found = pairs_found(assessment)
    assert [p["step"] for p in found] == [step]
    verdict = next(
        v
        for v in assessment.verdicts
        if v.rule == "L3.mixture.reactive_pair" and v.data.get("step")
    )
    assert verdict.kind == "unknown", "a pairing is an open question, never a finding"
    assert verdict.derivation
    assert "conditions" in verdict.scope


def test_a_neutral_nucleophile_is_reached_by_free_proton_transfer():
    """Methanol is methoxide one free proton transfer away, and the encoded
    bimolecular steps are written with the anion."""
    assert METHOXIDE in protonation_states(METHANOL)
    [pair] = reactive_pairs([METHANOL, BROMOETHANE])
    assert pair["via"] == [METHOXIDE]
    # The anion as given needs no proton transfer to get there.
    [direct] = reactive_pairs([METHOXIDE, BROMOETHANE])
    assert direct["via"] == []


@pytest.mark.parametrize("name", sorted(UNCOUPLED))
def test_an_uncoupled_pair_reports_no_pairing_and_claims_nothing(name):
    assessment = assess_mixture(UNCOUPLED[name])
    assert pairs_found(assessment) == []
    verdict = next(v for v in assessment.verdicts if v.rule == "L3.mixture.reactive_pair")
    assert verdict.kind == "unknown"
    assert "not a finding that the mixture is inert" in verdict.claim
    assert not assessment.refutations


def test_the_mixture_rule_cannot_refute():
    """Declared, so that a future edit adding a refutation fails here first."""
    assert "refutation" not in RULES.rule("L3.mixture.reactive_pair").emits
    for components, _step in COUPLED.values():
        assert not assess_mixture(components).refutations


def test_a_component_that_cannot_exist_refutes_the_mixture():
    """Refutation reaches a mixture through the species rules, not the pair rule."""
    assessment = assess_mixture([CYCLOBUTADIENE, BENZENE])
    assert assessment.outcome == "refuted"
    refutations = assessment.refutations
    assert refutations
    assert all(v.rule == "L2.structure.isolable" for v in refutations)
    assert any(v.data.get("smiles") == CYCLOBUTADIENE for v in refutations)


def test_the_order_of_the_components_does_not_change_the_finding():
    forward = reactive_pairs([METHANOL, BROMOETHANE])
    backward = reactive_pairs([BROMOETHANE, METHANOL])
    assert forward == backward


def test_a_component_is_never_paired_with_itself():
    """2-bromoethanol carries both halves of an SN2 and would pair with a second
    copy of itself if distinctness were not enforced. One component reacting
    with itself is outside the rule's scope, and the scope says so."""
    assert reactive_pairs([BROMOETHANOL, BROMOETHANOL]) == []
    assert reactive_pairs([METHANOL, METHANOL]) == []
    assert "reacting with itself is " in RULES.rule("L3.mixture.reactive_pair").scope


def test_one_component_is_refused_and_points_at_the_molecule_entry_point():
    with pytest.raises(ValueError, match="assess_molecule"):
        assess_mixture([METHANOL])


def test_a_pool_past_the_declared_budget_is_an_error_and_never_a_pass():
    """Thirteen components, one past the budget of twelve. The counts are
    written out rather than read from the module, so raising the budget fails
    here instead of quietly moving the test with it."""
    verdicts = check_mixture([BENZENE] * 13)
    assert [v.kind for v in verdicts] == ["error"]
    assert "13" in verdicts[0].claim
    assert [v.kind for v in check_mixture([BENZENE] * 12)] == ["unknown"]


def test_an_unperceivable_component_is_an_error_and_never_a_pass():
    verdicts = check_mixture(["not a molecule", BENZENE])
    assert [v.kind for v in verdicts] == ["error"]
    with pytest.raises(ChemistryError):
        assess_mixture(["not a molecule", BENZENE])


def test_coverage_counts_the_species_and_mixture_rules_that_ran():
    assessment = assess_mixture([METHANOL, BROMOETHANE])
    expected = RULES.selected(subjects=("species", "mixture"))
    assert assessment.coverage.rules_evaluated == len(expected)
    # Through `selected`, so an optional layer is excluded here as everywhere
    # else; counting `by_subject` would have reported rules that did not run.
    assert all(r.layer not in OPTIONAL_LAYERS for r in expected)
    assert "L3" in assessment.coverage.layers_run


def test_a_mixture_claims_no_feasibility_and_records_that_it_had_no_conditions():
    assessment = assess_mixture([METHANOL, BROMOETHANE])
    assert assessment.feasibility == "unresolved"
    assert assessment.subject["conditions_supplied"] is False
    assert len(assessment.subject["components"]) == 2
