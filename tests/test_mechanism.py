"""L3: elementary steps and mechanism search.

The governing invariant is tested first and repeatedly: not finding a mechanism
must never become a refutation.
"""

from __future__ import annotations

import pytest
from rdkit import Chem

from valence.engine import assess_reaction
from valence.l3_mechanism.search import (
    MECHANISM_SCOPE,
    STEP_INDEX,
    STEPS,
    _reaction,
    apply_step,
    check_mechanism,
    search_mechanism,
)

# Transformations the encoded polar library should express.
EXPRESSIBLE = {
    "o_alkylation": ("CCOc1ccccc1", ("Oc1ccccc1", "CCBr")),
    "s_alkylation": ("CSc1ccccc1", ("Sc1ccccc1", "CI")),
    "n_alkylation": ("CNc1ccccc1", ("Nc1ccccc1", "CI")),
    "williamson_ether": ("CCOC", ("CCO", "CI")),
    "e2_elimination": ("C=CC", ("CC(C)Br",)),
    "amide_coupling": ("CNC(C)=O", ("CC(=O)O", "CN")),
    "aldol_addition": ("CC(=O)CC(O)c1ccccc1", ("CC(C)=O", "O=Cc1ccccc1")),
    "diels_alder": ("C1=CCCCC1", ("C=CC=C", "C=C")),
}

# Families the library does not encode. These must come back unknown.
NOT_ENCODED = {
    "suzuki_coupling": ("Cc1ccccc1-c1ccccc1", ("Cc1ccccc1Br", "OB(O)c1ccccc1")),
    "arene_hydrogenation": ("C1CCCCC1", ("c1ccccc1",)),
}


@pytest.mark.parametrize("name", sorted(STEP_INDEX))
def test_every_elementary_step_parses(name):
    assert _reaction(STEP_INDEX[name].smarts) is not None


@pytest.mark.parametrize("name", sorted(STEP_INDEX))
def test_every_elementary_step_declares_a_family_and_citation(name):
    step = STEP_INDEX[name]
    assert step.family
    assert step.citation


def test_step_products_are_chemically_valid():
    """A step whose product cannot be sanitised is not an elementary step.

    The charge bookkeeping is the trap here: a nucleophile that keeps its
    negative charge after forming a bond gives an over-valent atom.
    """
    probes = {
        "deprotonate_heteroatom": ("Oc1ccccc1",),
        "deprotonate_nitrogen": ("Nc1ccccc1",),
        "protonate_anion": ("[O-]c1ccccc1",),
        "sn2_at_sp3_carbon": ("[O-]c1ccccc1", "CCBr"),
        "nucleophilic_addition_to_carbonyl": ("[O-]C", "CC=O"),
        "collapse_tetrahedral_losing_oxygen": ("COC(C)[O-]",),
        "ionise_leaving_group": ("CC(C)(C)Br",),
        "capture_carbocation": ("C[C+](C)C", "[O-]C"),
        "keto_enol_tautomerisation": ("CC(C)=O",),
        "e2_elimination": ("CC(C)Br",),
        "deprotonate_alpha_to_carbonyl": ("CC(C)=O",),
        "carbanion_addition_to_carbonyl": ("[CH2-]C(C)=O", "O=Cc1ccccc1"),
        "diels_alder": ("C=CC=C", "C=C"),
    }
    assert set(probes) == set(STEP_INDEX), "every step needs a probe"
    for name, pool in probes.items():
        outcomes = apply_step(STEP_INDEX[name], pool)
        assert outcomes, f"{name} produced nothing on {pool}"
        for outcome in outcomes:
            for smiles in outcome:
                mol = Chem.MolFromSmiles(smiles)
                assert mol is not None, f"{name} produced unparseable {smiles}"


def test_sn2_neutralises_the_nucleophile():
    assert apply_step(STEP_INDEX["sn2_at_sp3_carbon"], ("[O-]c1ccccc1", "CCBr")) == [
        ("CCOc1ccccc1", "[Br-]")
    ]


@pytest.mark.parametrize("label", sorted(EXPRESSIBLE))
def test_encoded_chemistry_is_expressible(label):
    product, precursors = EXPRESSIBLE[label]
    result = search_mechanism(product, precursors)
    assert result["status"] == "found", (label, result)
    assert result["mechanism"]["steps"]
    assert result["mechanism"]["citations"]


def test_amide_coupling_recovers_the_textbook_sequence():
    result = search_mechanism("CNC(C)=O", ("CC(=O)O", "CN"))
    assert result["mechanism"]["steps"] == [
        "deprotonate_nitrogen",
        "nucleophilic_addition_to_carbonyl",
        "collapse_tetrahedral_losing_oxygen",
    ]


@pytest.mark.parametrize("label", sorted(NOT_ENCODED))
def test_unencoded_families_report_unknown_and_never_refute(label):
    product, precursors = NOT_ENCODED[label]
    result = search_mechanism(product, precursors)
    assert result["status"] in ("not_found", "exhausted")
    verdicts = check_mechanism(product, precursors)
    assert [v.kind for v in verdicts] == ["unknown"]
    assert "no conclusion follows" in verdicts[0].claim


def test_a_missing_mechanism_does_not_refute_the_assessment():
    result = assess_reaction("Cc1ccccc1-c1ccccc1", ("Cc1ccccc1Br", "OB(O)c1ccccc1"))
    assert result.outcome != "refuted"
    assert "L3.mechanism.elementary_path" not in {v.rule for v in result.refutations}


def test_the_mechanism_rule_can_only_emit_consistency_or_unknown():
    from valence.ruleset import RULES

    assert set(RULES.rule("L3.mechanism.elementary_path").emits) == {"consistency", "unknown"}


def test_a_product_already_present_is_reported_as_trivial():
    result = search_mechanism("CCO", ("CCO", "CI"))
    assert result["status"] == "trivial"


def test_the_budget_is_reported_when_nothing_is_found():
    result = search_mechanism("C1CCCCC1", ("c1ccccc1",), max_depth=2, max_states=50)
    assert result["budget"] == {"max_depth": 2, "max_states": 50}


def test_search_is_deterministic():
    first = search_mechanism("CCOc1ccccc1", ("Oc1ccccc1", "CCBr"))
    second = search_mechanism("CCOc1ccccc1", ("Oc1ccccc1", "CCBr"))
    assert first["mechanism"]["steps"] == second["mechanism"]["steps"]


def test_an_uninterpretable_input_degrades_to_unknown():
    assert check_mechanism("not_a_molecule", ("CCO",))[0].kind == "unknown"


def test_the_library_covers_more_than_one_family_slot():
    assert {s.family for s in STEPS} == {"polar", "pericyclic"}, (
        "the encoded families are listed in the rule scope; update it if this changes"
    )
    assert "Organometallic and radical families are not encoded" in MECHANISM_SCOPE
