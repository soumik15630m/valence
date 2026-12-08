"""Registry hygiene and the promotion gate.

The audit is asserted here rather than hoped for: every registered rule must be
observed firing by some test in this suite, and a refuting rule may not become
mandatory without a measurement.
"""

from __future__ import annotations

import pytest

import valence  # noqa: F401  (import registers every layer's rules)
from valence.conformal import check_conformal
from valence.conservation import (
    check_charge,
    check_closure,
    check_deficit,
    check_mapped_provenance,
    check_redox,
)
from valence.mechanism import check_mechanism
from valence.reactivity import check_group_delta, check_selectivity
from valence.ruleset import (
    MAX_FALSE_REFUTATION,
    RULES,
    Rule,
    Ruleset,
    audit,
    rule,
)
from valence.structure import check_isolable

#: Each registered rule paired with a call that makes it produce a verdict.
EXERCISE = {
    "L1.balance.deficit": lambda: check_deficit("Fc1ccccc1", ("c1ccccc1",)),
    "L1.balance.closure": lambda: check_closure("CCOC(C)=O", ("CCO", "CC(=O)O")),
    "L1.redox.electrons": lambda: check_redox("CC(O)c1ccccc1", ("CC(=O)c1ccccc1",)),
    "L1.charge.net": lambda: check_charge("CC(=O)[O-]", ("CC(=O)O",)),
    "L1.provenance.atom_map": lambda: check_mapped_provenance(
        "CC", ("C", "C"), mapped_reaction="[CH4:1].[CH4:2]>>[CH3:1][CH3:2]"
    ),
    "L2.structure.isolable": lambda: check_isolable("C1=CC=C1", ("C=CC=C",)),
    "L2.transformation.group_delta": lambda: check_group_delta("CCOC(C)=O", ("CCO", "CC(=O)O")),
    "L2.selectivity.obligation": lambda: check_selectivity("CCOC(C)=O", ("CCO", "CC(=O)Cl")),
    "L3.mechanism.elementary_path": lambda: check_mechanism("CCOc1ccccc1", ("Oc1ccccc1", "CCBr")),
    "L5.conformal.feasibility": lambda: check_conformal("CCO", ("CC",)),
}


def test_every_registered_rule_is_exercised():
    assert set(RULES.ids()) == set(EXERCISE), "a rule with no exercise is dead code"


def test_the_registry_audit_is_clean():
    fired = [rule_id for rule_id, call in EXERCISE.items() if call()]
    report = audit(RULES, fired=fired, tested=EXERCISE)
    assert report.clean, report


def test_every_rule_carries_a_citation_and_a_scope():
    for entry in RULES.ordered():
        assert entry.citation.strip(), entry.id
        assert entry.scope.strip(), entry.id
        assert len(entry.scope) > 40, f"{entry.id} scope is too thin to be meaningful"


def test_no_refuting_rule_is_mandatory_before_measurement():
    for entry in RULES.ordered():
        if "refutation" in entry.emits:
            assert entry.promotion == "advisory", entry.id
            assert entry.error_rate is None, entry.id


def test_evaluation_order_is_deterministic():
    assert [r.id for r in RULES.ordered()] == [r.id for r in RULES.ordered()]
    assert [r.layer for r in RULES.ordered()] == sorted(r.layer for r in RULES.ordered())


def test_the_manifest_is_content_addressed():
    first, second = RULES.manifest(), RULES.manifest()
    assert first["ruleset_digest"] == second["ruleset_digest"]
    assert len(first["rules"]) == len(RULES)


def _spare(**overrides):
    base = dict(
        id="X.test.rule",
        layer="L1",
        summary="s",
        scope="a scope statement",
        citation="c",
        emits=("refutation",),
        check=lambda *a, **k: [],
    )
    base.update(overrides)
    return Rule(**base)  # type: ignore[arg-type]


def test_a_rule_needs_a_citation():
    with pytest.raises(ValueError):
        _spare(citation="  ")


def test_a_rule_needs_a_scope():
    with pytest.raises(ValueError):
        _spare(scope="")


def test_a_rule_names_a_known_layer():
    with pytest.raises(ValueError):
        _spare(layer="L9")


def test_a_mandatory_refuting_rule_needs_a_measurement():
    with pytest.raises(ValueError):
        _spare(promotion="mandatory")
    assert _spare(promotion="mandatory", error_rate=0.001, reference_set="ref")


def test_promotion_refuses_a_rule_above_the_false_refutation_ceiling():
    shelf = Ruleset("test")
    shelf.register(_spare())
    with pytest.raises(ValueError) as caught:
        shelf.promote("X.test.rule", error_rate=MAX_FALSE_REFUTATION * 2, reference_set="ref")
    assert "stays advisory" in str(caught.value)
    assert shelf.rule("X.test.rule").promotion == "advisory"


def test_promotion_records_the_measurement():
    shelf = Ruleset("test")
    shelf.register(_spare())
    promoted = shelf.promote("X.test.rule", error_rate=0.001, reference_set="ref")
    assert promoted.promotion == "mandatory"
    assert promoted.error_rate == 0.001
    assert shelf.rule("X.test.rule").reference_set == "ref"


def test_duplicate_registration_is_refused():
    shelf = Ruleset("test")
    shelf.register(_spare())
    with pytest.raises(ValueError):
        shelf.register(_spare())


def test_the_decorator_registers_into_the_default_ruleset():
    before = len(RULES)

    @rule(
        id="X.decorated",
        layer="L1",
        summary="s",
        scope="a scope statement long enough",
        citation="c",
        emits=("unknown",),
    )
    def _check(product, precursors, **kwargs):
        return []

    assert len(RULES) == before + 1
    assert "X.decorated" in RULES
    del RULES._rules["X.decorated"]
