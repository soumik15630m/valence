"""Registry hygiene and the promotion gate.

The audit is asserted here rather than hoped for: every registered rule must be
observed firing by some test in this suite, and a refuting rule may not become
mandatory without a measurement.
"""

from __future__ import annotations

import pytest

import valence  # noqa: F401  (import registers every layer's rules)
from valence.l1_conservation.balance import (
    check_charge,
    check_closure,
    check_deficit,
    check_mapped_provenance,
    check_redox,
)
from valence.l1_conservation.skeleton import check_roles, check_skeleton
from valence.l2_reactivity.polarity import check_polar_pair
from valence.l2_reactivity.structure import check_isolable
from valence.l2_reactivity.transformation import check_group_delta, check_selectivity
from valence.l3_mechanism.mixture import check_mixture
from valence.l3_mechanism.search import check_mechanism
from valence.l4_physical.energetics import check_frontier_gap, check_reaction_energy
from valence.l5_learned.conformal import check_conformal
from valence.ruleset import (
    MAX_FALSE_REFUTATION,
    RULES,
    Rule,
    Ruleset,
    _binomial_cdf,
    audit,
    false_refutation_bound,
    required_clean_sample,
    rule,
)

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
    "L2.reactivity.polar_pair": lambda: check_polar_pair(
        "CCOc1ccccc1",
        ("Oc1ccccc1", "CCBr"),
        mapped_reaction=(
            "[OH:1][c:2]1[cH:3][cH:4][cH:5][cH:6][cH:7]1.[CH3:8][CH2:9][Br:10]"
            ">>[CH3:8][CH2:9][O:1][c:2]1[cH:3][cH:4][cH:5][cH:6][cH:7]1"
        ),
    ),
    "L2.transformation.group_delta": lambda: check_group_delta("CCOC(C)=O", ("CCO", "CC(=O)O")),
    "L2.selectivity.obligation": lambda: check_selectivity("CCOC(C)=O", ("CCO", "CC(=O)Cl")),
    "L1.provenance.skeleton": lambda: check_skeleton("CC(=O)Nc1ccccc1", ("CC(=O)O", "Nc1ccccc1")),
    "L2.role.contribution": lambda: check_roles(
        "CC(=O)Nc1ccccc1", ("CC(=O)Cl", "Nc1ccccc1", "CCN(CC)CC")
    ),
    "L3.mechanism.elementary_path": lambda: check_mechanism("CCOc1ccccc1", ("Oc1ccccc1", "CCBr")),
    "L3.mixture.reactive_pair": lambda: check_mixture(["CO", "CCBr"]),
    "L5.conformal.feasibility": lambda: check_conformal("CCO", ("CC",)),
    # L4 reaches an external program, so these are the cheapest calls that
    # still produce a verdict: an unbalanced equation is declined before any
    # calculation starts, and a two-atom species is the smallest real one.
    "L4.energetics.reaction_energy": lambda: check_reaction_energy("CCOC(C)=O", ("CCO", "CC(=O)O")),
    "L4.stability.frontier_gap": lambda: check_frontier_gap("CO", ()),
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


def test_no_refuting_rule_is_mandatory_without_a_measurement_that_licenses_it():
    """Two rules are mandatory now. The invariant is what made them so.

    This test used to assert that none was, which was true until the false
    refutation rate of these two was measured. What it was really protecting -
    that nobody can declare a rule decisive without evidence - is asserted
    directly here instead, and now covers the rules that passed.
    """
    for entry in RULES.ordered():
        if "refutation" not in entry.emits:
            continue
        if entry.promotion == "advisory":
            assert entry.error_rate is None, entry.id
            assert entry.sample is None, entry.id
            continue
        assert entry.promotion == "mandatory", entry.id
        assert entry.sample is not None and entry.false_refutations is not None, entry.id
        assert entry.reference_set and entry.reference_set.strip(), entry.id
        assert entry.error_rate == false_refutation_bound(
            entry.false_refutations, entry.sample, confidence=entry.confidence
        ), entry.id
        assert entry.error_rate <= MAX_FALSE_REFUTATION, entry.id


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
    with pytest.raises(ValueError):
        # A rate with no sample size behind it cannot be checked.
        _spare(promotion="mandatory", error_rate=0.001, reference_set="ref")
    assert _spare(
        promotion="mandatory",
        error_rate=0.001,
        reference_set="ref",
        false_refutations=0,
        sample=1000,
    )


def test_promotion_refuses_a_rule_above_the_false_refutation_ceiling():
    shelf = Ruleset("test")
    shelf.register(_spare())
    with pytest.raises(ValueError) as caught:
        shelf.promote("X.test.rule", false_refutations=5, sample=1000, reference_set="ref")
    assert "stays advisory" in str(caught.value)
    assert shelf.rule("X.test.rule").promotion == "advisory"


def test_promotion_reads_the_bound_not_the_observed_rate():
    """Zero observed failures in 406 samples is not a rate below the ceiling."""
    shelf = Ruleset("test")
    shelf.register(_spare())
    with pytest.raises(ValueError) as caught:
        shelf.promote("X.test.rule", false_refutations=0, sample=406, reference_set="ref")
    assert "748 clean samples are needed" in str(caught.value)
    assert shelf.rule("X.test.rule").promotion == "advisory"


def test_promotion_records_the_bound_and_the_counts_it_came_from():
    shelf = Ruleset("test")
    shelf.register(_spare())
    promoted = shelf.promote("X.test.rule", false_refutations=0, sample=1000, reference_set="ref")
    assert promoted.promotion == "mandatory"
    assert promoted.error_rate == pytest.approx(0.00299, abs=1e-5)
    assert (promoted.false_refutations, promoted.sample, promoted.confidence) == (0, 1000, 0.95)
    assert shelf.rule("X.test.rule").reference_set == "ref"
    assert promoted.payload()["sample"] == 1000


def test_the_exact_bound_is_above_the_observed_rate_and_monotone():
    assert false_refutation_bound(0, 406) == pytest.approx(0.00735, abs=1e-5)
    assert false_refutation_bound(2, 500) == pytest.approx(0.01254, abs=1e-5)
    # More samples with the same count can only tighten the bound.
    for count in (0, 1, 5):
        tighter = [false_refutation_bound(count, n) for n in (200, 400, 800, 1600)]
        assert tighter == sorted(tighter, reverse=True)
        assert all(b >= count / n for b, n in zip(tighter, (200, 400, 800, 1600), strict=True))


def test_the_bound_agrees_with_the_closed_form_where_one_exists():
    # k = 0 has the exact closed form 1 - alpha ** (1 / n); the bisection branch
    # must agree with it at k = 1 in the limit of the same CDF.
    for n in (10, 97, 406):
        assert false_refutation_bound(0, n) == pytest.approx(1.0 - 0.05 ** (1.0 / n), abs=1e-12)
        assert _binomial_cdf(1, n, false_refutation_bound(1, n)) == pytest.approx(0.05, abs=1e-6)


def test_the_required_clean_sample_is_the_smallest_that_clears_the_ceiling():
    needed = required_clean_sample(MAX_FALSE_REFUTATION)
    assert needed == 748
    assert false_refutation_bound(0, needed) <= MAX_FALSE_REFUTATION
    assert false_refutation_bound(0, needed - 1) > MAX_FALSE_REFUTATION


@pytest.mark.parametrize(
    "args",
    [(0, 0), (-1, 10), (11, 10)],
)
def test_an_impossible_count_is_refused(args):
    with pytest.raises(ValueError):
        false_refutation_bound(*args)


def test_an_unusable_confidence_is_refused():
    with pytest.raises(ValueError):
        false_refutation_bound(0, 10, confidence=1.0)
    with pytest.raises(ValueError):
        false_refutation_bound(0, 10, confidence=0.4)
    with pytest.raises(ValueError):
        required_clean_sample(0.0)


def test_a_wholly_failing_sample_bounds_at_one():
    assert false_refutation_bound(10, 10) == 1.0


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
