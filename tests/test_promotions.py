"""Promotion: the one place a rule becomes decisive.

Promotion is the change with the most reach and the least code, so what is
asserted here is mostly that it cannot be faked. A rule may not declare itself
mandatory with a hand-written rate; the bound is recomputed from the recorded
counts at import, and counts that do not license the promotion must break the
import rather than produce a confident rule.

The arithmetic itself lives in `test_ruleset.py`. This module is about the act.
"""

from __future__ import annotations

import json

import pytest

from valence import RULES, assess_molecule, assess_reaction
from valence.promotions import (
    MEASUREMENT_FILE,
    MEASUREMENTS,
    REFERENCE_SET,
    apply,
    measurements,
)
from valence.ruleset import (
    MAX_FALSE_REFUTATION,
    Rule,
    Ruleset,
    false_refutation_bound,
    required_clean_sample,
)
from valence.verdict import Verdict

PROMOTED_IDS = ("L1.balance.deficit", "L2.structure.isolable")

#: A refuting bridgehead alkene, so a promoted rule actually fires.
REFUTED_SPECIES = "C1=C2CCC1CC2"


def _advisory_clone(rule_id: str) -> Rule:
    """The rule as it was declared, before any promotion.

    Built by hand rather than by importing a second copy of the package: the
    `rule` decorator registers into the shared `RULES`, so declaring a throwaway
    rule in a test would leak into every other test's ruleset.
    """
    declared = RULES.rule(rule_id)
    return Rule(
        id=declared.id,
        layer=declared.layer,
        summary=declared.summary,
        scope=declared.scope,
        citation=declared.citation,
        emits=declared.emits,
        check=declared.check,
        subject=declared.subject,
    )


def _fresh() -> Ruleset:
    """Both measured rules as declared, so `apply` can reach either one."""
    fresh = Ruleset()
    for rule_id in PROMOTED_IDS:
        fresh.register(_advisory_clone(rule_id))
    return fresh


def test_both_measured_rules_are_mandatory():
    for rule_id in PROMOTED_IDS:
        assert RULES.rule(rule_id).promotion == "mandatory", rule_id


def test_a_promoted_rule_records_the_counts_its_bound_came_from():
    """A rate with no sample size cannot be checked, so it is not accepted."""
    for rule_id in PROMOTED_IDS:
        promoted = RULES.rule(rule_id)
        assert promoted.sample == MEASUREMENTS[rule_id]["sample"]
        assert promoted.false_refutations == MEASUREMENTS[rule_id]["false_refutations"]
        assert promoted.confidence == 0.95
        assert promoted.reference_set == REFERENCE_SET


def test_the_recorded_bound_is_the_one_the_counts_imply():
    """Not a number someone typed: recomputed from the counts."""
    for rule_id in PROMOTED_IDS:
        promoted = RULES.rule(rule_id)
        expected = false_refutation_bound(
            MEASUREMENTS[rule_id]["false_refutations"], MEASUREMENTS[rule_id]["sample"]
        )
        assert promoted.error_rate == expected
        assert promoted.error_rate <= MAX_FALSE_REFUTATION


# --- the counts against the recorded run -------------------------------------
#
# Every assertion above derives its expectation from MEASUREMENTS, which is the
# claim and not the evidence. These read the shipped measurement instead, so
# inflating a sample or dropping an inconvenient refutation fails here.


def test_the_counts_are_the_ones_the_recorded_run_measured():
    recorded = json.loads(MEASUREMENT_FILE.read_text(encoding="ascii"))["rules"]
    for rule_id in PROMOTED_IDS:
        promoted = RULES.rule(rule_id)
        assert promoted.sample == recorded[rule_id]["examined"], rule_id
        assert promoted.false_refutations == recorded[rule_id]["refutations"], rule_id


def test_the_run_was_made_against_the_ceiling_this_engine_enforces():
    """A run measured against a looser ceiling would not license these rules."""
    recorded = json.loads(MEASUREMENT_FILE.read_text(encoding="ascii"))
    assert recorded["ceiling"] == MAX_FALSE_REFUTATION
    assert recorded["clean_sample_needed"] == required_clean_sample(MAX_FALSE_REFUTATION)
    for rule_id in PROMOTED_IDS:
        assert recorded["rules"][rule_id]["clears_ceiling"] is True, rule_id


def test_the_bound_the_run_recorded_agrees_with_the_one_the_gate_computed():
    """Two independent computations of the same quantity, kept separate.

    The gate recomputes from the counts and never reads the recorded bound, so
    this is a check on the measuring script, not a tautology.
    """
    recorded = json.loads(MEASUREMENT_FILE.read_text(encoding="ascii"))["rules"]
    for rule_id in PROMOTED_IDS:
        assert RULES.rule(rule_id).error_rate == recorded[rule_id]["upper_bound_95"], rule_id


def test_a_measurement_the_run_does_not_cover_cannot_be_promoted(
    monkeypatch: pytest.MonkeyPatch,
):
    monkeypatch.setattr("valence.promotions.MEASURED", ("L1.provenance.atom_map",))
    with pytest.raises(ValueError, match="records no measurement"):
        measurements()


def test_the_measured_rules_still_do_what_was_measured():
    """A promotion is a claim about behaviour, and behaviour has changed before.

    The recorded run's own example, replayed: the rule must still refute it, or
    the measurement describes a rule this engine no longer has.
    """
    recorded = json.loads(MEASUREMENT_FILE.read_text(encoding="ascii"))["rules"]
    examples = recorded["L2.structure.isolable"]["examples"]
    assert examples, "the recorded refutation is the only replayable row there is"
    for example in examples:
        assessment = assess_reaction(example["product"], example["precursors"])
        assert any(v.rule == "L2.structure.isolable" for v in assessment.refutations)


def test_the_reference_set_is_named_precisely_enough_to_repeat():
    for token in ("lowe", "331", "5000", "measure_valence_false_refutation"):
        assert token in REFERENCE_SET, token


def test_counts_that_do_not_clear_the_ceiling_are_refused(monkeypatch: pytest.MonkeyPatch):
    """The gate, not the author, decides. This is the whole point of the module.

    Driven through `apply`, because that is what a bad count would really reach:
    the promotion happens at import, so counts the evidence does not support
    must break the import rather than yield a confidently wrong rule.
    """
    monkeypatch.setitem(
        MEASUREMENTS, "L1.balance.deficit", {"false_refutations": 40, "sample": 5000}
    )
    with pytest.raises(ValueError, match="exceeds the"):
        apply(_fresh())


def test_a_clean_but_small_sample_is_still_refused(monkeypatch: pytest.MonkeyPatch):
    """It is the sample size that decides, not the observed rate.

    406 clean rows - the whole expert partition - bound the rate at 0.0074,
    which does not clear 0.004 however spotless the record.
    """
    monkeypatch.setitem(
        MEASUREMENTS, "L2.structure.isolable", {"false_refutations": 0, "sample": 406}
    )
    with pytest.raises(ValueError, match="748 clean samples"):
        apply(_fresh())


def test_the_rule_stays_advisory_when_the_gate_refuses(monkeypatch: pytest.MonkeyPatch):
    """A refused promotion must leave no trace, not a half-promoted rule."""
    monkeypatch.setitem(
        MEASUREMENTS, "L2.structure.isolable", {"false_refutations": 40, "sample": 5000}
    )
    fresh = _fresh()
    with pytest.raises(ValueError):
        apply(fresh)
    unchanged = fresh.rule("L2.structure.isolable")
    assert unchanged.promotion == "advisory"
    assert unchanged.error_rate is None
    assert unchanged.reference_set is None


def test_a_promotion_takes_on_a_ruleset_that_has_not_had_one():
    """The positive case, so the refusals above are not passing by accident."""
    fresh = _fresh()
    assert fresh.rule("L2.structure.isolable").promotion == "advisory"
    promoted = apply(fresh)
    assert len(promoted) == len(PROMOTED_IDS)
    assert fresh.rule("L2.structure.isolable").promotion == "mandatory"
    assert (
        fresh.rule("L2.structure.isolable").error_rate
        == RULES.rule("L2.structure.isolable").error_rate
    )


def test_applying_twice_is_a_no_op_rather_than_a_second_promotion():
    """Import order must not matter, and a re-import must not re-promote."""
    assert apply() == ()
    for rule_id in PROMOTED_IDS:
        assert RULES.rule(rule_id).promotion == "mandatory"


def test_the_manifest_carries_the_promotion_and_its_evidence():
    manifest = RULES.manifest()
    entries = {entry["id"]: entry for entry in manifest["rules"]}
    for rule_id in PROMOTED_IDS:
        entry = entries[rule_id]
        assert entry["promotion"] == "mandatory"
        assert entry["error_rate"] == RULES.rule(rule_id).error_rate
        assert entry["sample"] == MEASUREMENTS[rule_id]["sample"]
        assert entry["reference_set"] == REFERENCE_SET


def test_every_other_refuting_rule_is_still_advisory():
    """Promotion is per rule and per measurement, never a sweep."""
    advisory = [
        r.id for r in RULES.ordered() if "refutation" in r.emits and r.promotion == "advisory"
    ]
    assert set(advisory).isdisjoint(PROMOTED_IDS)
    for rule_id in advisory:
        assert RULES.rule(rule_id).error_rate is None, rule_id


# --- the measurement travels with the finding --------------------------------


def test_a_refutation_from_a_promoted_rule_carries_its_bound():
    assessment = assess_molecule(REFUTED_SPECIES)
    refutations = assessment.refutations
    assert refutations
    for verdict in refutations:
        assert verdict.error_rate == RULES.rule(verdict.rule).error_rate
        assert verdict.reference_set == REFERENCE_SET


def test_the_bound_reaches_the_payload_a_consumer_records():
    payload = assess_molecule(REFUTED_SPECIES).payload()
    refutations = [v for v in payload["verdicts"] if v["kind"] == "refutation"]
    assert refutations
    assert all(v["error_rate"] is not None for v in refutations)
    assert all(v["reference_set"] == REFERENCE_SET for v in refutations)


def test_an_element_sourcing_refutation_carries_its_bound_too():
    assessment = assess_reaction("Fc1ccccc1", ["c1ccccc1"])
    refutations = [v for v in assessment.refutations if v.rule == "L1.balance.deficit"]
    assert refutations
    assert refutations[0].error_rate == RULES.rule("L1.balance.deficit").error_rate


def test_a_consistency_is_not_stamped_with_a_false_refutation_rate():
    """The rate is about refuting. On anything else it would be meaningless."""
    assessment = assess_molecule("c1ccccc1")
    non_refutations = [v for v in assessment.verdicts if v.kind != "refutation"]
    assert non_refutations
    for verdict in non_refutations:
        assert verdict.error_rate is None, verdict.rule


def test_an_unmeasured_rules_refutation_stays_visibly_unmeasured():
    from valence.engine import _attribute

    unmeasured = RULES.rule("L1.provenance.atom_map")
    assert unmeasured.error_rate is None
    verdict = Verdict(
        rule=unmeasured.id,
        layer=unmeasured.layer,
        kind="refutation",
        claim="c",
        scope="s",
        derivation=("d",),
    )
    assert _attribute(unmeasured, (verdict,))[0].error_rate is None


def test_a_rate_with_no_reference_set_stamps_nothing():
    """A number with no named set behind it is not a measurement.

    `promote` always records both, so only a hand-declared rule can reach this
    state - which is exactly why the engine must not trust one field alone.
    """
    from valence.engine import _attribute

    half_measured = Rule(
        id="T.half.measured",
        layer="L0",
        summary="a rule with a rate and no set",
        scope="none",
        citation="none",
        emits=("refutation",),
        check=lambda *a, **k: [],
        error_rate=0.0001,
    )
    verdict = Verdict(
        rule=half_measured.id,
        layer=half_measured.layer,
        kind="refutation",
        claim="c",
        scope="s",
        derivation=("d",),
    )
    stamped = _attribute(half_measured, (verdict,))[0]
    assert stamped.error_rate is None
    assert stamped.reference_set is None


def test_a_verdict_that_already_carries_a_rate_is_not_overwritten():
    from valence.engine import _attribute

    measured = RULES.rule("L2.structure.isolable")
    verdict = Verdict(
        rule=measured.id,
        layer=measured.layer,
        kind="refutation",
        claim="c",
        scope="s",
        derivation=("d",),
        error_rate=0.001,
        reference_set="its own, more specific set",
    )
    stamped = _attribute(measured, (verdict,))[0]
    assert stamped.error_rate == 0.001
    assert stamped.reference_set == "its own, more specific set"


# --- what promotion does not change -----------------------------------------


def test_promotion_does_not_change_the_outcome_of_any_assessment():
    """Adjudication never reads the promotion state; a refutation already decided."""
    assert assess_molecule(REFUTED_SPECIES).outcome == "refuted"
    assert assess_molecule("c1ccccc1").outcome != "refuted"
    assert assess_reaction("Fc1ccccc1", ["c1ccccc1"]).outcome == "refuted"


def test_feasibility_is_still_unresolved_for_a_mandatory_rule():
    """Mandatory is about false refutation, not about experimental truth."""
    assert assess_molecule(REFUTED_SPECIES).feasibility == "unresolved"
    assert assess_reaction("Fc1ccccc1", ["c1ccccc1"]).feasibility == "unresolved"
