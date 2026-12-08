"""The verdict algebra. These invariants are the whole basis of the hybrid."""

from __future__ import annotations

import pytest

from valence.verdict import (
    BOUNDARY_VERSION,
    Coverage,
    Verdict,
    adjudicate,
    digest,
)

SCOPE = "test scope"


def _verdict(kind, rule="R", **kwargs):
    extra = {"derivation": ("because",)} if kind == "refutation" else {}
    return Verdict(rule=rule, layer="L1", kind=kind, claim="c", scope=SCOPE, **extra, **kwargs)


def _coverage(n=1):
    return Coverage(layers_run=("L1",), layers_applicable=("L1",), rules_evaluated=n,
                    rules_applicable=n)


def test_a_refutation_must_carry_its_derivation():
    with pytest.raises(ValueError):
        Verdict(rule="R", layer="L1", kind="refutation", claim="c", scope=SCOPE)


def test_a_conformal_verdict_requires_alpha_and_a_calibration_set():
    with pytest.raises(ValueError):
        Verdict(rule="R", layer="L5", kind="conformal", claim="c", scope=SCOPE, alpha=0.1)
    with pytest.raises(ValueError):
        Verdict(rule="R", layer="L5", kind="conformal", claim="c", scope=SCOPE,
                calibration_ref="abc")


def test_only_a_conformal_verdict_may_carry_alpha():
    with pytest.raises(ValueError):
        Verdict(rule="R", layer="L1", kind="consistency", claim="c", scope=SCOPE, alpha=0.1)


def test_an_unknown_kind_is_rejected():
    with pytest.raises(ValueError):
        Verdict(rule="R", layer="L1", kind="plausible", claim="c", scope=SCOPE)  # type: ignore[arg-type]


def test_refutation_decides_the_outcome():
    result = adjudicate({}, (_verdict("refutation"),), _coverage(), "v")
    assert result.outcome == "refuted"


def test_accumulated_consistency_never_outvotes_one_refutation():
    verdicts = tuple(_verdict("consistency", rule=f"C{i}") for i in range(20))
    verdicts += (_verdict("refutation", rule="R"),)
    result = adjudicate({}, verdicts, _coverage(21), "v")
    assert result.outcome == "refuted"
    assert len(result.refutations) == 1


def test_consistency_alone_is_consistent_not_proof():
    result = adjudicate({}, (_verdict("consistency"),), _coverage(), "v")
    assert result.outcome == "consistent"
    assert "Consistency is never proof" in result.payload()["interpretation"]


def test_an_error_is_not_averaged_away_by_support():
    verdicts = (_verdict("consistency", rule="C"), _verdict("error", rule="E"))
    result = adjudicate({}, verdicts, _coverage(2), "v")
    assert result.outcome == "error"


def test_no_verdicts_means_unknown():
    result = adjudicate({}, (), _coverage(0), "v")
    assert result.outcome == "unknown"


def test_feasibility_is_always_unresolved():
    result = adjudicate({}, (_verdict("consistency"),), _coverage(), "v")
    assert result.feasibility == "unresolved"
    assert result.payload()["chemical_feasibility"] == "unresolved"


def test_learned_rejection_is_ignored_without_a_caller_alpha():
    learned = _verdict("conformal", rule="L", alpha=0.05, calibration_ref="cal")
    result = adjudicate({}, (_verdict("consistency"), learned), _coverage(2), "v")
    assert result.outcome == "consistent"
    assert result.conformal_rejections == (learned,)
    assert learned not in result.verdicts


def test_learned_rejection_never_reaches_refuted():
    learned = _verdict("conformal", rule="L", alpha=0.05, calibration_ref="cal")
    result = adjudicate({}, (learned,), _coverage(1), "v", conformal_alpha=0.1)
    assert result.outcome == "unknown"
    assert result.refutations == ()


def test_learned_rejection_is_reversible_by_tightening_alpha():
    learned = _verdict("conformal", rule="L", alpha=0.2, calibration_ref="cal")
    strict = adjudicate({}, (_verdict("consistency"), learned), _coverage(2), "v",
                        conformal_alpha=0.1)
    loose = adjudicate({}, (_verdict("consistency"), learned), _coverage(2), "v",
                       conformal_alpha=0.5)
    assert strict.outcome == "consistent"
    assert loose.outcome == "unknown"


def test_rejected_candidates_are_always_reported():
    learned = _verdict("conformal", rule="L", alpha=0.05, calibration_ref="cal")
    result = adjudicate({}, (learned,), _coverage(1), "v")
    assert result.payload()["conformal_rejections"][0]["rule"] == "L"


def test_scope_travels_with_every_verdict():
    payload = _verdict("refutation").payload()
    assert payload["scope"] == SCOPE
    assert payload["force"].startswith("Inconsistent with the cited rule")


def test_coverage_reports_the_examined_fraction():
    coverage = Coverage(layers_run=("L1",), layers_applicable=("L1",), rules_evaluated=4,
                        rules_applicable=1)
    assert coverage.payload()["examined_fraction"] == 0.25


def test_envelope_is_content_addressed():
    result = adjudicate({"a": 1}, (_verdict("consistency"),), _coverage(), "v")
    envelope = result.envelope()
    assert envelope["assessment_digest"] == digest(envelope["assessment"])
    assert envelope["assessment"]["boundary_version"] == BOUNDARY_VERSION


def test_digest_is_order_independent_for_mappings():
    assert digest({"a": 1, "b": 2}) == digest({"b": 2, "a": 1})
