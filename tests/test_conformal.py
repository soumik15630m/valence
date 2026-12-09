"""L5: the coverage guarantee, and the guards on who may reject.

The guarantee is only worth what it measures, so the central test here is an
empirical one: calibrate at alpha, then count how often correct candidates are
actually rejected.
"""

from __future__ import annotations

import random

import pytest

from valence.l5_learned.conformal import (
    Calibration,
    CalibrationError,
    check_conformal,
    empirical_rejection_rate,
    rejects,
)
from valence.verdict import Coverage, adjudicate


def _calibration(scores, *, failures=True, name="cal"):
    return Calibration(
        name=name,
        scores=tuple(scores),
        provenance="synthetic held-out scores for test purposes",
        contains_measured_failures=failures,
    )


def test_a_calibration_set_needs_scores():
    with pytest.raises(CalibrationError):
        _calibration([])


def test_a_calibration_set_needs_provenance():
    with pytest.raises(CalibrationError):
        Calibration(name="c", scores=(1.0,), provenance="  ", contains_measured_failures=True)


def test_non_finite_scores_are_rejected():
    with pytest.raises(CalibrationError):
        _calibration([1.0, float("inf")])


def test_scores_are_stored_sorted_and_the_ref_is_stable():
    first = _calibration([3.0, 1.0, 2.0])
    second = _calibration([1.0, 2.0, 3.0])
    assert first.scores == (1.0, 2.0, 3.0)
    assert first.ref == second.ref


def test_a_different_set_has_a_different_ref():
    assert _calibration([1.0, 2.0]).ref != _calibration([1.0, 3.0]).ref


def test_alpha_must_be_a_probability():
    calibration = _calibration([float(i) for i in range(100)])
    for bad in (0.0, 1.0, -0.1, 2.0):
        with pytest.raises(CalibrationError):
            calibration.threshold(bad)


def test_an_alpha_too_tight_for_the_set_size_is_refused():
    calibration = _calibration([1.0, 2.0, 3.0])
    assert calibration.smallest_alpha() == pytest.approx(0.25)
    with pytest.raises(CalibrationError):
        calibration.threshold(0.01)


def test_the_threshold_tightens_as_alpha_grows():
    calibration = _calibration([float(i) for i in range(100)])
    assert calibration.threshold(0.5) < calibration.threshold(0.1)


def test_a_success_only_calibration_set_cannot_reject():
    calibration = _calibration([float(i) for i in range(100)], failures=False)
    with pytest.raises(CalibrationError) as caught:
        rejects(calibration, 1000.0, 0.1)
    assert "no measured failures" in str(caught.value)


def test_a_set_with_measured_failures_may_reject():
    calibration = _calibration([float(i) for i in range(100)])
    assert rejects(calibration, 1000.0, 0.1) is True
    assert rejects(calibration, 0.0, 0.1) is False


@pytest.mark.parametrize("alpha", [0.05, 0.1, 0.2])
def test_empirical_rejection_rate_respects_the_stated_alpha(alpha):
    """The guarantee, measured rather than asserted."""
    rng = random.Random(11)
    population = [rng.gauss(0.0, 1.0) for _ in range(4000)]
    calibration = _calibration(population[:2000])
    measured = empirical_rejection_rate(calibration, population[2000:], alpha)
    # Finite-sample conformal coverage allows a small overshoot; a gross breach
    # would mean the threshold arithmetic is wrong.
    assert measured <= alpha + 0.03, (alpha, measured)


def test_empirical_rate_needs_held_out_scores():
    with pytest.raises(CalibrationError):
        empirical_rejection_rate(_calibration([1.0, 2.0]), [], 0.5)


def test_the_rule_makes_no_finding_without_a_calibration_set():
    verdicts = check_conformal("CCO", ("CC",))
    assert [v.kind for v in verdicts] == ["unknown"]


def test_the_rule_makes_no_finding_inside_the_prediction_set():
    calibration = _calibration([float(i) for i in range(100)])
    verdicts = check_conformal(
        "CCO", ("CC",), calibration=calibration, nonconformity=1.0, alpha=0.1
    )
    assert verdicts[0].kind == "unknown"


def test_the_rule_emits_a_conformal_verdict_outside_the_set():
    calibration = _calibration([float(i) for i in range(100)])
    verdict = check_conformal(
        "CCO", ("CC",), calibration=calibration, nonconformity=1000.0, alpha=0.1
    )[0]
    assert verdict.kind == "conformal"
    assert verdict.alpha == 0.1
    assert verdict.calibration_ref == calibration.ref
    assert "not a claim about chemistry" in verdict.scope


def test_a_success_only_set_degrades_to_unknown_rather_than_crashing():
    calibration = _calibration([float(i) for i in range(100)], failures=False)
    verdict = check_conformal(
        "CCO", ("CC",), calibration=calibration, nonconformity=1000.0, alpha=0.1
    )[0]
    assert verdict.kind == "unknown"
    assert "no measured failures" in verdict.claim


def test_a_conformal_verdict_cannot_refute_through_the_algebra():
    calibration = _calibration([float(i) for i in range(100)])
    verdict = check_conformal(
        "CCO", ("CC",), calibration=calibration, nonconformity=1000.0, alpha=0.1
    )[0]
    coverage = Coverage(
        layers_run=("L5",), layers_applicable=("L5",), rules_evaluated=1, rules_applicable=1
    )
    result = adjudicate({}, (verdict,), coverage, "v", conformal_alpha=0.1)
    assert result.outcome == "unknown"
    assert result.refutations == ()
    assert result.conformal_rejections == (verdict,)
