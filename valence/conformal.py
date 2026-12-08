"""L5: learned judgement, and the only form in which it may reject.

A confidence number from a model is not a probability about chemistry. Split
conformal prediction instead yields a statement about the procedure: under
exchangeability with a named calibration set, a correct candidate is rejected
with probability at most alpha. That claim is falsifiable by measuring it, which
is what `empirical_rejection_rate` is for.

Two guards are enforced here rather than left to documentation. A calibration
set assembled only from successes cannot license rejection, because a model that
has never seen a failure can only learn what is unusual. And alpha is always the
caller's, so a rejection stays reversible.
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass, field
from typing import Any

from valence.ruleset import rule
from valence.verdict import Verdict, digest

CONFORMAL_SCOPE = (
    "A coverage claim about this procedure under exchangeability with the named "
    "calibration set, not a claim about chemistry. Rejection is reversible by "
    "raising alpha, and the calibration set's own scope limits transfer to other "
    "reaction classes"
)


class CalibrationError(ValueError):
    """A calibration set cannot support the use being asked of it."""


@dataclass(frozen=True)
class Calibration:
    """Nonconformity scores from held-out, labelled examples.

    `contains_measured_failures` is not metadata. Without measured failures the
    set may be used to report a score but never to reject.
    """

    name: str
    scores: tuple[float, ...]
    provenance: str
    contains_measured_failures: bool
    reaction_classes: tuple[str, ...] = ()
    notes: str = ""
    _digest: str = field(default="", repr=False)

    def __post_init__(self) -> None:
        if not self.scores:
            raise CalibrationError("A calibration set needs at least one score")
        if any(not math.isfinite(s) for s in self.scores):
            raise CalibrationError("Calibration scores must be finite")
        if not self.provenance.strip():
            raise CalibrationError("A calibration set must record its provenance")
        object.__setattr__(self, "scores", tuple(sorted(self.scores)))
        object.__setattr__(self, "_digest", digest(self.payload(include_digest=False)))

    @property
    def size(self) -> int:
        return len(self.scores)

    @property
    def ref(self) -> str:
        return self._digest

    def smallest_alpha(self) -> float:
        """The tightest alpha this set size can support.

        With n calibration points the finite-sample quantile needs
        ceil((n+1)(1-alpha)) <= n, so alpha below 1/(n+1) is not supportable and
        asking for it is an error rather than a silently looser guarantee.
        """
        return 1.0 / (self.size + 1)

    def threshold(self, alpha: float) -> float:
        if not 0.0 < alpha < 1.0:
            raise CalibrationError("alpha must lie strictly between 0 and 1")
        if alpha < self.smallest_alpha():
            raise CalibrationError(
                f"alpha {alpha} needs more than {self.size} calibration points; "
                f"the smallest supportable alpha is {self.smallest_alpha():.4f}"
            )
        rank = math.ceil((self.size + 1) * (1.0 - alpha))
        return self.scores[min(rank, self.size) - 1]

    def payload(self, *, include_digest: bool = True) -> dict[str, Any]:
        body: dict[str, Any] = {
            "name": self.name,
            "size": self.size,
            "provenance": self.provenance,
            "contains_measured_failures": self.contains_measured_failures,
            "reaction_classes": list(self.reaction_classes),
            "notes": self.notes,
            "score_range": [self.scores[0], self.scores[-1]],
        }
        if include_digest:
            body["calibration_ref"] = self.ref
        return body


def rejects(calibration: Calibration, score: float, alpha: float) -> bool:
    """Whether a candidate's nonconformity score falls outside the set at alpha."""
    if not calibration.contains_measured_failures:
        raise CalibrationError(
            f"Calibration set {calibration.name!r} records no measured failures, so it "
            "cannot license rejection. Use it to report a score instead"
        )
    return score > calibration.threshold(alpha)


def empirical_rejection_rate(
    calibration: Calibration, held_out: Sequence[float], alpha: float
) -> float:
    """Measured rate at which correct candidates are rejected.

    The guarantee is only worth as much as this number, so it is measurable
    without reading the implementation.
    """
    if not held_out:
        raise CalibrationError("An empirical rate needs held-out scores")
    threshold = calibration.threshold(alpha)
    return sum(1 for score in held_out if score > threshold) / len(held_out)


@rule(
    id="L5.conformal.feasibility",
    layer="L5",
    summary="Report a learned nonconformity score against a named calibration set",
    scope=CONFORMAL_SCOPE,
    citation="Split conformal prediction; Vovk, Gammerman and Shafer 2005",
    emits=("conformal", "unknown"),
)
def check_conformal(
    product: str,
    precursors: Sequence[str],
    *,
    calibration: Calibration | None = None,
    nonconformity: float | None = None,
    alpha: float | None = None,
    **_: Any,
) -> list[Verdict]:
    if calibration is None or nonconformity is None or alpha is None:
        return [
            Verdict(
                rule="L5.conformal.feasibility",
                layer="L5",
                kind="unknown",
                claim="No calibration set, score and alpha were supplied",
                scope=CONFORMAL_SCOPE,
            )
        ]
    try:
        outside = rejects(calibration, nonconformity, alpha)
    except CalibrationError as exc:
        return [
            Verdict(
                rule="L5.conformal.feasibility",
                layer="L5",
                kind="unknown",
                claim=str(exc),
                scope=CONFORMAL_SCOPE,
            )
        ]
    if not outside:
        return [
            Verdict(
                rule="L5.conformal.feasibility",
                layer="L5",
                kind="unknown",
                claim=(
                    f"Within the prediction set at alpha {alpha}; the learned layer "
                    "makes no finding"
                ),
                scope=CONFORMAL_SCOPE,
                data={"nonconformity": nonconformity, "alpha": alpha},
            )
        ]
    return [
        Verdict(
            rule="L5.conformal.feasibility",
            layer="L5",
            kind="conformal",
            claim=(
                f"Outside the prediction set at alpha {alpha}: nonconformity "
                f"{nonconformity} exceeds the calibrated threshold "
                f"{calibration.threshold(alpha)}"
            ),
            scope=CONFORMAL_SCOPE,
            alpha=alpha,
            calibration_ref=calibration.ref,
            data={
                "nonconformity": nonconformity,
                "threshold": calibration.threshold(alpha),
                "calibration": calibration.payload(),
            },
        )
    ]
