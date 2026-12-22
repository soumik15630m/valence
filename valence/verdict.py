"""The stable boundary. Verdict kinds, their logical force, and adjudication.

This is the only module in Valence that carries a compatibility obligation.
Everything behind it may churn freely; a consumer pins `BOUNDARY_VERSION` and a
ruleset major version and treats a verdict as an external artifact with recorded
provenance, never as an authority.

The central rule of the design: verdict kinds have different logical force and
are never averaged into a single number. A rule derivation can refute. Precedent
and mechanism can only establish consistency. A computed quantity is an estimate
with declared error. A learned judgement is a claim about a procedure's coverage,
not about chemistry. "Unknown" is terminal and first class.
"""

from __future__ import annotations

import hashlib
import json
from dataclasses import dataclass, field
from typing import Any, Literal

BOUNDARY_VERSION = "valence-verdict-v1"

Kind = Literal["refutation", "consistency", "estimate", "conformal", "unknown", "error"]

#: Logical force of each kind, in the words we are willing to defend.
FORCE: dict[str, str] = {
    "refutation": "Inconsistent with the cited rule under the stated scope",
    "consistency": "Not inconsistent. Never a proof that the claim holds",
    "estimate": "A computed number with a declared error; not a decision",
    "conformal": "A coverage claim about the procedure at a stated alpha",
    "unknown": "No rule in this layer applies to the claim",
    "error": "The check could not run; it can never become positive evidence",
}

Outcome = Literal["refuted", "error", "consistent", "unknown"]

#: Adjudication precedence. A refutation is never outvoted by accumulated
#: consistency, and an error can never be averaged away by support.
PRECEDENCE: tuple[Outcome, ...] = ("refuted", "error", "consistent", "unknown")


def canonical(payload: Any) -> bytes:
    return json.dumps(payload, sort_keys=True, separators=(",", ":"), default=str).encode()


def digest(payload: Any) -> str:
    """The content address of a payload, over its canonical bytes.

    Published because a consumer binding evidence to an assessment has to key it
    the same way this engine does; two digest rules over one payload would mean
    two answers to "is this the same record".
    """
    return hashlib.sha256(canonical(payload)).hexdigest()


@dataclass(frozen=True)
class Verdict:
    """One rule's finding about one claim.

    `scope` is not decoration. A refutation whose scope is "the represented
    species" is not a claim of chemical impossibility, and printing the scope
    next to the verdict is what keeps the distinction honest.
    """

    rule: str
    layer: str
    kind: Kind
    claim: str
    scope: str
    derivation: tuple[str, ...] = ()
    data: dict[str, Any] = field(default_factory=dict)
    # Measured false-refutation rate on a named reference set, where one exists.
    error_rate: float | None = None
    reference_set: str | None = None
    # Conformal verdicts only.
    alpha: float | None = None
    calibration_ref: str | None = None

    def __post_init__(self) -> None:
        if self.kind not in FORCE:
            raise ValueError(f"Unknown verdict kind: {self.kind}")
        if self.kind == "conformal" and (self.alpha is None or self.calibration_ref is None):
            raise ValueError("A conformal verdict requires both an alpha and a calibration set")
        if self.kind != "conformal" and (
            self.alpha is not None or self.calibration_ref is not None
        ):
            raise ValueError("Only a conformal verdict may carry an alpha or calibration set")
        if self.kind == "refutation" and not self.derivation:
            raise ValueError("A refutation must carry its derivation")

    @property
    def force(self) -> str:
        return FORCE[self.kind]

    def payload(self) -> dict[str, Any]:
        out: dict[str, Any] = {
            "rule": self.rule,
            "layer": self.layer,
            "kind": self.kind,
            "claim": self.claim,
            "scope": self.scope,
            "force": self.force,
            "derivation": list(self.derivation),
            "data": self.data,
        }
        for key in ("error_rate", "reference_set", "alpha", "calibration_ref"):
            value = getattr(self, key)
            if value is not None:
                out[key] = value
        return out


@dataclass(frozen=True)
class Coverage:
    """What the engine was able to examine, as opposed to what it concluded.

    The ruleset is permanently incomplete, so hiding coverage is how a tool gets
    trusted for the wrong reasons. Every assessment reports this.
    """

    layers_run: tuple[str, ...]
    layers_applicable: tuple[str, ...]
    rules_evaluated: int
    rules_applicable: int

    def payload(self) -> dict[str, Any]:
        return {
            "layers_run": list(self.layers_run),
            "layers_applicable": list(self.layers_applicable),
            "rules_evaluated": self.rules_evaluated,
            "rules_applicable": self.rules_applicable,
            "examined_fraction": (
                round(self.rules_applicable / self.rules_evaluated, 4)
                if self.rules_evaluated
                else 0.0
            ),
        }


@dataclass(frozen=True)
class Assessment:
    """The adjudicated result, and the envelope a consumer records.

    `outcome` never means "this reaction works". It means: of the knowledge we
    were able to bring to bear, this much is inconsistent with the claim and
    this much remains unknown.
    """

    subject: dict[str, Any]
    outcome: Outcome
    verdicts: tuple[Verdict, ...]
    coverage: Coverage
    ruleset_version: str
    boundary_version: str = BOUNDARY_VERSION
    provider_versions: dict[str, str] = field(default_factory=dict)
    # Candidates removed by learned judgement, reported separately so that
    # "show me what the net threw away" is always answerable.
    conformal_rejections: tuple[Verdict, ...] = ()

    @property
    def refutations(self) -> tuple[Verdict, ...]:
        return tuple(v for v in self.verdicts if v.kind == "refutation")

    @property
    def feasibility(self) -> str:
        """Always unresolved. Valence has no experimental oracle and never will."""
        return "unresolved"

    def payload(self) -> dict[str, Any]:
        body = {
            "subject": self.subject,
            "outcome": self.outcome,
            "chemical_feasibility": self.feasibility,
            "verdicts": [v.payload() for v in self.verdicts],
            "conformal_rejections": [v.payload() for v in self.conformal_rejections],
            "coverage": self.coverage.payload(),
            "ruleset_version": self.ruleset_version,
            "boundary_version": self.boundary_version,
            "provider_versions": dict(sorted(self.provider_versions.items())),
            "interpretation": INTERPRETATION,
        }
        return body

    def envelope(self) -> dict[str, Any]:
        """The replayable record a consumer stores. Content addressed."""
        body = self.payload()
        return {"assessment": body, "assessment_digest": digest(body)}


INTERPRETATION = (
    "A refutation states that the cited rule is inconsistent with the claim under "
    "the scope printed beside it; it is not a claim of universal chemical "
    "impossibility. Consistency is never proof. An absent refutation is not "
    "support, and an unfound mechanism is not an impossible one. Chemical "
    "feasibility is unresolved in every case: establishing it requires an "
    "experiment, which this engine does not perform."
)


def adjudicate(
    subject: dict[str, Any],
    verdicts: tuple[Verdict, ...],
    coverage: Coverage,
    ruleset_version: str,
    *,
    provider_versions: dict[str, str] | None = None,
    conformal_alpha: float | None = None,
) -> Assessment:
    """Combine verdicts under the algebra. No averaging, ever.

    `conformal_alpha` is the caller's risk appetite. Learned rejections are only
    allowed to influence the outcome when the caller names an alpha, and even
    then they are recorded apart from the deterministic verdicts so the decision
    stays reversible by raising alpha.
    """
    deterministic = tuple(v for v in verdicts if v.kind != "conformal")
    learned = tuple(v for v in verdicts if v.kind == "conformal")
    accepted_learned: tuple[Verdict, ...] = ()
    if conformal_alpha is not None:
        accepted_learned = tuple(
            v for v in learned if v.alpha is not None and v.alpha <= conformal_alpha
        )

    if any(v.kind == "refutation" for v in deterministic):
        outcome: Outcome = "refuted"
    elif any(v.kind == "error" for v in deterministic):
        outcome = "error"
    elif accepted_learned:
        # A learned rejection cannot reach "refuted"; it is weaker on purpose.
        outcome = "unknown"
    elif any(v.kind in ("consistency", "estimate") for v in deterministic):
        outcome = "consistent"
    else:
        outcome = "unknown"

    return Assessment(
        subject=subject,
        outcome=outcome,
        verdicts=deterministic + accepted_learned,
        coverage=coverage,
        ruleset_version=ruleset_version,
        provider_versions=dict(provider_versions or {}),
        conformal_rejections=learned,
    )
