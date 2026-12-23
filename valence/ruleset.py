"""Rule registry, provenance and the promotion gate.

Two project rules are enforced here rather than left to discipline:

1. Every rule carries a citation and an explicit scope statement. A rule whose
   scope cannot be written down is not ready to ship.
2. A rule is `advisory` until it has been measured on a reference set and shown
   not to raise the false-refutation rate. Only then may it be `mandatory`.
   False refutation is the failure mode that destroys trust in every other
   verdict, so promotion is deliberately a separate, recorded act.

The gate reads a one-sided upper confidence bound, not the observed rate. Zero
false refutations in a few hundred samples is not evidence of a rate below
0.004: it takes 748 clean samples before 95% confidence reaches that ceiling.
Promoting on a point estimate of zero is the mistake this module exists to make
impossible.
"""

from __future__ import annotations

import math
from collections.abc import Callable, Iterable, Sequence
from dataclasses import dataclass
from typing import Any, Literal

from valence.verdict import Verdict, digest

#: Bumping the major version is a breaking change for consumers: adding a
#: refutation rule can turn a previously consistent claim into a refuted one.
RULESET_VERSION = "valence-ruleset-0.10.0"

Promotion = Literal["advisory", "mandatory"]

#: What a rule reasons about. A species rule needs one molecule, a mixture
#: rule a set of them with no product claimed, a reaction rule the whole
#: transformation. Each has its own call convention, and which one a rule wants
#: is declared rather than inferred: handed a lone molecule, the L1 balance
#: rules raise on the empty precursor list, which the engine records as `error`,
#: so every molecule submitted would come back an error with no finding in it.
Subject = Literal["reaction", "species", "mixture"]

SUBJECTS: tuple[str, ...] = ("reaction", "species", "mixture")

LAYERS: tuple[str, ...] = ("L0", "L1", "L2", "L3", "L4", "L5")

#: Layers that do not run unless a caller names them. L4 starts an external
#: quantum chemistry program: seconds per species rather than milliseconds, a
#: pinned binary that may be absent, and a conformer search whose shallowness
#: the caller should have chosen to accept. Evidence that costs that much is
#: asked for, not billed by default. Naming any layer explicitly overrides
#: this, so `layers=["L4"]` runs exactly L4.
OPTIONAL_LAYERS: tuple[str, ...] = ("L4",)


@dataclass(frozen=True)
class Rule:
    """One named, citable chemical obligation."""

    id: str
    layer: str
    summary: str
    scope: str
    citation: str
    emits: tuple[str, ...]
    check: Callable[..., Sequence[Verdict]]
    subject: Subject = "reaction"
    promotion: Promotion = "advisory"
    #: Upper confidence bound on the false-refutation rate, not the observed
    #: rate: the bound is what the promotion gate reads.
    error_rate: float | None = None
    reference_set: str | None = None
    false_refutations: int | None = None
    sample: int | None = None
    confidence: float | None = None

    def __post_init__(self) -> None:
        if self.layer not in LAYERS:
            raise ValueError(f"Rule {self.id} names an unknown layer {self.layer}")
        if self.subject not in SUBJECTS:
            raise ValueError(f"Rule {self.id} names an unknown subject {self.subject}")
        if not self.citation.strip():
            raise ValueError(f"Rule {self.id} has no citation")
        if not self.scope.strip():
            raise ValueError(f"Rule {self.id} has no scope statement")
        if "refutation" in self.emits and self.promotion == "mandatory":
            if self.error_rate is None or self.reference_set is None:
                raise ValueError(
                    f"Rule {self.id} refutes and is mandatory, so it needs a measured "
                    "false-refutation rate on a named reference set"
                )
            if self.sample is None or self.false_refutations is None:
                raise ValueError(
                    f"Rule {self.id} is mandatory without the counts its bound came "
                    "from; a rate with no sample size cannot be checked"
                )

    def payload(self) -> dict[str, Any]:
        return {
            "id": self.id,
            "layer": self.layer,
            "subject": self.subject,
            "summary": self.summary,
            "scope": self.scope,
            "citation": self.citation,
            "emits": list(self.emits),
            "promotion": self.promotion,
            "error_rate": self.error_rate,
            "reference_set": self.reference_set,
            "false_refutations": self.false_refutations,
            "sample": self.sample,
            "confidence": self.confidence,
        }


class Ruleset:
    """An ordered, hashed collection of rules."""

    def __init__(self, version: str = RULESET_VERSION) -> None:
        self.version = version
        self._rules: dict[str, Rule] = {}

    def register(self, rule: Rule) -> Rule:
        if rule.id in self._rules:
            raise ValueError(f"Duplicate rule id {rule.id}")
        self._rules[rule.id] = rule
        return rule

    def rule(self, rule_id: str) -> Rule:
        return self._rules[rule_id]

    def __len__(self) -> int:
        return len(self._rules)

    def __contains__(self, rule_id: object) -> bool:
        return rule_id in self._rules

    def ids(self) -> tuple[str, ...]:
        return tuple(sorted(self._rules))

    def by_layer(self, layer: str) -> tuple[Rule, ...]:
        return tuple(r for r in self.ordered() if r.layer == layer)

    def selected(
        self,
        layers: Sequence[str] | None = None,
        subjects: Sequence[str] | None = None,
    ) -> tuple[Rule, ...]:
        """The rules an entry point should run.

        Every entry point goes through here. `subjects` is required rather than
        defaulted because a rule's subject fixes its call convention, and an
        entry point that runs a subject it cannot call turns the mismatch into
        an `error` verdict that outranks a genuine consistency.
        """
        if subjects is None:
            raise ValueError("An entry point must name the subjects it can call")
        unknown_subjects = set(subjects) - set(SUBJECTS)
        if unknown_subjects:
            raise ValueError(f"Unknown rule subjects requested: {sorted(unknown_subjects)}")
        rules = tuple(r for r in self.ordered() if r.subject in set(subjects))
        if layers is None:
            return tuple(r for r in rules if r.layer not in OPTIONAL_LAYERS)
        wanted = set(layers)
        unknown = wanted - set(LAYERS)
        if unknown:
            raise ValueError(f"Unknown layers requested: {sorted(unknown)}")
        return tuple(r for r in rules if r.layer in wanted)

    def by_subject(self, subject: str) -> tuple[Rule, ...]:
        if subject not in SUBJECTS:
            raise ValueError(f"Unknown rule subject {subject}")
        return tuple(r for r in self.ordered() if r.subject == subject)

    def ordered(self) -> tuple[Rule, ...]:
        """Deterministic evaluation order: layer first, then rule id."""
        return tuple(sorted(self._rules.values(), key=lambda r: (LAYERS.index(r.layer), r.id)))

    def manifest(self) -> dict[str, Any]:
        body = {
            "version": self.version,
            "rules": [r.payload() for r in self.ordered()],
        }
        return {**body, "ruleset_digest": digest(body)}

    def promote(
        self,
        rule_id: str,
        *,
        false_refutations: int,
        sample: int,
        reference_set: str,
        confidence: float = 0.95,
    ) -> Rule:
        """Record a measurement and promote a rule to mandatory.

        The gate reads the upper confidence bound, so it is the sample size and
        not the observed rate that decides. `MAX_FALSE_REFUTATION` comes from
        ChemLab's measured contradiction cost on expert-plausible proposals
        (2/500): a rule that refutes more good chemistry than that is not an
        improvement however many bad proposals it also catches.
        """
        rule = self._rules[rule_id]
        bound = false_refutation_bound(false_refutations, sample, confidence=confidence)
        if "refutation" in rule.emits and bound > MAX_FALSE_REFUTATION:
            raise ValueError(
                f"Rule {rule_id} false-refutation bound {bound:.5f} from "
                f"{false_refutations}/{sample} at {confidence} confidence exceeds the "
                f"{MAX_FALSE_REFUTATION} ceiling; it stays advisory. "
                f"{required_clean_sample(MAX_FALSE_REFUTATION, confidence)} clean "
                "samples are needed to clear it with no false refutation"
            )
        promoted = Rule(
            id=rule.id,
            layer=rule.layer,
            summary=rule.summary,
            scope=rule.scope,
            citation=rule.citation,
            emits=rule.emits,
            check=rule.check,
            subject=rule.subject,
            promotion="mandatory",
            error_rate=bound,
            reference_set=reference_set,
            false_refutations=false_refutations,
            sample=sample,
            confidence=confidence,
        )
        self._rules[rule_id] = promoted
        return promoted


#: The ceiling a refuting rule must clear before it may become mandatory.
#: ChemLab's single existing falsifier costs 2/500 on expert-plausible
#: proposals; a new one may not be worse.
MAX_FALSE_REFUTATION = 0.004


def _binomial_cdf(k: int, n: int, p: float) -> float:
    """P(X <= k) for X ~ Binomial(n, p), by recurrence to avoid huge factorials."""
    if p <= 0.0:
        return 1.0
    if p >= 1.0:
        return 0.0 if k < n else 1.0
    term = (1.0 - p) ** n
    total = term
    odds = p / (1.0 - p)
    for i in range(k):
        term *= (n - i) / (i + 1) * odds
        total += term
    return min(total, 1.0)


def false_refutation_bound(
    false_refutations: int, sample: int, *, confidence: float = 0.95
) -> float:
    """One-sided Clopper-Pearson upper bound on the false-refutation rate.

    Exact rather than normal-approximate, because the counts that matter here
    are small and an approximation is optimistic exactly where it should not be.
    """
    if sample <= 0:
        raise ValueError("A bound needs at least one sample")
    if not 0 <= false_refutations <= sample:
        raise ValueError("False refutations must lie between zero and the sample size")
    if not 0.5 <= confidence < 1.0:
        raise ValueError("Confidence must be at least 0.5 and below 1")
    alpha = 1.0 - confidence
    if false_refutations == sample:
        return 1.0
    if false_refutations == 0:
        return 1.0 - alpha ** (1.0 / sample)
    low, high = false_refutations / sample, 1.0
    # Deterministic bisection on a monotone CDF; 200 halvings exhaust float
    # precision, so the result does not depend on the starting interval width.
    for _ in range(200):
        mid = (low + high) / 2.0
        if _binomial_cdf(false_refutations, sample, mid) > alpha:
            low = mid
        else:
            high = mid
    return high


def required_clean_sample(ceiling: float, confidence: float = 0.95) -> int:
    """Smallest clean sample whose upper bound clears `ceiling`."""
    if not 0.0 < ceiling < 1.0:
        raise ValueError("The ceiling must lie strictly between zero and one")
    if not 0.5 <= confidence < 1.0:
        raise ValueError("Confidence must be at least 0.5 and below 1")
    return math.ceil(math.log(1.0 - confidence) / math.log(1.0 - ceiling))


@dataclass
class Audit:
    """Registry hygiene, asserted by the test suite rather than hoped for."""

    untested: tuple[str, ...] = ()
    unfired: tuple[str, ...] = ()
    mandatory_unmeasured: tuple[str, ...] = ()

    @property
    def clean(self) -> bool:
        return not (self.untested or self.unfired or self.mandatory_unmeasured)


def audit(ruleset: Ruleset, fired: Iterable[str], tested: Iterable[str]) -> Audit:
    """A rule with no test proving it fires is dead code and must not ship."""
    fired_set, tested_set = set(fired), set(tested)
    return Audit(
        untested=tuple(r for r in ruleset.ids() if r not in tested_set),
        unfired=tuple(r for r in ruleset.ids() if r not in fired_set),
        mandatory_unmeasured=tuple(
            r.id
            for r in ruleset.ordered()
            if r.promotion == "mandatory" and "refutation" in r.emits and r.error_rate is None
        ),
    )


registry: dict[str, Rule] = {}
RULES = Ruleset()


def rule(
    *,
    id: str,
    layer: str,
    summary: str,
    scope: str,
    citation: str,
    emits: tuple[str, ...],
    subject: Subject = "reaction",
    promotion: Promotion = "advisory",
    error_rate: float | None = None,
    reference_set: str | None = None,
) -> Callable[[Callable[..., Sequence[Verdict]]], Callable[..., Sequence[Verdict]]]:
    """Declare a rule and add it to the default ruleset."""

    def decorate(fn: Callable[..., Sequence[Verdict]]) -> Callable[..., Sequence[Verdict]]:
        declared = Rule(
            id=id,
            layer=layer,
            summary=summary,
            scope=scope,
            citation=citation,
            emits=emits,
            check=fn,
            subject=subject,
            promotion=promotion,
            error_rate=error_rate,
            reference_set=reference_set,
        )
        RULES.register(declared)
        registry[id] = declared
        return fn

    return decorate


SCOPE_REPRESENTED = (
    "The represented species only. An omitted reagent, solvent or counter-ion "
    "can explain this finding, so it is not a claim of impossibility"
)
SCOPE_RULESET = (
    "The encoded ruleset only, which is incomplete. Absence of a finding is not "
    "evidence that none exists"
)
