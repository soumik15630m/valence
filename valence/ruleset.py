"""Rule registry, provenance and the promotion gate.

Two project rules are enforced here rather than left to discipline:

1. Every rule carries a citation and an explicit scope statement. A rule whose
   scope cannot be written down is not ready to ship.
2. A rule is `advisory` until it has been measured on a reference set and shown
   not to raise the false-refutation rate. Only then may it be `mandatory`.
   False refutation is the failure mode that destroys trust in every other
   verdict, so promotion is deliberately a separate, recorded act.
"""

from __future__ import annotations

from collections.abc import Callable, Iterable, Sequence
from dataclasses import dataclass, field
from typing import Any, Literal

from valence.verdict import Verdict, digest

#: Bumping the major version is a breaking change for consumers: adding a
#: refutation rule can turn a previously consistent claim into a refuted one.
RULESET_VERSION = "valence-ruleset-0.1.0"

Promotion = Literal["advisory", "mandatory"]

LAYERS: tuple[str, ...] = ("L0", "L1", "L2", "L3", "L4", "L5")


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
    promotion: Promotion = "advisory"
    #: Measured false-refutation rate on `reference_set`, if measured at all.
    error_rate: float | None = None
    reference_set: str | None = None

    def __post_init__(self) -> None:
        if self.layer not in LAYERS:
            raise ValueError(f"Rule {self.id} names an unknown layer {self.layer}")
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

    def payload(self) -> dict[str, Any]:
        return {
            "id": self.id,
            "layer": self.layer,
            "summary": self.summary,
            "scope": self.scope,
            "citation": self.citation,
            "emits": list(self.emits),
            "promotion": self.promotion,
            "error_rate": self.error_rate,
            "reference_set": self.reference_set,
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

    def ordered(self) -> tuple[Rule, ...]:
        """Deterministic evaluation order: layer first, then rule id."""
        return tuple(sorted(self._rules.values(), key=lambda r: (LAYERS.index(r.layer), r.id)))

    def manifest(self) -> dict[str, Any]:
        body = {
            "version": self.version,
            "rules": [r.payload() for r in self.ordered()],
        }
        return {**body, "ruleset_digest": digest(body)}

    def promote(self, rule_id: str, *, error_rate: float, reference_set: str) -> Rule:
        """Record a measurement and promote a rule to mandatory.

        Promotion is refused above `MAX_FALSE_REFUTATION`, which is set from
        ChemLab's measured contradiction cost on expert-plausible proposals
        (2/500). A rule that refutes more good chemistry than that is not an
        improvement however many bad proposals it also catches.
        """
        rule = self._rules[rule_id]
        if "refutation" in rule.emits and error_rate > MAX_FALSE_REFUTATION:
            raise ValueError(
                f"Rule {rule_id} false-refutation rate {error_rate} exceeds the "
                f"{MAX_FALSE_REFUTATION} ceiling; it stays advisory"
            )
        promoted = Rule(
            id=rule.id,
            layer=rule.layer,
            summary=rule.summary,
            scope=rule.scope,
            citation=rule.citation,
            emits=rule.emits,
            check=rule.check,
            promotion="mandatory",
            error_rate=error_rate,
            reference_set=reference_set,
        )
        self._rules[rule_id] = promoted
        return promoted


#: The ceiling a refuting rule must clear before it may become mandatory.
#: ChemLab's single existing falsifier costs 2/500 on expert-plausible
#: proposals; a new one may not be worse.
MAX_FALSE_REFUTATION = 0.004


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
