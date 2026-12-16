"""Orchestration: run the ruleset over a claim and adjudicate the result."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import replace
from typing import Any

from valence.l0_perception.descriptors import descriptor_report
from valence.l0_perception.species import CONVENTIONS, CONVENTIONS_DIGEST, species
from valence.l1_conservation import balance as _balance  # noqa: F401  (registers L1 rules)
from valence.l1_conservation import skeleton as _skeleton  # noqa: F401  (registers L1/L2)
from valence.l2_reactivity import polarity as _polarity  # noqa: F401  (registers L2 rules)
from valence.l2_reactivity import structure as _structure  # noqa: F401  (registers L2 rules)
from valence.l2_reactivity import transformation as _transformation  # noqa: F401  (L2 rules)
from valence.l3_mechanism import mixture as _mixture  # noqa: F401  (registers L3 rules)
from valence.l3_mechanism import search as _search  # noqa: F401  (registers L3 rules)
from valence.l4_physical.energetics import physical_report
from valence.l5_learned import conformal as _conformal  # noqa: F401  (registers L5 rules)
from valence.promotions import PROMOTED as _PROMOTED  # noqa: F401  (applies promotions)
from valence.ruleset import RULES, Rule, Ruleset
from valence.verdict import Assessment, Coverage, Verdict, adjudicate


def _attribute(rule: Rule, verdicts: tuple[Verdict, ...]) -> tuple[Verdict, ...]:
    """Stamp each refutation with the measurement that licensed it.

    A rule may be treated as decisive only because its false-refutation rate
    was measured, so the bound and the reference set travel with the finding
    rather than sitting in a manifest the reader may not have. Only refutations
    are stamped: a false-refutation rate says nothing about a consistency or an
    estimate. A rule with no measurement stamps nothing, which is how an
    advisory refutation stays visibly advisory.
    """
    if rule.error_rate is None or rule.reference_set is None:
        return verdicts
    return tuple(
        replace(verdict, error_rate=rule.error_rate, reference_set=rule.reference_set)
        if verdict.kind == "refutation" and verdict.error_rate is None
        else verdict
        for verdict in verdicts
    )


def _run(
    rule: Rule, product: str, precursors: Sequence[str], context: dict[str, Any]
) -> tuple[Verdict, ...]:
    # Raised, not recorded as an error verdict: the engine calling a rule by the
    # wrong convention is a defect here, and an error verdict would both hide it
    # and outrank the consistencies the other rules legitimately reached.
    if rule.subject == "mixture":
        raise ValueError(f"Rule {rule.id} takes a mixture; _run_mixture calls it")
    try:
        return _attribute(rule, tuple(rule.check(product, precursors, **context)))
    except Exception as exc:
        # A rule that crashes produces an error, which can never become
        # positive evidence and never silently disappears.
        return (
            Verdict(
                rule=rule.id,
                layer=rule.layer,
                kind="error",
                claim=f"{type(exc).__name__}: {exc}",
                scope=rule.scope,
            ),
        )


def assess_reaction(
    product: str,
    precursors: Sequence[str],
    *,
    mapped_reaction: str | None = None,
    ruleset: Ruleset = RULES,
    layers: Sequence[str] | None = None,
    conformal_alpha: float | None = None,
    context: dict[str, Any] | None = None,
) -> Assessment:
    """Assess one proposed transformation.

    The outcome never means the reaction works. It reports which encoded
    knowledge is inconsistent with the claim and what could not be decided.
    """
    if not precursors:
        raise ValueError("At least one precursor is required")
    # Species rules run here too: a product or precursor that cannot exist
    # refutes the transformation that claims it. Mixture rules do not, because
    # a reaction is not a claim that its precursors sit together unchanged.
    selected = ruleset.selected(layers, subjects=("reaction", "species"))
    payload: dict[str, Any] = {"mapped_reaction": mapped_reaction, **(context or {})}

    verdicts: list[Verdict] = []
    for rule in selected:
        verdicts.extend(_run(rule, product, precursors, payload))

    decided = [v for v in verdicts if v.kind != "unknown"]
    coverage = Coverage(
        layers_run=tuple(sorted({r.layer for r in selected})),
        layers_applicable=tuple(sorted({v.layer for v in decided})),
        rules_evaluated=len(selected),
        rules_applicable=len({v.rule for v in decided}),
    )
    subject = {
        "product": species(product).payload(),
        "precursors": [species(p).payload() for p in precursors],
        "mapped_reaction_supplied": mapped_reaction is not None,
        "perception": CONVENTIONS["version"],
        "perception_digest": CONVENTIONS_DIGEST,
    }
    return adjudicate(
        subject,
        tuple(verdicts),
        coverage,
        ruleset.version,
        provider_versions={"perception": CONVENTIONS["version"]},
        conformal_alpha=conformal_alpha,
    )


def assess_molecule(
    smiles: str,
    *,
    ruleset: Ruleset = RULES,
    layers: Sequence[str] | None = None,
    context: dict[str, Any] | None = None,
) -> Assessment:
    """Assess one species on its own, with no transformation claimed.

    Only rules declaring `subject="species"` run. Selection is by declaration
    and not by passing an empty precursor list: a transformation rule asked
    about a lone molecule reasons from precursors that were never offered. The
    L1 balance rules raise on an empty precursor list, which is recorded as
    `error`, so admitting them here would make every molecule an error.

    `outcome` is not a verdict on whether the compound exists. `refuted` means
    an encoded rule is inconsistent with it existing as an isolable species
    under the scope printed beside that rule; anything else means the encoded
    rules found nothing, which is not evidence that the compound is fine.
    """
    selected = ruleset.selected(layers, subjects=("species",))
    payload: dict[str, Any] = dict(context or {})

    verdicts: list[Verdict] = []
    for rule in selected:
        verdicts.extend(_run(rule, smiles, (), payload))

    decided = [v for v in verdicts if v.kind != "unknown"]
    coverage = Coverage(
        layers_run=tuple(sorted({r.layer for r in selected})),
        layers_applicable=tuple(sorted({v.layer for v in decided})),
        rules_evaluated=len(selected),
        rules_applicable=len({v.rule for v in decided}),
    )
    subject = {
        "species": species(smiles).payload(),
        "claim": "the species exists as an isolable compound",
        "perception": CONVENTIONS["version"],
        "perception_digest": CONVENTIONS_DIGEST,
    }
    return adjudicate(
        subject,
        tuple(verdicts),
        coverage,
        ruleset.version,
        provider_versions={"perception": CONVENTIONS["version"]},
    )


def describe_molecule(smiles: str) -> dict[str, Any]:
    """Computed descriptors for one species, with what kind of number each is.

    Deliberately not an `Assessment`. A descriptor cannot be inconsistent with
    anything, so it is not a verdict and must not arrive in a shape that
    adjudicates: handing a caller a formula and a refutation in one envelope
    invites them to average the two. Ask `assess_molecule` whether the species
    can exist; ask this what it weighs.

    Nothing here is a measured physical property. `l0_perception.descriptors`
    says what `exact`, `convention` and `proxy` mean, and the distinction is
    load-bearing rather than decorative.
    """
    return descriptor_report(smiles)


def compute_physical(smiles: str, **options: Any) -> dict[str, Any]:
    """Computed physical quantities for one species: energy and frontier gap.

    Named for what it does, because it starts an external quantum chemistry
    program and takes seconds rather than milliseconds. That cost is why L4
    does not run in `assess_molecule` unless a caller names the layer.

    Like `describe_molecule` this returns a report and no verdict. Unlike it,
    the report can say it has nothing: the pinned binary may be absent, the
    species may be out of the layer's declared scope, or the calculation may
    fail. All three are stated, and none of them becomes a number.
    """
    return physical_report(smiles, **options)


def _run_mixture(
    rule: Rule, components: Sequence[str], context: dict[str, Any]
) -> tuple[Verdict, ...]:
    if rule.subject != "mixture":
        raise ValueError(f"Rule {rule.id} does not take a mixture; _run calls it")
    try:
        return _attribute(rule, tuple(rule.check(components, **context)))
    except Exception as exc:
        return (
            Verdict(
                rule=rule.id,
                layer=rule.layer,
                kind="error",
                claim=f"{type(exc).__name__}: {exc}",
                scope=rule.scope,
            ),
        )


def assess_mixture(
    components: Sequence[str],
    *,
    ruleset: Ruleset = RULES,
    layers: Sequence[str] | None = None,
    context: dict[str, Any] | None = None,
) -> Assessment:
    """Assess species put together, with no transformation claimed.

    Two kinds of rule run. Every species rule runs against each component,
    because a thing that cannot exist cannot be a component of a mixture
    either, and that is where a refutation can come from. Mixture rules then
    run against the set.

    No conditions are supplied, so `outcome` is not a verdict on whether the
    mixture is stable. A mixture rule can raise an open question about a pair
    of components; it cannot settle one.

    Optional layers stay off unless `layers` names them, as everywhere else.
    """
    if len(components) < 2:
        raise ValueError("A mixture needs at least two components; use assess_molecule for one")

    chosen = ruleset.selected(layers, subjects=("species", "mixture"))
    species_rules = tuple(r for r in chosen if r.subject == "species")
    mixture_rules = tuple(r for r in chosen if r.subject == "mixture")
    payload: dict[str, Any] = dict(context or {})

    verdicts: list[Verdict] = []
    for rule in species_rules:
        for component in components:
            verdicts.extend(_run(rule, component, (), payload))
    for rule in mixture_rules:
        verdicts.extend(_run_mixture(rule, components, payload))

    selected = species_rules + mixture_rules
    decided = [v for v in verdicts if v.kind != "unknown"]
    coverage = Coverage(
        layers_run=tuple(sorted({r.layer for r in selected})),
        layers_applicable=tuple(sorted({v.layer for v in decided})),
        rules_evaluated=len(selected),
        rules_applicable=len({v.rule for v in decided}),
    )
    subject = {
        "components": [species(c).payload() for c in components],
        "claim": "the components coexist as a mixture",
        "conditions_supplied": False,
        "perception": CONVENTIONS["version"],
        "perception_digest": CONVENTIONS_DIGEST,
    }
    return adjudicate(
        subject,
        tuple(verdicts),
        coverage,
        ruleset.version,
        provider_versions={"perception": CONVENTIONS["version"]},
    )


def assess_route(
    steps: Sequence[dict[str, Any]],
    *,
    ruleset: Ruleset = RULES,
    conformal_alpha: float | None = None,
) -> tuple[Assessment, ...]:
    """Assess each step of a route independently.

    Per-step assessment is not route assessment. The cross-step observations
    live in `valence.l2_reactivity.transformation.assess_route_compatibility`, which this does not
    call: a caller wanting both asks for both.
    """
    out: list[Assessment] = []
    for step in steps:
        out.append(
            assess_reaction(
                step["product"],
                step["precursors"],
                mapped_reaction=step.get("mapped_reaction"),
                ruleset=ruleset,
                conformal_alpha=conformal_alpha,
            )
        )
    return tuple(out)
