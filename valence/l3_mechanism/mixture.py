"""L3: species put together, with no transformation claimed and no conditions.

"Do these react" and "do these give that product" are different questions, and
this module answers only the first, as far as it can be answered at all.

What is soundly available is narrow. Whether two components actually react in a
flask depends on concentration, solvent, temperature and time, none of which
this engine is given, and on a barrier, which is L4 and absent. So a pairing
found here is an **open question**, never a refutation: the rule's `emits`
excludes `refutation` and a test asserts it. The useful direction is the one it
does support - naming the pair and the step that couples them, so that a mixture
proposed as inert can be challenged on a specific mechanism rather than a
feeling.

Refutation in a mixture comes from the species rules applied to each component:
something that cannot exist as an isolable compound cannot be a component of a
mixture either. That path is the ordinary L2 one and is not duplicated here.

Proton transfer at a heteroatom is treated as free, exactly as the mechanism
search treats it, because the encoded bimolecular steps are written with an
anionic nucleophile and a neutral alcohol or amine in a pot is the same
nucleophile one free proton transfer away.
"""

from __future__ import annotations

from collections.abc import Sequence
from itertools import combinations
from typing import Any

from valence.l0_perception.species import ChemistryError, identity
from valence.l3_mechanism.search import STEPS, apply_step
from valence.ruleset import rule
from valence.verdict import Verdict

#: Beyond this the pairwise sweep stops being a bounded computation. Exceeding
#: it is reported as an error, which can never become positive evidence.
MAX_COMPONENTS = 12

#: The steps the library itself declares free. Enriching with anything else
#: would smuggle in a barrier the engine cannot estimate.
FREE_PROTON_TRANSFER = ("deprotonate_heteroatom", "deprotonate_nitrogen", "protonate_anion")

MIXTURE_SCOPE = (
    "The encoded elementary step library only, applied to the represented "
    "components with proton transfer at a heteroatom treated as free. No "
    "conditions are supplied: concentration, solvent, temperature and time are "
    "unknown, and no barrier is computed. A pairing is therefore an open "
    "question about the mixture, not a finding that it reacts, and the absence "
    "of a pairing is not a finding that the mixture is inert. Only pairs of "
    "distinct components are examined: one component reacting with itself is "
    "outside this scope"
)


def protonation_states(smiles: str) -> tuple[str, ...]:
    """The component as given, plus what one free proton transfer reaches."""
    states = {smiles}
    for step in STEPS:
        if step.name not in FREE_PROTON_TRANSFER:
            continue
        for pool in apply_step(step, [smiles]):
            states.update(pool)
    return tuple(sorted(states))


def reactive_pairs(components: Sequence[str]) -> list[dict[str, Any]]:
    """Component pairs coupled by one encoded bimolecular step.

    The pair is reported, not the resulting pool: what matters to the caller is
    that these two are not independent, and a speculative product would read as
    a prediction this module is not entitled to make.
    """
    bimolecular = [s for s in STEPS if s.arity == 2]
    enriched = {component: protonation_states(component) for component in set(components)}
    found: dict[tuple[str, str, str], dict[str, Any]] = {}
    for left, right in combinations(sorted(set(components)), 2):
        for step in bimolecular:
            for left_state in enriched[left]:
                for right_state in enriched[right]:
                    if not apply_step(step, [left_state, right_state]):
                        continue
                    key = (left, right, step.name)
                    if key not in found:
                        found[key] = {
                            "components": [left, right],
                            "step": step.name,
                            "family": step.family,
                            "citation": step.citation,
                            "via": sorted({left_state, right_state} - {left, right}),
                        }
    return [found[key] for key in sorted(found)]


@rule(
    id="L3.mixture.reactive_pair",
    layer="L3",
    summary="Components coupled by an encoded elementary step are not independent",
    scope=MIXTURE_SCOPE,
    citation="Elementary polar step library; Ingold 1933 and subsequent",
    emits=("unknown", "error"),
    subject="mixture",
)
def check_mixture(components: Sequence[str], **_: Any) -> list[Verdict]:
    if len(components) > MAX_COMPONENTS:
        return [
            Verdict(
                rule="L3.mixture.reactive_pair",
                layer="L3",
                kind="error",
                claim=(
                    f"{len(components)} components exceeds the {MAX_COMPONENTS} the "
                    "pairwise sweep is budgeted for"
                ),
                scope=MIXTURE_SCOPE,
            )
        ]
    try:
        for component in components:
            identity(component)
        pairs = reactive_pairs(components)
    except ChemistryError as exc:
        return [
            Verdict(
                rule="L3.mixture.reactive_pair",
                layer="L3",
                kind="error",
                claim=f"{type(exc).__name__}: {exc}",
                scope=MIXTURE_SCOPE,
            )
        ]

    if not pairs:
        return [
            Verdict(
                rule="L3.mixture.reactive_pair",
                layer="L3",
                kind="unknown",
                claim=(
                    "No encoded elementary step couples any pair of these components. "
                    "The library is incomplete, so this is not a finding that the "
                    "mixture is inert"
                ),
                scope=MIXTURE_SCOPE,
                data={"components": sorted(set(components)), "pairs": []},
            )
        ]
    return [
        Verdict(
            rule="L3.mixture.reactive_pair",
            layer="L3",
            kind="unknown",
            claim=(
                f"{pair['components'][0]} and {pair['components'][1]} are coupled by "
                f"the encoded step {pair['step']}; whether it proceeds depends on "
                "conditions this engine is not given"
            ),
            scope=MIXTURE_SCOPE,
            derivation=(
                f"Step: {pair['step']} ({pair['family']})",
                f"Basis: {pair['citation']}",
                (
                    f"Reached via free proton transfer to {pair['via']}"
                    if pair["via"]
                    else "Applies to the components as given"
                ),
            ),
            data=pair,
        )
        for pair in pairs
    ]
