"""L3: elementary steps, and a budgeted search for a mechanism.

This layer upgrades "a template matched" to "expressible as a sequence of known
elementary steps". The step library is small and openly incomplete, so the
governing rule is absolute: failing to find a mechanism is `unknown` and never a
refutation. A system that reported "I could not explain this" as "this cannot
happen" would be a confident liar, and nothing else in the stack would deserve
trust afterwards.

Proton transfer to and from a heteroatom is treated as free rather than tracked,
on the same basis that hydrogen is omittable in L1: a reported reaction does not
list its acid or base. That choice is in the rule's scope.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from functools import lru_cache
from typing import Any

from rdkit import Chem
from rdkit.Chem import AllChem

from valence.l0_perception.species import ChemistryError, identity
from valence.ruleset import rule
from valence.verdict import Verdict

MAX_DEPTH = 4
MAX_STATES = 4000

MECHANISM_SCOPE = (
    "The encoded elementary step library only, which covers polar steps at "
    "saturated carbon and at carbonyls and the Diels-Alder cycloaddition. "
    "Organometallic and radical families are not encoded, and the pericyclic "
    "family holds one step. Proton transfer at a heteroatom is treated as "
    "free, since a reported reaction does not list its acid or base. Finding a "
    "mechanism shows the transformation is expressible, not that it occurs; "
    "finding none shows only that this library cannot express it"
)


@dataclass(frozen=True)
class ElementaryStep:
    name: str
    family: str
    smarts: str
    citation: str
    arity: int = 1


#: Polar steps, written in the forward direction. Charges are explicit because
#: an elementary step that does not balance its charge is not an elementary step.
STEPS: tuple[ElementaryStep, ...] = (
    ElementaryStep(
        "deprotonate_heteroatom",
        "polar",
        "[O,S;H1:1]>>[O-,S-:1]",
        "Bronsted acid-base equilibrium",
    ),
    ElementaryStep(
        "deprotonate_nitrogen",
        "polar",
        "[N;H1,H2,H3;+0:1]>>[N-:1]",
        "Bronsted acid-base equilibrium",
    ),
    ElementaryStep(
        "protonate_anion",
        "polar",
        "[O-,S-,N-:1]>>[*+0:1]",
        "Bronsted acid-base equilibrium",
    ),
    ElementaryStep(
        "sn2_at_sp3_carbon",
        "polar",
        "[O-,S-,N-:1].[C;X4:2]-[Cl,Br,I:3]>>[*+0:1]-[C:2].[*-:3]",
        "Bimolecular nucleophilic substitution; Ingold 1933",
        arity=2,
    ),
    ElementaryStep(
        "nucleophilic_addition_to_carbonyl",
        "polar",
        "[O-,S-,N-:1].[C:2]=[O:3]>>[*+0:1]-[C:2]-[O-:3]",
        "Nucleophilic addition to a carbonyl",
        arity=2,
    ),
    ElementaryStep(
        "collapse_tetrahedral_losing_oxygen",
        "polar",
        "[O:1]-[C:2]([O-:3])>>[C:2]=[O+0:3].[*-1:1]",
        "Collapse of a tetrahedral intermediate with loss of a leaving group",
    ),
    ElementaryStep(
        "ionise_leaving_group",
        "polar",
        "[C;X4:1]-[Cl,Br,I:2]>>[C+:1].[*-:2]",
        "Unimolecular ionisation; Hughes and Ingold",
    ),
    ElementaryStep(
        "capture_carbocation",
        "polar",
        "[C+:1].[O-,S-,N-:2]>>[C+0:1]-[*+0:2]",
        "Capture of a carbocation by a nucleophile",
        arity=2,
    ),
    ElementaryStep(
        "keto_enol_tautomerisation",
        "polar",
        "[C;!$(C=O):1]-[C:2]=[O:3]>>[C:1]=[C:2]-[O:3]",
        "Keto-enol tautomerisation",
    ),
    ElementaryStep(
        "e2_elimination",
        "polar",
        "[C;X4;H1,H2,H3:1]-[C;X4:2]-[Cl,Br,I:3]>>[C:1]=[C:2].[*-:3]",
        "Bimolecular elimination; Ingold",
    ),
    ElementaryStep(
        "deprotonate_alpha_to_carbonyl",
        "polar",
        "[C;X4;!$(C=O);H1,H2,H3:1]-[C:2]=[O:3]>>[C-:1]-[C:2]=[O:3]",
        "Enolate formation; carbon acid deprotonation alpha to a carbonyl",
    ),
    ElementaryStep(
        "carbanion_addition_to_carbonyl",
        "polar",
        "[C-:1].[C:2]=[O:3]>>[C+0:1]-[C:2]-[O-:3]",
        "Aldol addition; nucleophilic addition of a carbanion to a carbonyl",
        arity=2,
    ),
    ElementaryStep(
        "diels_alder",
        "pericyclic",
        "[C:1]=[C:2]-[C:3]=[C:4].[C:5]=[C:6]>>[C:1]1-[C:2]=[C:3]-[C:4]-[C:5]-[C:6]-1",
        "Diels-Alder [4+2] cycloaddition; Diels and Alder, Ann. 1928, 460, 98",
        arity=2,
    ),
)

STEP_INDEX: dict[str, ElementaryStep] = {s.name: s for s in STEPS}


@lru_cache(maxsize=256)
def _reaction(smarts: str) -> AllChem.ChemicalReaction:
    reaction = AllChem.ReactionFromSmarts(smarts)
    if reaction is None:
        raise ChemistryError(f"Uninterpretable reaction SMARTS: {smarts!r}")
    reaction.Initialize()
    return reaction


def _canonical(smiles: str) -> str | None:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    try:
        Chem.SanitizeMol(mol)
    except Exception:
        return None
    return Chem.MolToSmiles(mol)


def _split(smiles: str) -> tuple[str, ...]:
    return tuple(part for part in smiles.split(".") if part)


def apply_step(step: ElementaryStep, pool: Sequence[str]) -> list[tuple[str, ...]]:
    """Every distinct pool reachable by one application of `step`."""
    reaction = _reaction(step.smarts)
    results: set[tuple[str, ...]] = set()
    indices = range(len(pool))
    combinations: list[tuple[int, ...]]
    if step.arity == 1:
        combinations = [(i,) for i in indices]
    else:
        combinations = [(i, j) for i in indices for j in indices if i != j]
    for combo in combinations:
        reactants = []
        ok = True
        for index in combo:
            mol = Chem.MolFromSmiles(pool[index])
            if mol is None:
                ok = False
                break
            reactants.append(mol)
        if not ok:
            continue
        try:
            outcomes = reaction.RunReactants(tuple(reactants))
        except Exception:
            continue
        for outcome in outcomes:
            pieces: list[str] = []
            valid = True
            for product in outcome:
                canonical = _canonical(Chem.MolToSmiles(product))
                if canonical is None:
                    valid = False
                    break
                pieces.extend(_split(canonical))
            if not valid:
                continue
            remainder = [pool[i] for i in indices if i not in combo]
            results.add(tuple(sorted(remainder + pieces)))
    return sorted(results)


@dataclass(frozen=True)
class Mechanism:
    steps: tuple[str, ...]
    intermediates: tuple[tuple[str, ...], ...]

    @property
    def length(self) -> int:
        return len(self.steps)

    def payload(self) -> dict[str, Any]:
        return {
            "steps": list(self.steps),
            "families": [STEP_INDEX[name].family for name in self.steps],
            "citations": [STEP_INDEX[name].citation for name in self.steps],
            "pools": [list(pool) for pool in self.intermediates],
            "length": self.length,
        }


def search_mechanism(
    product: str,
    precursors: Sequence[str],
    *,
    max_depth: int = MAX_DEPTH,
    max_states: int = MAX_STATES,
) -> dict[str, Any]:
    """Breadth-first search for an elementary-step path to the product.

    Breadth first so the shortest explanation is the one returned, and bounded
    so that exhaustion is reported rather than hidden. Exhausting the budget is
    not evidence of anything.
    """
    target = identity(product).smiles
    start = tuple(sorted(identity(p).smiles for p in precursors))
    if target in start:
        return {
            "status": "trivial",
            "reason": "the product is already present among the precursors",
        }
    seen: set[tuple[str, ...]] = {start}
    frontier: list[tuple[tuple[str, ...], tuple[str, ...], tuple[tuple[str, ...], ...]]] = [
        (start, (), ())
    ]
    examined = 0
    for _depth in range(max_depth):
        next_frontier: list[
            tuple[tuple[str, ...], tuple[str, ...], tuple[tuple[str, ...], ...]]
        ] = []
        for pool, path, pools in frontier:
            for step in STEPS:
                for candidate in apply_step(step, pool):
                    if candidate in seen:
                        continue
                    seen.add(candidate)
                    examined += 1
                    trail = (*path, step.name)
                    visited = (*pools, candidate)
                    if any(identity(s).smiles == target for s in candidate):
                        return {
                            "status": "found",
                            "mechanism": Mechanism(trail, visited).payload(),
                            "states_examined": examined,
                        }
                    if examined >= max_states:
                        return {
                            "status": "exhausted",
                            "reason": "state budget reached before the product appeared",
                            "states_examined": examined,
                            "budget": {"max_depth": max_depth, "max_states": max_states},
                        }
                    next_frontier.append((candidate, trail, visited))
        frontier = next_frontier
        if not frontier:
            break
    return {
        "status": "not_found",
        "reason": "the encoded elementary steps do not reach the product",
        "states_examined": examined,
        "budget": {"max_depth": max_depth, "max_states": max_states},
    }


@rule(
    id="L3.mechanism.elementary_path",
    layer="L3",
    summary="Try to express the transformation as a sequence of elementary steps",
    scope=MECHANISM_SCOPE,
    citation="Ingold 1933; Hughes and Ingold; standard polar mechanism taxonomy",
    emits=("consistency", "unknown"),
)
def check_mechanism(product: str, precursors: Sequence[str], **_: Any) -> list[Verdict]:
    try:
        result = search_mechanism(product, precursors)
    except ChemistryError as exc:
        return [
            Verdict(
                rule="L3.mechanism.elementary_path",
                layer="L3",
                kind="unknown",
                claim=str(exc),
                scope=MECHANISM_SCOPE,
            )
        ]
    if result["status"] == "found":
        mechanism = result["mechanism"]
        return [
            Verdict(
                rule="L3.mechanism.elementary_path",
                layer="L3",
                kind="consistency",
                claim=(
                    f"Expressible as {mechanism['length']} elementary steps: "
                    + " then ".join(mechanism["steps"])
                ),
                scope=MECHANISM_SCOPE,
                data=result,
            )
        ]
    return [
        Verdict(
            rule="L3.mechanism.elementary_path",
            layer="L3",
            kind="unknown",
            claim=(
                "The encoded elementary steps do not express this transformation; "
                "no conclusion follows from that"
            ),
            scope=MECHANISM_SCOPE,
            data=result,
        )
    ]
