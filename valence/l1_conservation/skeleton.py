"""L1/L2: which product atoms and bonds a listed precursor can account for.

Element counting establishes that the atoms exist somewhere among the
precursors. It says nothing about whether the *arrangement* came from anywhere.
A step can balance perfectly and still assert a product skeleton that no listed
precursor contains, which is the difference between "the carbons are present"
and "this ring came from something".

The finding here is bookkeeping, not a refutation. Bond formation is what a
reaction does, so a formed bond is never evidence against a step; an implausible
*number* of them, or a listed precursor that contributes nothing, is a question
worth printing. Those questions are what a caller ranks on.

Coverage is computed by common-substructure search against each precursor
separately and then assigning one embedding per precursor so that no product
atom is claimed twice. That assignment is an optimisation problem: the engine
either proves the maximum or reports that it could not, because a greedy choice
credits the wrong ring and silently invents formed bonds.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from functools import lru_cache
from typing import Any

from rdkit import Chem
from rdkit.Chem import rdFMCS

from valence.l0_perception.species import ChemistryError
from valence.ruleset import SCOPE_RULESET, rule
from valence.verdict import Verdict

#: Pinned and reported with every finding: a coverage number computed under
#: different matching rules is a different number.
MCS_SETTINGS: dict[str, Any] = {
    "atom_compare": "CompareElements",
    "bond_compare": "CompareOrderExact",
    "ring_matches_ring_only": True,
    "match_formal_charge": True,
    "match_isotope": True,
    "complete_rings_only": False,
    "timeout_seconds": 5,
}

#: Enumeration limits. Exceeding either yields `unknown`, never a partial
#: answer presented as a coverage measurement.
MAX_EMBEDDINGS = 400
MAX_ASSIGNMENT_NODES = 200_000

SKELETON_SCOPE = (
    "Common-substructure coverage of the product by the listed precursors under "
    "the recorded matching settings. A formed bond is what a reaction does and "
    "is never a defect; unlisted reagents mean an unsourced fragment may still "
    "have had a source. " + SCOPE_RULESET
)
ROLE_SCOPE = (
    "Contribution is measured in product heavy atoms accounted for. A precursor "
    "contributing none behaves as a reagent or catalyst in this step, which is "
    "ordinary and not a defect. " + SCOPE_RULESET
)


@dataclass(frozen=True)
class Embedding:
    """One way a precursor's common substructure sits on the product."""

    atoms: frozenset[int]
    bonds: frozenset[int]


@lru_cache(maxsize=2048)
def _mol(smiles: str) -> Chem.Mol:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ChemistryError(f"Uninterpretable SMILES: {smiles!r}")
    return mol


def _parameters() -> rdFMCS.MCSParameters:
    params = rdFMCS.MCSParameters()
    params.AtomTyper = rdFMCS.AtomCompare.CompareElements
    params.BondTyper = rdFMCS.BondCompare.CompareOrderExact
    params.Timeout = int(MCS_SETTINGS["timeout_seconds"])
    params.AtomCompareParameters.RingMatchesRingOnly = True
    params.BondCompareParameters.RingMatchesRingOnly = True
    params.AtomCompareParameters.MatchFormalCharge = True
    params.AtomCompareParameters.MatchIsotope = True
    params.AtomCompareParameters.CompleteRingsOnly = False
    params.BondCompareParameters.CompleteRingsOnly = False
    return params


def _embeddings(product: Chem.Mol, precursor: Chem.Mol) -> tuple[Embedding, ...] | None:
    """Every distinct placement of the common substructure, or None if undecided."""
    result = rdFMCS.FindMCS([product, precursor], _parameters())
    if result.canceled:
        return None
    if not result.smartsString or result.numAtoms == 0:
        return ()
    query = Chem.MolFromSmarts(result.smartsString)
    if query is None:
        raise ChemistryError(f"MCS produced uninterpretable SMARTS: {result.smartsString!r}")
    raw = product.GetSubstructMatches(query, uniquify=False, maxMatches=MAX_EMBEDDINGS + 1)
    if len(raw) > MAX_EMBEDDINGS:
        return None
    seen: dict[tuple[frozenset[int], frozenset[int]], Embedding] = {}
    for match in raw:
        bonds = set()
        for bond in query.GetBonds():
            begin, end = match[bond.GetBeginAtomIdx()], match[bond.GetEndAtomIdx()]
            found = product.GetBondBetweenAtoms(begin, end)
            if found is not None:
                bonds.add(found.GetIdx())
        key = (frozenset(match), frozenset(bonds))
        seen.setdefault(key, Embedding(atoms=key[0], bonds=key[1]))
    # Sorted so the reported assignment does not depend on match enumeration order.
    return tuple(
        sorted(seen.values(), key=lambda e: (-len(e.atoms), sorted(e.atoms), sorted(e.bonds)))
    )


def _assign(
    options: Sequence[tuple[str, tuple[Embedding, ...]]],
) -> tuple[dict[str, Embedding | None], bool]:
    """Pick one disjoint embedding per precursor, maximising atoms accounted for.

    Returns the assignment and whether the maximum was proved. A greedy pick is
    not acceptable here: crediting a phenyl to the ring it did not come from
    reports a formed bond that never formed.
    """
    order = sorted(range(len(options)), key=lambda i: (-len(options[i][1]), options[i][0]))
    remaining_best = [0] * (len(order) + 1)
    for position in range(len(order) - 1, -1, -1):
        candidates = options[order[position]][1]
        largest = max((len(e.atoms) for e in candidates), default=0)
        remaining_best[position] = remaining_best[position + 1] + largest

    best_score = -1
    best: tuple[Embedding | None, ...] = ()
    nodes = 0
    exhausted = True

    def walk(position: int, used: frozenset[int], score: int, chosen: tuple[Embedding | None, ...]):
        nonlocal best_score, best, nodes, exhausted
        if not exhausted:
            return
        nodes += 1
        if nodes > MAX_ASSIGNMENT_NODES:
            exhausted = False
            return
        if score + remaining_best[position] <= best_score:
            return
        if position == len(order):
            if score > best_score:
                best_score, best = score, chosen
            return
        candidates = options[order[position]][1]
        for embedding in candidates:
            if not (embedding.atoms & used):
                walk(
                    position + 1,
                    used | embedding.atoms,
                    score + len(embedding.atoms),
                    (*chosen, embedding),
                )
        # A precursor may also account for nothing: it may be a reagent, or the
        # product atoms it would cover are already claimed by another precursor.
        walk(position + 1, used, score, (*chosen, None))

    walk(0, frozenset(), 0, ())
    assignment: dict[str, Embedding | None] = {}
    for slot, index in enumerate(order):
        assignment[options[index][0]] = best[slot] if slot < len(best) else None
    return assignment, exhausted


def coverage(product: str, precursors: Sequence[str]) -> dict[str, Any]:
    """How much of the product skeleton the listed precursors account for."""
    target = _mol(product)
    options: list[tuple[str, tuple[Embedding, ...]]] = []
    undecided: list[str] = []
    for smiles in sorted(set(precursors)):
        found = _embeddings(target, _mol(smiles))
        if found is None:
            undecided.append(smiles)
            continue
        options.append((smiles, found))
    if undecided:
        return {
            "status": "undecided",
            "reason": "common_substructure_search_did_not_finish",
            "precursors_undecided": undecided,
            "settings": MCS_SETTINGS,
        }

    assignment, exhausted = _assign(options)
    if not exhausted:
        return {
            "status": "undecided",
            "reason": "disjoint_assignment_search_space_exceeded",
            "max_nodes": MAX_ASSIGNMENT_NODES,
            "settings": MCS_SETTINGS,
        }

    sourced_atoms: set[int] = set()
    sourced_bonds: set[int] = set()
    contribution: dict[str, int] = {}
    for smiles, embedding in assignment.items():
        atoms = embedding.atoms if embedding else frozenset()
        contribution[smiles] = len(atoms)
        sourced_atoms |= set(atoms)
        sourced_bonds |= set(embedding.bonds if embedding else frozenset())

    formed = []
    for bond in target.GetBonds():
        if bond.GetIdx() in sourced_bonds:
            continue
        begin, end = bond.GetBeginAtom(), bond.GetEndAtom()
        formed.append(
            {
                "atoms": [bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()],
                "elements": sorted([begin.GetSymbol(), end.GetSymbol()]),
                "order": str(bond.GetBondType()),
                "in_ring": bond.IsInRing(),
            }
        )

    # A ring is new if any of its bonds is formed here: a ring fused to a
    # surviving ring shares bonds with it, so requiring every bond to be
    # unsourced would never count the ring that actually closed.
    rings = target.GetRingInfo()
    new_rings = sum(
        1 for ring in rings.BondRings() if any(index not in sourced_bonds for index in ring)
    )
    return {
        "status": "decided",
        "product_atoms": target.GetNumAtoms(),
        "product_bonds": target.GetNumBonds(),
        "atoms_sourced": len(sourced_atoms),
        "bonds_sourced": len(sourced_bonds),
        "atoms_unsourced": sorted(
            index for index in range(target.GetNumAtoms()) if index not in sourced_atoms
        ),
        "formed_bonds": formed,
        "new_rings": new_rings,
        "contribution": contribution,
        "non_contributing": sorted(name for name, count in contribution.items() if count == 0),
        "settings": MCS_SETTINGS,
    }


@rule(
    id="L1.provenance.skeleton",
    layer="L1",
    summary="Report which product bonds no listed precursor accounts for",
    scope=SKELETON_SCOPE,
    citation=(
        "Retrosynthetic disconnection accounting; Corey and Cheng, The Logic of "
        "Chemical Synthesis (1989), on bond sets formed per step"
    ),
    emits=("estimate", "unknown"),
)
def check_skeleton(product: str, precursors: Sequence[str], **_: Any) -> list[Verdict]:
    found = coverage(product, precursors)
    if found["status"] != "decided":
        return [
            Verdict(
                rule="L1.provenance.skeleton",
                layer="L1",
                kind="unknown",
                claim=f"Skeleton coverage undecided: {found['reason']}",
                scope=SKELETON_SCOPE,
                data=found,
            )
        ]
    formed = len(found["formed_bonds"])
    return [
        Verdict(
            rule="L1.provenance.skeleton",
            layer="L1",
            kind="estimate",
            claim=(
                f"The listed precursors account for {found['atoms_sourced']} of "
                f"{found['product_atoms']} product atoms; {formed} product bonds "
                f"and {found['new_rings']} ring(s) are formed in this step"
            ),
            scope=SKELETON_SCOPE,
            data=found,
        )
    ]


@rule(
    id="L2.role.contribution",
    layer="L2",
    summary="Separate the listed precursors that build the product from those that do not",
    scope=ROLE_SCOPE,
    citation="Reagent versus building-block accounting; standard retrosynthetic bookkeeping",
    emits=("estimate", "unknown"),
)
def check_roles(product: str, precursors: Sequence[str], **_: Any) -> list[Verdict]:
    found = coverage(product, precursors)
    if found["status"] != "decided":
        return [
            Verdict(
                rule="L2.role.contribution",
                layer="L2",
                kind="unknown",
                claim=f"Precursor roles undecided: {found['reason']}",
                scope=ROLE_SCOPE,
                data=found,
            )
        ]
    builders = {name: n for name, n in found["contribution"].items() if n}
    return [
        Verdict(
            rule="L2.role.contribution",
            layer="L2",
            kind="estimate",
            claim=(
                f"{len(builders)} of {len(found['contribution'])} listed precursors "
                f"contribute product atoms"
            ),
            scope=ROLE_SCOPE,
            data={
                "contribution": found["contribution"],
                "non_contributing": found["non_contributing"],
                "settings": MCS_SETTINGS,
            },
        )
    ]
