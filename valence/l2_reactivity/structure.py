"""L2: structural plausibility of the proposed species.

The reactivity findings a chemist would most like - "those conditions would
destroy that group" - are not soundly refutable here, because the engine is
given no conditions and because protecting groups, mild variants and
chemoselectivity all defeat a flat incompatibility table. What is soundly
refutable is a proposed molecule that cannot exist as an isolable species.
Retrosynthesis models do propose these, and nothing else in the stack notices.

Every rule carries a ring-size guard. Strained systems that are isolable -
cyclopropene, cyclooctyne, norbornene - must pass, so the guards are the
difference between a useful rule and one that refutes real chemistry.
"""

from __future__ import annotations

from collections.abc import Sequence
from typing import Any

from rdkit import Chem

from valence.l0_perception.groups import _mol, _pattern
from valence.ruleset import rule
from valence.verdict import Verdict

#: Bredt's rule holds for bridged bicyclics below roughly eight ring atoms;
#: above that the bridgehead alkene becomes accessible (anti-Bredt alkenes are
#: isolable in larger systems).
MAX_ANTI_BREDT_RING = 7

#: Cyclooctyne is isolable and cycloheptyne is not.
MAX_STRAINED_ALKYNE_RING = 7

ISOLABLE_SCOPE = (
    "An isolable species under ordinary preparative conditions. A transient "
    "intermediate, a matrix-isolated species or one held by extreme steric "
    "protection is outside this scope"
)


def _ring_sizes(mol: Chem.Mol, index: int) -> list[int]:
    info = mol.GetRingInfo()
    return [len(ring) for ring in info.AtomRings() if index in ring]


def anti_bredt_bridgeheads(smiles: str) -> list[dict[str, Any]]:
    """Double bonds at the bridgehead of a small bridged bicyclic system.

    A bridgehead here is an atom in two rings carrying three ring bonds. The
    guard is the largest ring through that atom, so norbornene - whose alkene
    sits in a ring but not at a bridgehead - is untouched.
    """
    mol = _mol(smiles)
    found: list[dict[str, Any]] = []
    for match in mol.GetSubstructMatches(_pattern("[#6;R2;x3]=[#6]")):
        bridgehead = match[0]
        sizes = _ring_sizes(mol, bridgehead)
        if sizes and max(sizes) <= MAX_ANTI_BREDT_RING:
            found.append(
                {
                    "bridgehead_atom": bridgehead,
                    "ring_sizes_through_bridgehead": sorted(sizes),
                }
            )
    return found


def strained_ring_alkynes(smiles: str) -> list[dict[str, Any]]:
    """Triple bonds inside a ring too small to accommodate them."""
    mol = _mol(smiles)
    found: list[dict[str, Any]] = []
    for match in mol.GetSubstructMatches(_pattern("[#6;R]#[#6;R]")):
        sizes = sorted(set(_ring_sizes(mol, match[0])) & set(_ring_sizes(mol, match[1])))
        if sizes and min(sizes) <= MAX_STRAINED_ALKYNE_RING:
            found.append({"atoms": list(match), "shared_ring_sizes": sizes})
    return found


def antiaromatic_cyclobutadienes(smiles: str) -> list[dict[str, Any]]:
    """Four-membered fully conjugated carbocycles."""
    mol = _mol(smiles)
    found: list[dict[str, Any]] = []
    for match in mol.GetSubstructMatches(_pattern("[#6;R]1=[#6;R][#6;R]=[#6;R]1")):
        if any(
            len(ring) == 4 and set(match) <= set(ring) for ring in mol.GetRingInfo().AtomRings()
        ):
            found.append({"atoms": sorted(match)})
    return found


def structural_report(smiles: str) -> dict[str, Any]:
    return {
        "anti_bredt": anti_bredt_bridgeheads(smiles),
        "strained_ring_alkyne": strained_ring_alkynes(smiles),
        "antiaromatic_four_ring": antiaromatic_cyclobutadienes(smiles),
    }


_FINDINGS: tuple[tuple[str, str, str, str], ...] = (
    (
        "anti_bredt",
        "a double bond at the bridgehead of a bridged bicyclic system",
        "Bredt's rule; Bredt, Justus Liebigs Ann. Chem. 1924, 437, 1",
        f"bridged bicyclics whose largest bridgehead ring has at most {MAX_ANTI_BREDT_RING} atoms",
    ),
    (
        "strained_ring_alkyne",
        "a triple bond inside a ring too small to accommodate it",
        "Ring strain in cycloalkynes; cyclooctyne is the smallest isolable case",
        f"rings of at most {MAX_STRAINED_ALKYNE_RING} atoms",
    ),
    (
        "antiaromatic_four_ring",
        "a fully conjugated four-membered carbocycle",
        "Antiaromaticity; Breslow, Acc. Chem. Res. 1973, 6, 393",
        "four-membered fully conjugated carbocycles",
    ),
)

STRUCTURE_SCOPE = {
    key: f"Applies to {applies}. {ISOLABLE_SCOPE}" for key, _, _, applies in _FINDINGS
}


@rule(
    id="L2.structure.isolable",
    layer="L2",
    summary="A proposed species must be capable of existing as an isolable compound",
    scope=(
        "Three encoded strain and antiaromaticity findings, each with a ring-size "
        f"guard. {ISOLABLE_SCOPE}. The encoded set is small, so absence of a "
        "finding says nothing"
    ),
    citation="Bredt 1924; Breslow 1973; cycloalkyne ring strain",
    emits=("refutation", "consistency", "error"),
    subject="species",
)
def check_isolable(product: str, precursors: Sequence[str], **_: Any) -> list[Verdict]:
    verdicts: list[Verdict] = []
    for label, smiles in [("product", product), *[("precursor", p) for p in precursors]]:
        try:
            report = structural_report(smiles)
        except Exception as exc:
            verdicts.append(
                Verdict(
                    rule="L2.structure.isolable",
                    layer="L2",
                    kind="error",
                    claim=f"{type(exc).__name__}: {exc}",
                    scope=STRUCTURE_SCOPE["anti_bredt"],
                )
            )
            continue
        for key, description, citation, _applies in _FINDINGS:
            hits = report[key]
            if not hits:
                continue
            verdicts.append(
                Verdict(
                    rule="L2.structure.isolable",
                    layer="L2",
                    kind="refutation",
                    claim=f"The {label} {smiles} contains {description}",
                    scope=STRUCTURE_SCOPE[key],
                    derivation=(
                        f"Finding: {key}",
                        f"Matched atoms and ring sizes: {hits}",
                        f"Basis: {citation}",
                    ),
                    data={"role": label, "smiles": smiles, "finding": key, "matches": hits},
                )
            )
    if verdicts:
        return verdicts
    return [
        Verdict(
            rule="L2.structure.isolable",
            layer="L2",
            kind="consistency",
            claim="No encoded strain or antiaromaticity finding applies",
            scope=(
                "Three encoded findings only. The encoded set is small, so absence "
                "of a finding says nothing"
            ),
            data={"species_checked": 1 + len(precursors)},
        )
    ]
