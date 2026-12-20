"""L2: what the transformation does to functional groups, and what it leaves open.

Nothing here refutes. A flat reagent-versus-group incompatibility table is not
sound when the engine is given no conditions, so the honest output is a named
open question rather than a confident rejection. The chemoselectivity obligation
is the valuable part: where a substrate offers several equivalent sites and the
claim implies exactly one reacted, that needs an explanation the record does not
contain, and saying so turns silence into a stated unknown.
"""

from __future__ import annotations

from collections import Counter
from collections.abc import Sequence
from typing import Any

from rdkit import Chem

from valence.l0_perception.groups import occurrences, perceive, protecting_groups
from valence.l1_conservation.balance import map_validity
from valence.ruleset import SCOPE_RULESET, rule
from valence.verdict import Verdict

SELECTIVITY_SCOPE = (
    "Counts equivalent matches of the encoded group patterns. Symmetry, steric "
    "and electronic differentiation between those sites are not assessed, so a "
    "named obligation is an open question and never a defect. " + SCOPE_RULESET
)
DELTA_SCOPE = (
    "Group-level bookkeeping over the encoded patterns only. An observation: "
    "the encoded set is small and a change it does not name may still have "
    "occurred. " + SCOPE_RULESET
)


def bond_edits(mapped_reaction: str) -> dict[str, Any]:
    """Which bonds the map says formed, broke or changed order, and where charge moved.

    This is what an atom map is actually good for. `group_delta` sees the same
    step through the encoded group patterns and so can only report changes
    those patterns name; a map names every atom, so the bond-level answer is
    complete where the map is, which is why both exist.

    Explicit hydrogens leave the question open rather than answered: a reaction
    written with some hydrogens drawn and others implicit gives a bond set that
    is not comparable across the arrow.

    Bonds and formal charges under the supplied map, nothing more. Never a
    mechanism: the map says which atom became which, not how, and an atom the
    product does not carry may have left in an unlisted by-product.
    """
    validity = map_validity(mapped_reaction)
    if validity["status"] != "valid":
        return validity
    left, right = mapped_reaction.split(">>")
    reactants, products = Chem.MolFromSmiles(left), Chem.MolFromSmiles(right)
    if any(a.GetAtomicNum() == 1 for m in (reactants, products) for a in m.GetAtoms()):
        return {"status": "outside_scope", "reason": "explicit_hydrogen_in_a_mapped_reaction"}
    if any(not a.GetAtomMapNum() for a in reactants.GetAtoms()):
        return {"status": "incomplete", "reason": "unmapped_reactant_atoms"}

    def bonds(mol: Chem.Mol) -> dict[tuple[int, int], str]:
        return {
            tuple(  # type: ignore[misc]
                sorted((b.GetBeginAtom().GetAtomMapNum(), b.GetEndAtom().GetAtomMapNum()))
            ): str(b.GetBondType())
            for b in mol.GetBonds()
        }

    before, after = bonds(reactants), bonds(products)
    left_atoms = {a.GetAtomMapNum(): a for a in reactants.GetAtoms()}
    right_atoms = {a.GetAtomMapNum(): a for a in products.GetAtoms()}
    return {
        "status": "observed",
        "formed": [{"maps": list(k), "order": after[k]} for k in sorted(after.keys() - before)],
        "broken": [{"maps": list(k), "order": before[k]} for k in sorted(before.keys() - after)],
        "order_changed": [
            {"maps": list(k), "before": before[k], "after": after[k]}
            for k in sorted(before.keys() & after.keys())
            if before[k] != after[k]
        ],
        "reactant_atoms_absent_from_product": sorted(left_atoms.keys() - right_atoms.keys()),
        "formal_charge_changes": [
            {
                "map": number,
                "before": left_atoms[number].GetFormalCharge(),
                "after": right_atoms[number].GetFormalCharge(),
            }
            for number in sorted(right_atoms)
            if left_atoms[number].GetFormalCharge() != right_atoms[number].GetFormalCharge()
        ],
    }


def group_delta(product: str, precursors: Sequence[str]) -> dict[str, Any]:
    """Which encoded groups the step consumes, installs and leaves alone."""
    before: Counter[str] = Counter()
    for smiles in precursors:
        for name in perceive(smiles):
            before[name] += occurrences(smiles, name)
    after: Counter[str] = Counter()
    for name in perceive(product):
        after[name] += occurrences(product, name)
    names = sorted(set(before) | set(after))
    return {
        "consumed": {n: before[n] - after[n] for n in names if before[n] > after[n]},
        "installed": {n: after[n] - before[n] for n in names if after[n] > before[n]},
        "unchanged": sorted(n for n in names if before[n] == after[n] and before[n]),
        "precursor_counts": {n: before[n] for n in names if before[n]},
        "product_counts": {n: after[n] for n in names if after[n]},
    }


@rule(
    id="L2.transformation.group_delta",
    layer="L2",
    summary="Record which encoded functional groups the step consumes and installs",
    scope=DELTA_SCOPE,
    citation="Functional group bookkeeping; standard substructure perception",
    emits=("estimate",),
)
def check_group_delta(product: str, precursors: Sequence[str], **_: Any) -> list[Verdict]:
    delta = group_delta(product, precursors)
    consumed = ", ".join(sorted(delta["consumed"])) or "nothing encoded"
    installed = ", ".join(sorted(delta["installed"])) or "nothing encoded"
    return [
        Verdict(
            rule="L2.transformation.group_delta",
            layer="L2",
            kind="estimate",
            claim=f"The step consumes {consumed} and installs {installed}",
            scope=DELTA_SCOPE,
            data=delta,
        )
    ]


def selectivity_obligations(product: str, precursors: Sequence[str]) -> list[dict[str, Any]]:
    """Groups consumed fewer times than the substrate offers them.

    One of several equivalent sites reacted and the record does not say which,
    or why. That is an obligation, not an error.
    """
    delta = group_delta(product, precursors)
    out: list[dict[str, Any]] = []
    for name, consumed in sorted(delta["consumed"].items()):
        available = delta["precursor_counts"].get(name, 0)
        if available > consumed:
            sites = {
                smiles: occurrences(smiles, name)
                for smiles in precursors
                if occurrences(smiles, name)
            }
            out.append(
                {
                    "group": name,
                    "available_sites": available,
                    "consumed": consumed,
                    "sites_by_precursor": sites,
                }
            )
    return out


@rule(
    id="L2.selectivity.obligation",
    layer="L2",
    summary="Name the sites a selective claim leaves unexplained",
    scope=SELECTIVITY_SCOPE,
    citation="Chemoselectivity as an evidence obligation; no encoded site model",
    emits=("unknown", "consistency"),
)
def check_selectivity(product: str, precursors: Sequence[str], **_: Any) -> list[Verdict]:
    obligations = selectivity_obligations(product, precursors)
    if not obligations:
        return [
            Verdict(
                rule="L2.selectivity.obligation",
                layer="L2",
                kind="consistency",
                claim="No encoded group was consumed at fewer sites than it occurs",
                scope=SELECTIVITY_SCOPE,
            )
        ]
    return [
        Verdict(
            rule="L2.selectivity.obligation",
            layer="L2",
            kind="unknown",
            claim=(
                f"{obligation['group']} occurs {obligation['available_sites']} times and "
                f"{obligation['consumed']} reacted; which site is unexplained"
            ),
            scope=SELECTIVITY_SCOPE,
            data=obligation,
        )
        for obligation in obligations
    ]


def route_protecting_groups(steps: Sequence[dict[str, Any]]) -> dict[str, Any]:
    """Where each protecting group enters the route and where it leaves."""
    installed: dict[str, list[int]] = {}
    removed: dict[str, list[int]] = {}
    for index, step in enumerate(steps):
        in_product = protecting_groups(step["product"])
        in_precursors: set[str] = set()
        for precursor in step["precursors"]:
            in_precursors |= protecting_groups(precursor)
        for name in sorted(in_precursors - in_product):
            removed.setdefault(name, []).append(index)
        for name in sorted(in_product - in_precursors):
            installed.setdefault(name, []).append(index)
    return {
        "removed_at_steps": {k: v for k, v in sorted(removed.items())},
        "installed_at_steps": {k: v for k, v in sorted(installed.items())},
        "carried_without_removal": sorted(set(installed) - set(removed)),
    }


def route_persistent_groups(steps: Sequence[dict[str, Any]]) -> list[str]:
    """Groups present in every molecule of the route.

    A group that survives every step either is genuinely inert under all of
    them or was never actually exposed. Worth reporting; not a defect.
    """
    if not steps:
        return []
    molecules = [step["product"] for step in steps]
    molecules += [p for step in steps for p in step["precursors"]]
    common = perceive(molecules[0])
    for smiles in molecules[1:]:
        common &= perceive(smiles)
    return sorted(common)


def assess_route_compatibility(steps: Sequence[dict[str, Any]]) -> dict[str, Any]:
    """Cross-step observations a per-step assessment cannot make.

    Per-step consistency does not make a route consistent, but the conditions
    that would decide it are not available to this engine. What is available is
    bookkeeping across the steps, reported as observations.
    """
    if not steps:
        raise ValueError("A route needs at least one step")
    return {
        "steps": len(steps),
        "protecting_groups": route_protecting_groups(steps),
        "persistent_groups": route_persistent_groups(steps),
        "per_step_selectivity_obligations": [
            selectivity_obligations(step["product"], step["precursors"]) for step in steps
        ],
        "scope": (
            "Observations only. No condition model is applied across steps, so a "
            "cross-step incompatibility is neither asserted nor excluded"
        ),
    }
