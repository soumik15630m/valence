"""L2: does the bond this step forms join an atom that attacks to one attacked.

This is the sharp form of a question the mixture layer can only ask loosely.
`L3.mixture.reactive_pair` asks whether anything in the pot could couple;
nothing in the answer is tied to the step that was actually claimed. Here the
atom map says which atoms joined, and the question becomes a statement about
those two atoms rather than about the flask.

Nothing here refutes, and the `emits` tuple says so. Three separate reasons, any
one of which would be enough:

1. The role table is incomplete, and the families it does not encode - radical,
   pericyclic, organometallic, redox - form bonds between atoms it perceives as
   inert. Measured: see `docs/reactivity-scope.md`.
2. No conditions are supplied and no barrier is computed, so a complementary
   pair is not a reason the step proceeds either.
3. The map is an auxiliary input that can be absent or wrong. A finding that
   rests on it must degrade to `unknown` when it is missing, never to a pass
   and never to a refutation.

So a complementary pair is a consistency and its absence is an open question.
"""

from __future__ import annotations

from collections.abc import Sequence
from typing import Any

from rdkit import Chem

from valence.l0_perception.roles import (
    ROLE_TABLE_DIGEST,
    ROLE_TABLE_VERSION,
    perceive_mol,
)
from valence.l0_perception.species import ChemistryError, identity
from valence.ruleset import SCOPE_REPRESENTED, rule
from valence.verdict import Verdict

POLAR_PAIR_SCOPE = (
    "The supplied atom map and the encoded role table only. A complementary "
    "pair means the two atoms joined are perceived as one that can be attacked "
    "and one that can attack; it is not a finding that the step proceeds, since "
    "no conditions are supplied and no barrier is computed. The absence of a "
    "pair is not a finding either: the role table is incomplete, and radical, "
    "pericyclic, organometallic and redox bond formation are not encoded in it. "
    "Only bonds formed between atoms from two different precursors are "
    "examined; intramolecular bond formation is outside this scope. "
    + SCOPE_REPRESENTED
)


def _fragment_of(mol: Chem.Mol) -> dict[int, int]:
    """Atom index to the index of the precursor fragment it belongs to."""
    return {
        atom: fragment
        for fragment, atoms in enumerate(Chem.GetMolFrags(mol))
        for atom in atoms
    }


def formed_bonds(mapped_reaction: str) -> dict[str, Any]:
    """Bonds present in the product that join atoms from two different precursors.

    A bond counts as formed when the two mapped atoms carry no bond between them
    on the reactant side. Restricting to atoms in different fragments is what
    makes the result a statement about two molecules meeting.
    """
    if ">>" not in mapped_reaction:
        raise ChemistryError("A mapped reaction must contain '>>'")
    left, right = mapped_reaction.split(">>")
    reactants, products = Chem.MolFromSmiles(left), Chem.MolFromSmiles(right)
    if reactants is None or products is None:
        raise ChemistryError("Uninterpretable mapped reaction")

    reactant_atom: dict[int, int] = {}
    for atom in reactants.GetAtoms():
        number = atom.GetAtomMapNum()
        if number:
            reactant_atom[number] = atom.GetIdx()
    if any(atom.GetAtomMapNum() == 0 for atom in products.GetAtoms()):
        return {"status": "incomplete", "reason": "unmapped_product_atoms", "bonds": []}

    fragment = _fragment_of(reactants)
    bonds: list[dict[str, int]] = []
    for bond in products.GetBonds():
        begin = bond.GetBeginAtom().GetAtomMapNum()
        end = bond.GetEndAtom().GetAtomMapNum()
        if begin not in reactant_atom or end not in reactant_atom:
            # A product atom with no precursor origin; L1.provenance.atom_map
            # is the rule that reports that, and it is not re-decided here.
            continue
        left_atom, right_atom = reactant_atom[begin], reactant_atom[end]
        # Different fragments is the whole test. Two atoms in different
        # connected components carry no bond between them by construction, so
        # asking whether the reactants already had this one would never fire.
        if fragment[left_atom] == fragment[right_atom]:
            continue
        bonds.append(
            {
                "left_map": begin,
                "right_map": end,
                "left_atom": left_atom,
                "right_atom": right_atom,
                "left_precursor": fragment[left_atom],
                "right_precursor": fragment[right_atom],
            }
        )
    return {
        "status": "read",
        "bonds": sorted(bonds, key=lambda b: (b["left_map"], b["right_map"])),
    }


def _roles_at(reactants: Chem.Mol) -> tuple[dict[int, set[str]], dict[int, set[str]]]:
    attacked: dict[int, set[str]] = {}
    attacking: dict[int, set[str]] = {}
    for match in perceive_mol(reactants):
        target = attacked if match.role == "electrophile" else attacking
        target.setdefault(match.centre, set()).add(match.name)
    return attacked, attacking


def polar_pairing(mapped_reaction: str) -> dict[str, Any]:
    """For each intermolecular bond formed, whether its two atoms complement."""
    found = formed_bonds(mapped_reaction)
    if found["status"] != "read":
        return found
    reactants = Chem.MolFromSmiles(mapped_reaction.split(">>")[0])
    if reactants is None:
        raise ChemistryError("Uninterpretable mapped reaction")
    attacked, attacking = _roles_at(reactants)

    assessed: list[dict[str, Any]] = []
    for bond in found["bonds"]:
        left, right = bond["left_atom"], bond["right_atom"]
        directions = []
        for electrophile, nucleophile in ((left, right), (right, left)):
            if electrophile in attacked and nucleophile in attacking:
                directions.append(
                    {
                        "attacked_atom": electrophile,
                        "attacked_sites": sorted(attacked[electrophile]),
                        "attacking_atom": nucleophile,
                        "attacking_sites": sorted(attacking[nucleophile]),
                    }
                )
        assessed.append({**bond, "complementary": directions})
    return {"status": "read", "bonds": assessed}


@rule(
    id="L2.reactivity.polar_pair",
    layer="L2",
    summary="Check whether the bond the step forms joins complementary perceived roles",
    scope=POLAR_PAIR_SCOPE,
    citation=f"Polar bond formation; Ingold 1933. Role perception: {ROLE_TABLE_VERSION}",
    emits=("consistency", "unknown"),
)
def check_polar_pair(
    product: str, precursors: Sequence[str], *, mapped_reaction: str | None = None, **_: Any
) -> list[Verdict]:
    def unknown(claim: str, data: dict[str, Any] | None = None) -> list[Verdict]:
        return [
            Verdict(
                rule="L2.reactivity.polar_pair",
                layer="L2",
                kind="unknown",
                claim=claim,
                scope=POLAR_PAIR_SCOPE,
                data=data or {},
            )
        ]

    if mapped_reaction is None:
        return unknown("No atom map was supplied, so no bond can be identified")
    try:
        # Shape before content: splitting on an arrow that is not there hands
        # the whole string to the identity check, which then reports an
        # unreadable molecule instead of a malformed reaction.
        if ">>" not in mapped_reaction:
            raise ChemistryError("A mapped reaction must contain '>>'")
        # A map for a different transformation would answer a question nobody
        # asked, and silently: the atoms would pair and the verdict would read
        # as being about this step.
        if identity(mapped_reaction.split(">>")[-1]).smiles != identity(product).smiles:
            return unknown("The supplied atom map describes a different product")
        result = polar_pairing(mapped_reaction)
    except ChemistryError as exc:
        return unknown(str(exc))

    if result["status"] != "read":
        return unknown(f"The supplied atom map is {result['status']}: {result['reason']}", result)
    if not result["bonds"]:
        return unknown(
            "No bond between atoms of two different precursors is formed, so there is "
            "no pairing to assess",
            result,
        )

    verdicts: list[Verdict] = []
    for bond in result["bonds"]:
        shared = {
            "role_table": ROLE_TABLE_VERSION,
            "role_table_digest": ROLE_TABLE_DIGEST,
            **bond,
        }
        if bond["complementary"]:
            direction = bond["complementary"][0]
            verdicts.append(
                Verdict(
                    rule="L2.reactivity.polar_pair",
                    layer="L2",
                    kind="consistency",
                    claim=(
                        f"The bond formed between precursors {bond['left_precursor']} and "
                        f"{bond['right_precursor']} joins a centre that can be attacked to "
                        "one that can attack"
                    ),
                    scope=POLAR_PAIR_SCOPE,
                    derivation=(
                        f"Attacked: atom {direction['attacked_atom']} as "
                        f"{', '.join(direction['attacked_sites'])}",
                        f"Attacking: atom {direction['attacking_atom']} as "
                        f"{', '.join(direction['attacking_sites'])}",
                        "Complementary roles do not establish that the step proceeds",
                    ),
                    data=shared,
                )
            )
            continue
        verdicts.append(
            Verdict(
                rule="L2.reactivity.polar_pair",
                layer="L2",
                kind="unknown",
                claim=(
                    f"The bond formed between precursors {bond['left_precursor']} and "
                    f"{bond['right_precursor']} joins atoms with no complementary perceived "
                    "roles; the encoded table does not cover every way a bond forms"
                ),
                scope=POLAR_PAIR_SCOPE,
                data=shared,
            )
        )
    return verdicts
