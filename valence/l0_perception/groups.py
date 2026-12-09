"""Functional group perception, hierarchically.

A flat list of SMARTS does not compose: a rule about carbonyls should fire on an
ester without the rule having to enumerate every carbonyl subtype. Groups
therefore declare a parent, and perception reports a matched group together with
its ancestors.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from typing import Any

from rdkit import Chem

from valence.l0_perception.species import ChemistryError


@dataclass(frozen=True)
class Group:
    name: str
    smarts: str
    parent: str | None
    note: str = ""


#: Chosen for coverage of the dominant corpus classes: amide couplings, Suzuki
#: couplings, Buchwald aminations, deprotections, reductions, esterifications.
GROUP_LIST: tuple[Group, ...] = (
    Group("carbonyl", "[CX3]=[OX1]", None),
    Group("carboxylic_acid", "[CX3](=[OX1])[OX2H1]", "carbonyl"),
    Group("carboxylate", "[CX3](=[OX1])[OX1H0-]", "carbonyl"),
    Group("ester", "[#6][CX3](=[OX1])[OX2H0][#6]", "carbonyl"),
    Group("lactone", "[CX3;R](=[OX1])[OX2H0;R][#6;R]", "ester"),
    Group("amide", "[NX3][CX3](=[OX1])[#6]", "carbonyl"),
    Group("primary_amide", "[NX3H2][CX3](=[OX1])[#6]", "amide"),
    Group("acid_halide", "[CX3](=[OX1])[F,Cl,Br,I]", "carbonyl"),
    Group("anhydride", "[CX3](=[OX1])[OX2][CX3]=[OX1]", "carbonyl"),
    Group("carbamate", "[NX3][CX3](=[OX1])[OX2][#6]", "carbonyl"),
    Group("ketone", "[#6][CX3](=[OX1])[#6]", "carbonyl"),
    Group("aldehyde", "[CX3H1](=[OX1])[#6]", "carbonyl"),
    Group("alcohol", "[#6;!$([#6]=[OX1])][OX2H]", None),
    Group("primary_alcohol", "[CH2X4][OX2H]", "alcohol"),
    Group("phenol", "[c][OX2H]", "alcohol"),
    Group("ether", "[#6;!$([#6]=[OX1])][OX2H0][#6;!$([#6]=[OX1])]", None),
    Group("benzyl_ether", "[OX2H0]([CH2]c1ccccc1)[#6]", "ether"),
    Group("epoxide", "[OX2r3]1[#6r3][#6r3]1", "ether"),
    Group("acetal", "[CX4]([OX2H0][#6])([OX2H0][#6])", "ether"),
    Group("amine", "[NX3;!$([NX3][CX3]=[OX1]);!$([NX3][SX4](=O)=O);!$([NX3+](=O)[O-])]", None),
    Group("primary_amine", "[NX3H2;!$([NX3][CX3]=[OX1])][CX4]", "amine"),
    Group("secondary_amine", "[NX3H1;!$([NX3][CX3]=[OX1])]([CX4])[CX4]", "amine"),
    Group("tertiary_amine", "[NX3H0;!$([NX3][CX3]=[OX1])]([CX4])([CX4])[CX4]", "amine"),
    Group("aniline", "[NX3;!$([NX3][CX3]=[OX1]);!$([NX3+](=O)[O-])][c]", "amine"),
    Group("nitro", "[$([NX3](=[OX1])=[OX1]),$([NX3+](=[OX1])[OX1-])]", None),
    Group("nitrile", "[NX1]#[CX2]", None),
    Group("azide", "[$([NX2]=[NX2+]=[NX1-]),$([NX1-][NX2+]#[NX1])]", None),
    Group("alkene", "[CX3]=[CX3]", None),
    Group("alkyne", "[CX2]#[CX2]", None),
    Group("aryl_halide", "[c][F,Cl,Br,I]", None),
    Group("alkyl_halide", "[CX4][F,Cl,Br,I]", None),
    Group("boronic_acid", "[#6][BX3]([OX2H])[OX2H]", None),
    Group("boronate_ester", "[#6][BX3]([OX2][#6])[OX2][#6]", None),
    Group("thiol", "[#6][SX2H]", None),
    Group("sulfide", "[#6][SX2H0][#6]", None),
    Group("sulfoxide", "[#6][SX3](=[OX1])[#6]", None),
    Group("sulfone", "[#6][SX4](=[OX1])(=[OX1])[#6]", None),
    Group("sulfonamide", "[NX3][SX4](=[OX1])(=[OX1])[#6]", None),
    Group("sulfonate_ester", "[#6][SX4](=[OX1])(=[OX1])[OX2][#6]", None),
    Group("silyl_ether", "[OX2][Si]", "ether"),
)

GROUPS: dict[str, Group] = {g.name: g for g in GROUP_LIST}

#: Protecting groups, kept apart because the route-level rules reason about
#: installation and removal rather than about reactivity.
PROTECTING_GROUPS: dict[str, str] = {
    "boc": "[NX3][CX3](=[OX1])[OX2]C([CH3])([CH3])[CH3]",
    "cbz": "[NX3][CX3](=[OX1])[OX2][CH2]c1ccccc1",
    "acetyl_amide": "[NX3][CX3](=[OX1])[CH3]",
    "benzyl_ether_pg": "[OX2]([CH2]c1ccccc1)[#6]",
    "tbs_ether": "[OX2][Si]([CH3])([CH3])C([CH3])([CH3])[CH3]",
    "tms_ether": "[OX2][Si]([CH3])([CH3])[CH3]",
    "methyl_ester_pg": "[CX3](=[OX1])[OX2][CH3]",
    "thp_ether": "[OX2]([#6])[CX4]1[OX2][CH2][CH2][CH2][CH2]1",
    "acetonide": "[OX2]1[CX4]([CH3])([CH3])[OX2][CX4][CX4]1",
}


@lru_cache(maxsize=4096)
def _pattern(smarts: str) -> Chem.Mol:
    pattern = Chem.MolFromSmarts(smarts)
    if pattern is None:
        raise ChemistryError(f"Uninterpretable SMARTS: {smarts!r}")
    return pattern


@lru_cache(maxsize=4096)
def _mol(smiles: str) -> Chem.Mol:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ChemistryError(f"Uninterpretable SMILES: {smiles!r}")
    return mol


def ancestors(name: str) -> tuple[str, ...]:
    chain: list[str] = []
    current = GROUPS.get(name)
    while current is not None and current.parent is not None:
        chain.append(current.parent)
        current = GROUPS.get(current.parent)
    return tuple(chain)


def matches(smiles: str, name: str) -> tuple[tuple[int, ...], ...]:
    """Atom index tuples where `name` matches, as a sorted tuple."""
    group = GROUPS.get(name)
    smarts = group.smarts if group is not None else PROTECTING_GROUPS.get(name)
    if smarts is None:
        raise KeyError(f"Unknown group {name!r}")
    found = _mol(smiles).GetSubstructMatches(_pattern(smarts), uniquify=True)
    return tuple(sorted(tuple(m) for m in found))


def perceive(smiles: str) -> frozenset[str]:
    """Every group present, including the ancestors of each match."""
    present: set[str] = set()
    mol = _mol(smiles)
    for group in GROUP_LIST:
        if mol.HasSubstructMatch(_pattern(group.smarts)):
            present.add(group.name)
            present.update(ancestors(group.name))
    return frozenset(present)


def protecting_groups(smiles: str) -> frozenset[str]:
    mol = _mol(smiles)
    return frozenset(
        name
        for name, smarts in PROTECTING_GROUPS.items()
        if mol.HasSubstructMatch(_pattern(smarts))
    )


def occurrences(smiles: str, name: str) -> int:
    return len(matches(smiles, name))


def profile(smiles: str) -> dict[str, Any]:
    present = perceive(smiles)
    return {
        "groups": sorted(present),
        "counts": {name: occurrences(smiles, name) for name in sorted(present)},
        "protecting_groups": sorted(protecting_groups(smiles)),
    }
