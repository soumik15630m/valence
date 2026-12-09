"""L0: identity, composition and the reactive-state ensemble.

Two notions of "the same molecule" are needed and they are not the same notion.
`Identity` is exact and citable. `Species` is an ensemble of states, because
mechanistic reasoning needs the reactive tautomer rather than the canonical one:
an enol attacks, the canonical ketone does not.
"""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
from typing import Any

from rdkit import Chem, RDLogger
from rdkit.Chem.MolStandardize import rdMolStandardize

from valence.verdict import digest

RDLogger.DisableLog("rdApp.*")

#: Pinned perception settings. Each of these silently changes which rules fire,
#: so they are versioned and travel with every assessment.
CONVENTIONS: dict[str, Any] = {
    "version": "valence-perception-v1",
    "aromaticity": "rdkit",
    "sanitize": "full",
    "hydrogens": "implicit_from_valence_model_counted_explicitly",
    "max_tautomers": 64,
    "max_transforms": 128,
    "remove_bond_stereo": False,
    "remove_sp3_stereo": False,
    "preserve": "stereo, isotopes, formal charge, radicals, fragments",
}
CONVENTIONS_DIGEST = digest(CONVENTIONS)


class ChemistryError(ValueError):
    """An input could not be perceived under the pinned conventions."""


@dataclass(frozen=True)
class Identity:
    """An exact, citable molecular identity."""

    smiles: str
    formula: str
    charge: int

    def __str__(self) -> str:
        return self.smiles


def hill_formula(counts: Counter[Element], charge: int) -> str:
    """Hill notation from a composition, so the formula needs no extra import."""
    ordered: list[tuple[str, int]] = []
    for symbol in ("C", "H"):
        total = sum(n for (sym, _iso), n in counts.items() if sym == symbol)
        if total:
            ordered.append((symbol, total))
    rest: dict[str, int] = {}
    for (sym, _iso), n in counts.items():
        if sym not in ("C", "H"):
            rest[sym] = rest.get(sym, 0) + n
    ordered.extend(sorted(rest.items()))
    body = "".join(sym if n == 1 else f"{sym}{n}" for sym, n in ordered)
    if charge:
        sign = "+" if charge > 0 else "-"
        body += sign if abs(charge) == 1 else f"{abs(charge)}{sign}"
    return body


def _mol(smiles: str) -> Chem.Mol:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ChemistryError(f"Uninterpretable SMILES: {smiles!r}")
    return mol


def identity(smiles: str) -> Identity:
    """Canonicalise without discarding anything that distinguishes substances.

    No salt stripping, no neutralisation, no tautomer merging. Atom map numbers
    are the one exception: they are labelling, not substance.
    """
    mol = _mol(smiles)
    stripped = Chem.Mol(mol)
    for atom in stripped.GetAtoms():
        atom.SetAtomMapNum(0)
    canonical = Chem.MolToSmiles(stripped, isomericSmiles=True, canonical=True)
    charge = Chem.GetFormalCharge(stripped)
    return Identity(
        smiles=canonical, formula=hill_formula(composition(canonical), charge), charge=charge
    )


#: Element symbol paired with its isotope label; 0 means natural abundance.
Element = tuple[str, int]


def composition(smiles: str) -> Counter[Element]:
    """Full atom composition including hydrogen.

    Hydrogen is counted. ChemLab's heavy-atom inventory is right for its own
    purpose, but a balance equation that drops hydrogen cannot distinguish an
    addition from a substitution.
    """
    mol = _mol(smiles)
    counts: Counter[Element] = Counter()
    for atom in mol.GetAtoms():
        counts[(atom.GetSymbol(), atom.GetIsotope())] += 1
        implicit = atom.GetTotalNumHs(includeNeighbors=False)
        if implicit:
            counts[("H", 0)] += implicit
    return counts


def elements(smiles: str) -> frozenset[str]:
    return frozenset(symbol for symbol, _ in composition(smiles))


def heavy_atoms(smiles: str) -> int:
    return _mol(smiles).GetNumHeavyAtoms()


@dataclass(frozen=True)
class Species:
    """A molecule together with the states it can present to a reaction."""

    identity: Identity
    tautomers: tuple[str, ...]
    resonance: tuple[str, ...]
    composition: Counter[Element]
    radical_electrons: int

    @property
    def smiles(self) -> str:
        return self.identity.smiles

    def states(self) -> tuple[str, ...]:
        """Every distinct state a rule may legitimately match against."""
        return tuple(sorted({self.smiles, *self.tautomers, *self.resonance}))

    def payload(self) -> dict[str, Any]:
        return {
            "identity": self.smiles,
            "formula": self.identity.formula,
            "charge": self.identity.charge,
            "radical_electrons": self.radical_electrons,
            "tautomer_count": len(self.tautomers),
            "resonance_count": len(self.resonance),
        }


def _tautomers(mol: Chem.Mol) -> tuple[str, ...]:
    enumerator = rdMolStandardize.TautomerEnumerator()
    enumerator.SetMaxTautomers(int(CONVENTIONS["max_tautomers"]))
    enumerator.SetMaxTransforms(int(CONVENTIONS["max_transforms"]))
    enumerator.SetRemoveBondStereo(bool(CONVENTIONS["remove_bond_stereo"]))
    enumerator.SetRemoveSp3Stereo(bool(CONVENTIONS["remove_sp3_stereo"]))
    found = enumerator.Enumerate(mol)
    return tuple(sorted({Chem.MolToSmiles(t) for t in found}))


def _resonance(mol: Chem.Mol, limit: int = 8) -> tuple[str, ...]:
    supplier = Chem.ResonanceMolSupplier(mol)
    out: set[str] = set()
    for index, structure in enumerate(supplier):
        if index >= limit:
            break
        if structure is not None:
            out.add(Chem.MolToSmiles(structure))
    return tuple(sorted(out))


def species(smiles: str) -> Species:
    exact = identity(smiles)
    mol = _mol(exact.smiles)
    return Species(
        identity=exact,
        tautomers=_tautomers(mol),
        resonance=_resonance(mol),
        composition=composition(exact.smiles),
        radical_electrons=sum(a.GetNumRadicalElectrons() for a in mol.GetAtoms()),
    )
