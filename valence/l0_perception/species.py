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
from rdkit.Chem.rdEnumerateStereoisomers import (
    StereoEnumerationOptions,
    StereoisomerEnumerator,
)

from valence.l0_perception.written_stereo import (
    noncanonical_geometries,
    stereogenic_cumulenes,
    unrepresentable_trans_rings,
)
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

#: What an identity admits and what it refuses. Separate from CONVENTIONS
#: because a consumer keys stored artifacts on these strings: a change here
#: invalidates every key that was derived under the old policy, and that has to
#: be visible as a version rather than inferred from behaviour.
#: The version does not move for the unrepresentable-stereo refusals, and the
#: reason is that no identity changed. `preserve` has always said stereo is
#: preserved; silently canonicalising a trans ring bond or a cumulene
#: configuration away broke that promise, and refusing is how the stated
#: contract is kept rather than a new contract. Every input still admitted
#: canonicalises to exactly the string it did before, so no stored key is stale
#: - the admitted set narrows to what v1 always claimed it was. The digest does
#: move, which is the signal a consumer binds to.
IDENTITY_POLICY: dict[str, Any] = {
    "version": "valence-identity-v1",
    "map_numbers": "removed; labelling, not substance",
    "refuses": (
        "query atoms, wildcard atoms, enhanced stereo groups, CXSMILES, "
        "unrepresentable_stereo: a configuration the canonical form drops, being "
        "a double bond written trans in a ring too small to hold one or a stated "
        "cumulene configuration, "
        "noncanonical_stereo: a written square planar, trigonal bipyramidal or "
        "octahedral geometry, kept but not reduced to one key per substance"
    ),
    "outside_scope": (
        "atropisomerism, planar chirality, metal coordination geometry, spin "
        "state and explicitly unknown stereo: SMILES cannot state them, so an "
        "identity cannot carry them and absence is not a claim they are absent"
    ),
    "stereo": "as the sanitiser assigns it; perception never reorders the output",
    "idempotent": "canonical output must be its own fixed point",
    "preserve": "stereo, isotopes, formal charge, radicals, fragments",
}
IDENTITY_POLICY_DIGEST = digest(IDENTITY_POLICY)

#: Above this many unassigned centres the readings are not enumerated. The
#: answer then says so rather than guessing: 2^11 readings per side is already
#: past the point where an overlap means much.
MAX_ENUMERATED_CENTRES = 10


class ChemistryError(ValueError):
    """An input could not be perceived under the pinned conventions.

    `reason` is a slug a consumer can branch on. Without it a caller that keeps
    its own status vocabulary has to match on the message text, which makes the
    wording of an error part of the interface.
    """

    def __init__(self, message: str, reason: str = "uninterpretable") -> None:
        super().__init__(message)
        self.reason = reason


@dataclass(frozen=True)
class Identity:
    """An exact, citable molecular identity."""

    smiles: str
    formula: str
    charge: int
    specified_stereo: bool = False
    unspecified_stereo: bool = False
    #: The input carried atom map numbers. They are labelling and were removed,
    #: but a caller that wants to cite the labelled spelling needs to know.
    was_mapped: bool = False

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
    """The one admission gate. Everything in this layer parses through it.

    Admission belongs here and not in `identity`, because a caller that only
    wants a composition would otherwise reach the count of a wildcard through a
    door identity keeps shut, and read the answer as chemistry.
    """
    mol = Chem.MolFromSmiles(smiles)
    # The parser accepts the empty string and returns a molecule with no atoms.
    # Nothing is not a substance, and letting it through makes it a valid
    # precursor that supplies no element, which reads as a chemical finding.
    if mol is None or mol.GetNumAtoms() == 0:
        raise ChemistryError(f"Uninterpretable SMILES: {smiles!r}", "uninterpretable")
    # The SMILES parser expresses a query only as the wildcard; richer query
    # syntax ([c,n], [#6;R]) fails to parse and is already refused above.
    if any(atom.GetAtomicNum() == 0 for atom in mol.GetAtoms()):
        raise ChemistryError(
            f"Query and wildcard atoms are not substances: {smiles!r}", "not_a_substance"
        )
    if mol.GetStereoGroups() or "|" in smiles:
        raise ChemistryError(
            f"Enhanced stereo and CXSMILES are outside identity: {smiles!r}", "outside_identity"
        )
    # A written metal geometry is kept but not made canonical: the permutation
    # index follows the input's atom order, so one octahedral complex has
    # twenty-one identities and each is its own fixed point. An identity that is
    # not a function of the substance is worse than an absent one, because stock
    # matching and deduplication compare these strings and would silently miss.
    geometries = noncanonical_geometries(mol)
    if geometries:
        named = ", ".join(sorted({entry["geometry"] for entry in geometries}))
        raise ChemistryError(
            f"A {named} centre is written but not canonicalised, so one substance "
            f"takes several identities: {smiles!r}",
            "noncanonical_stereo",
        )
    # Canonicalisation drops a ring double bond's configuration below an
    # eight-membered ring. Where the input wrote trans, the molecule that
    # survives is a different substance - an isolable one in place of one that
    # is not - so accepting it would answer about a species nobody proposed.
    # Refusing is the only honest option: there is no canonical form to give.
    lost = unrepresentable_trans_rings(smiles)
    if lost:
        rings = ", ".join(str(entry["ring_size"]) for entry in lost)
        raise ChemistryError(
            f"A double bond written trans in a ring of {rings} cannot be represented, "
            f"and is not an isolable substance: {smiles!r}",
            "unrepresentable_stereo",
        )
    # The same loss along a cumulated run, at every size. Unlike a small ring
    # neither reading is excluded by strain, so a stated configuration always
    # names a substance the canonical form cannot distinguish from its partner.
    stated = [entry for entry in stereogenic_cumulenes(smiles, mol) if entry["stated"]]
    if stated:
        kinds = ", ".join(sorted({entry["configuration"] for entry in stated}))
        raise ChemistryError(
            f"A cumulated double bond's {kinds} configuration cannot be represented: {smiles!r}",
            "unrepresentable_stereo",
        )
    return mol


def identity(smiles: str) -> Identity:
    """Canonicalise without discarding anything that distinguishes substances.

    No salt stripping, no neutralisation, no tautomer merging. Atom map numbers
    are the one exception: they are labelling, not substance.

    `_mol` refuses what is not a substance. Identity adds one refusal of its
    own: a spelling that is not its own fixed point gives one substance two
    keys, which is how a stock snapshot stops matching itself.
    """
    mol = _mol(smiles)
    was_mapped = any(atom.GetAtomMapNum() for atom in mol.GetAtoms())
    stripped = Chem.Mol(mol)
    for atom in stripped.GetAtoms():
        atom.SetAtomMapNum(0)
    # FindPotentialStereo mutates its argument: on a fused ring it reorders the
    # stereo descriptors, and a MolToSmiles afterwards emits a different, still
    # idempotent spelling that plain RDKit never produces. The copy is what
    # keeps that side effect out of the canonical string.
    found = list(Chem.FindPotentialStereo(Chem.Mol(stripped)))
    charge = Chem.GetFormalCharge(stripped)
    canonical = Chem.MolToSmiles(stripped, isomericSmiles=True, canonical=True)
    again = Chem.MolFromSmiles(canonical)
    if again is None:
        raise ChemistryError(
            f"RDKit rejected its own canonical output for {smiles!r}", "not_a_fixed_point"
        )
    # Not hypothetical: some fused polyol cages canonicalise in a two-cycle
    # under the pinned RDKit, so neither spelling is a key. Refusing beats
    # publishing whichever of the two a caller happened to reach first.
    if Chem.MolToSmiles(again, isomericSmiles=True, canonical=True) != canonical:
        raise ChemistryError(
            f"Canonical form is not a fixed point for {smiles!r}", "not_a_fixed_point"
        )
    return Identity(
        smiles=canonical,
        formula=hill_formula(composition(canonical), charge),
        charge=charge,
        specified_stereo=any(str(centre.specified) == "Specified" for centre in found),
        # FindPotentialStereo reports no centre on a cumulene, so without this
        # an unstated allene reads as a molecule with no stereochemistry rather
        # than one whose configuration nobody gave. Admission has already
        # refused the stated spellings, so anything left here is unstated.
        unspecified_stereo=any(str(centre.specified) == "Unspecified" for centre in found)
        or bool(stereogenic_cumulenes(smiles, stripped)),
        was_mapped=was_mapped,
    )


def without_stereo(smiles: str) -> str:
    """The same connectivity with every stereo assignment dropped.

    Not an identity and never a key: two stereoisomers are different substances
    and share this string. It names the question "are these the same molecule
    apart from stereochemistry", which both a flat comparison and a consumer
    preparing input for a stereo-blind model need to ask the same way.
    """
    flat = _mol(identity(smiles).smiles)
    Chem.RemoveStereochemistry(flat)
    return str(Chem.MolToSmiles(flat, isomericSmiles=True, canonical=True))


def stereo_relation(left: str, right: str) -> str:
    """How two identities relate stereochemically.

    `exact` and `different` are decisions. `compatible_missing_stereo` says one
    side left a centre unspecified and the other's assignment is among the
    readings that leaves open, which is weaker than agreement and must not be
    read as it. `indeterminate` means too many centres were unassigned to
    enumerate, which is a limit of this procedure and not a finding.
    """
    first, second = identity(left), identity(right)
    if first.smiles == second.smiles:
        return "exact"
    left_mol, right_mol = _mol(first.smiles), _mol(second.smiles)
    if without_stereo(first.smiles) != without_stereo(second.smiles):
        return "different"
    if not (first.unspecified_stereo or second.unspecified_stereo):
        return "different"
    unassigned = max(
        sum(
            str(centre.specified) == "Unspecified"
            for centre in Chem.FindPotentialStereo(Chem.Mol(mol))
        )
        for mol in (left_mol, right_mol)
    )
    if unassigned > MAX_ENUMERATED_CENTRES:
        return "indeterminate"
    options = StereoEnumerationOptions(onlyUnassigned=True, unique=True, maxIsomers=1024)
    readings = [
        {
            Chem.MolToSmiles(isomer, isomericSmiles=True)
            for isomer in StereoisomerEnumerator(mol, options=options)
        }
        for mol in (left_mol, right_mol)
    ]
    return "compatible_missing_stereo" if readings[0] & readings[1] else "different"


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
    """Which elements a species contains, by symbol, ignoring how many.

    Isotope labels are dropped here: `composition` keeps the counts and the
    labels for anything that has to account for atoms.
    """
    return frozenset(symbol for symbol, _ in composition(smiles))


def heavy_atoms(smiles: str) -> int:
    """How many non-hydrogen atoms a species has, across every fragment.

    A size, never a measure of how much of a target a precursor accounts for:
    a salt counts its counterion, and a protecting group counts too.
    """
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


def _tautomer_enumerator() -> rdMolStandardize.TautomerEnumerator:
    """One enumerator for every tautomer question asked here.

    The bounds change which tautomers are reachable, so two callers using two
    sets of bounds can disagree about whether one substance is a tautomer of
    another. They come from the pinned conventions and nowhere else.
    """
    enumerator = rdMolStandardize.TautomerEnumerator()
    enumerator.SetMaxTautomers(int(CONVENTIONS["max_tautomers"]))
    enumerator.SetMaxTransforms(int(CONVENTIONS["max_transforms"]))
    enumerator.SetRemoveBondStereo(bool(CONVENTIONS["remove_bond_stereo"]))
    enumerator.SetRemoveSp3Stereo(bool(CONVENTIONS["remove_sp3_stereo"]))
    return enumerator


def _tautomers(mol: Chem.Mol) -> tuple[str, ...]:
    found = _tautomer_enumerator().Enumerate(mol)
    return tuple(sorted({Chem.MolToSmiles(t) for t in found}))


def tautomer_relation(left: str, right: str) -> str:
    """Whether two substances differ only in where a proton sits.

    Never an identity. A tautomer is a different substance with its own
    canonical form, and merging the two is exactly what identity-v1 refuses to
    do; this relation exists so a consumer can say "these differ only in a
    proton's place" without that becoming a claim that they are the same thing.

    `outside_scope` is returned for a specified stereocentre or an isotope
    label, because the enumerator may move either and the answer would then be
    about the enumeration rather than the substance. `indeterminate` means the
    enumeration hit its pinned bound, which is a limit of this procedure and
    not a finding about the molecules.
    """
    first, second = identity(left), identity(right)
    if first.smiles == second.smiles:
        return "exact"
    representatives: list[str] = []
    for side in (first, second):
        mol = _mol(side.smiles)
        if side.specified_stereo or any(atom.GetIsotope() for atom in mol.GetAtoms()):
            return "outside_scope"
        enumerator = _tautomer_enumerator()
        found = enumerator.Enumerate(mol)
        if str(found.status) != "Completed":
            return "indeterminate"
        representatives.append(
            str(Chem.MolToSmiles(enumerator.PickCanonical(found), isomericSmiles=True))
        )
    return "shared_tautomer" if representatives[0] == representatives[1] else "different_tautomer"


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
