"""L0: configurations the canonical form cannot carry.

Sanitisation discards the configuration of a ring double bond once the ring has
fewer than eight atoms. `C1C/C=C/CCC1` and `C1C/C=C\\CCC1` both become
`C1=CCCCCC1`, so trans- and cis-cycloheptene arrive as one molecule with one
identity, and `specified_stereo` reads false for an input that stated it.

Below the threshold that loss is not symmetric. A ring of seven atoms or fewer
admits only the cis geometry, so dropping a cis marker says the same thing a
different way and nothing is lost. Dropping a trans marker replaces a species
that cannot be isolated with one that can, which is a different substance. That
asymmetry is why admission refuses the one and not the other: refusing both
would reject the ordinary spelling of ordinary compounds.

This reads the SMILES as written, which nothing else in the engine does. It has
to: by the time there is a molecule to inspect, the distinction is gone.
"""

from __future__ import annotations

from typing import Any

from rdkit import Chem

#: trans-Cyclooctene is isolable and was resolved into enantiomers;
#: trans-cycloheptene is generated at low temperature and dimerises on warming.
#: Above this size the toolkit keeps the configuration and there is nothing to
#: refuse; at or below it, the configuration is lost and trans is not a
#: substance.
MAX_TRANS_CYCLOALKENE_RING = 7

#: The only characters that can state a double-bond configuration in SMILES.
#: Checked before parsing because admission runs on every species the engine
#: ever sees and almost none of them carry one.
DIRECTION_MARKERS = ("/", "\\")


def as_written(smiles: str) -> Chem.Mol | None:
    """The molecule with the configuration it was written with.

    The direction flags survive an unsanitised parse, and
    `SetBondStereoFromDirections` interprets them whatever order the ring was
    spelled in, which hand-reading the slashes does not.
    """
    mol = Chem.MolFromSmiles(smiles, sanitize=False)
    if mol is None:
        return None
    mol.UpdatePropertyCache(strict=False)
    Chem.FastFindRings(mol)
    Chem.SetBondStereoFromDirections(mol)
    return mol


def ring_path_is_trans(mol: Chem.Mol, bond: Chem.Bond, ring: tuple[int, ...]) -> bool | None:
    """Whether the ring continuations sit on opposite sides of a double bond.

    `GetStereo` is reported against `GetStereoAtoms`, which are whichever
    neighbours carried a direction flag - the exocyclic substituent as readily as
    the ring. Strain is a property of the ring path, so each reference atom that
    is not the ring neighbour inverts the reading. Returns None when the input
    claimed no configuration, which is not a claim that it is cis.
    """
    stereo = bond.GetStereo()
    if stereo not in (Chem.BondStereo.STEREOTRANS, Chem.BondStereo.STEREOCIS):
        return None
    ends = (bond.GetBeginAtomIdx(), bond.GetEndAtomIdx())
    flips = 0
    for reference in bond.GetStereoAtoms():
        neighbours = {n.GetIdx() for n in mol.GetAtomWithIdx(reference).GetNeighbors()}
        owner = next((end for end in ends if end in neighbours), None)
        if owner is None:
            return None
        adjacent = {n.GetIdx() for n in mol.GetAtomWithIdx(owner).GetNeighbors()}
        in_ring = [index for index in ring if index not in ends and index in adjacent]
        if reference not in in_ring:
            flips += 1
    return (stereo == Chem.BondStereo.STEREOTRANS) != (flips % 2 == 1)


def unrepresentable_trans_rings(smiles: str) -> list[dict[str, Any]]:
    """Double bonds written trans inside a ring that cannot hold one.

    The smallest ring containing the bond is the constraint: a trans bond in a
    six-ring is impossible whatever larger ring it also belongs to.
    """
    if not any(marker in smiles for marker in DIRECTION_MARKERS):
        return []
    mol = as_written(smiles)
    if mol is None:
        return []
    rings = mol.GetRingInfo().AtomRings()
    found: list[dict[str, Any]] = []
    for bond in mol.GetBonds():
        # An aromatic bond is typed AROMATIC and never DOUBLE on this parse, so
        # there is nothing further to exclude.
        if bond.GetBondType() != Chem.BondType.DOUBLE:
            continue
        ends = (bond.GetBeginAtomIdx(), bond.GetEndAtomIdx())
        holding = [ring for ring in rings if ends[0] in ring and ends[1] in ring]
        if not holding:
            continue
        smallest = min(holding, key=len)
        if len(smallest) > MAX_TRANS_CYCLOALKENE_RING:
            continue
        if ring_path_is_trans(mol, bond, smallest):
            found.append({"atoms": sorted(ends), "ring_size": len(smallest)})
    return found
