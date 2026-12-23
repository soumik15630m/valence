"""L0: configurations the canonical form cannot carry.

Three of them, failing in two different ways.

Sanitisation discards the configuration of a ring double bond once the ring has
fewer than eight atoms, and of a cumulated run of double bonds at any size.
`C1C/C=C/CCC1` and `C1C/C=C\\CCC1` both become `C1=CCCCCC1`; `C/C=C=C/CCO` and
`C/C=C=C\\CCO` both become `CC=C=CCCO`. One identity arrives for two substances
and `specified_stereo` reads false for an input that stated one.

For a ring that loss is not symmetric. A ring of seven atoms or fewer admits
only the cis geometry, so dropping a cis marker says the same thing a different
way and nothing is lost. Dropping a trans marker replaces a species that cannot
be isolated with one that can, which is a different substance. That asymmetry is
why admission refuses the one and not the other: refusing both would reject the
ordinary spelling of ordinary compounds. A cumulene has no such asymmetry - both
readings are isolable substances - so a stated configuration is always refused
and an unstated one is reported unspecified rather than absent.

A written geometry at a metal centre fails the other way. `@SP`, `@TB` and `@OH`
survive the round trip, so nothing looks lost; what moves is the permutation
index. Renumber the atoms of one parsed octahedral complex and the canonical
output takes any of twenty-one forms. Each is its own fixed point, so the
not_a_fixed_point guard cannot see it: that guard compares one spelling against
its own round trip, never against the other spellings of the same substance.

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

#: Geometries the writer emits but does not canonicalise. CHI_ALLENE is absent
#: deliberately: sanitisation drops it outright, so a cumulene never reaches
#: this check and is caught by its written configuration instead.
NONCANONICAL_GEOMETRIES: dict[Chem.ChiralType, str] = {
    Chem.ChiralType.CHI_SQUAREPLANAR: "square planar",
    Chem.ChiralType.CHI_TRIGONALBIPYRAMIDAL: "trigonal bipyramidal",
    Chem.ChiralType.CHI_OCTAHEDRAL: "octahedral",
}

#: Marks that state a direction on a single bond next to a double bond.
_DIRECTED = (Chem.BondDir.ENDUPRIGHT, Chem.BondDir.ENDDOWNRIGHT)


def noncanonical_geometries(mol: Chem.Mol) -> list[dict[str, Any]]:
    """Centres whose written geometry is preserved but is not a key.

    Takes the molecule the caller already parsed: the tag survives sanitisation,
    so unlike every other check here this one needs no second reading of the
    spelling.
    """
    return [
        {
            "atom": atom.GetIdx(),
            "symbol": atom.GetSymbol(),
            "geometry": NONCANONICAL_GEOMETRIES[atom.GetChiralTag()],
        }
        for atom in mol.GetAtoms()
        if atom.GetChiralTag() in NONCANONICAL_GEOMETRIES
    ]


def _cumulene_runs(mol: Chem.Mol) -> list[tuple[list[int], tuple[int, int]]]:
    """Runs of cumulated double bonds, each with the two atoms it ends on.

    An interior atom carries two double bonds and no other bond. Runs are found
    rather than single centres because butatriene has two interior atoms and one
    configuration between them.
    """
    unvisited = {
        atom.GetIdx()
        for atom in mol.GetAtoms()
        if atom.GetDegree() == 2
        and sum(bond.GetBondType() == Chem.BondType.DOUBLE for bond in atom.GetBonds()) == 2
    }
    runs: list[tuple[list[int], tuple[int, int]]] = []
    while unvisited:
        run = [unvisited.pop()]
        queue = list(run)
        while queue:
            for neighbour in mol.GetAtomWithIdx(queue.pop()).GetNeighbors():
                if neighbour.GetIdx() in unvisited:
                    unvisited.discard(neighbour.GetIdx())
                    run.append(neighbour.GetIdx())
                    queue.append(neighbour.GetIdx())
        ends = sorted(
            neighbour.GetIdx()
            for index in run
            for neighbour in mol.GetAtomWithIdx(index).GetNeighbors()
            if neighbour.GetIdx() not in run
        )
        # A run inside a ring still ends on two atoms, so there is nothing
        # further to exclude here.
        if len(ends) == 2:
            runs.append((sorted(run), (ends[0], ends[1])))
    return runs


def _unequally_substituted(mol: Chem.Mol, end: int, run: list[int], ranks: list[int]) -> bool:
    """Whether a run's end carries two substituents that are not the same.

    Canonical rank rather than element symbol, because methyl and ethyl are both
    carbon and an allene between them is still chiral. A hydrogen is never
    equivalent to a heavy substituent, and two of them are always equivalent.

    The count has to be exactly two. A carbene or radical end carries fewer, and
    one substituent defines no configuration however it compares with nothing.
    """
    atom = mol.GetAtomWithIdx(end)
    if atom.GetSymbol() != "C":
        return False
    substituents = [n.GetIdx() for n in atom.GetNeighbors() if n.GetIdx() not in run]
    hydrogens = atom.GetTotalNumHs()
    if len(substituents) + hydrogens != 2:
        return False
    if hydrogens:
        return hydrogens == 1
    return ranks[substituents[0]] != ranks[substituents[1]]


def _states_configuration(mol: Chem.Mol, run: list[int], ends: tuple[int, int]) -> bool:
    """Whether the spelling stated this run's configuration.

    A tag on an interior atom names the run outright. Direction markers need one
    at each end: a lone marker states nothing on its own, and on a bond an end
    shares with an ordinary double bond it belongs to that bond instead.
    """
    if any(
        mol.GetAtomWithIdx(index).GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED for index in run
    ):
        return True
    return all(
        any(bond.GetBondDir() in _DIRECTED for bond in mol.GetAtomWithIdx(end).GetBonds())
        for end in ends
    )


def stereogenic_cumulenes(smiles: str, mol: Chem.Mol) -> list[dict[str, Any]]:
    """Cumulated runs with two unequally substituted ends, stated or not.

    `mol` is the caller's sanitised molecule: the interior atoms and the ranks
    come from it, and the spelling is read again only if a stereogenic run is
    actually there. An even number of double bonds twists the ends out of plane
    and the configuration is axial; an odd number leaves them coplanar and it is
    cis/trans. Both are refused when stated, because neither survives.

    Nothing downstream can substitute for this: sanitisation drops an allene tag,
    and FindPotentialStereo reports no centre on a cumulene at all, so both the
    refusal and the unspecified flag have to be decided from the spelling.
    """
    runs = _cumulene_runs(mol)
    if not runs:
        return []
    ranks = list(Chem.CanonicalRankAtoms(mol, breakTies=False, includeChirality=False))
    stereogenic = [
        (run, ends)
        for run, ends in runs
        if all(_unequally_substituted(mol, end, run, ranks) for end in ends)
    ]
    if not stereogenic:
        return []
    written = Chem.MolFromSmiles(smiles, sanitize=False)
    if written is None:
        return []
    written.UpdatePropertyCache(strict=False)
    return [
        {
            "atoms": list(ends),
            "interior": run,
            "double_bonds": len(run) + 1,
            "configuration": "axial" if (len(run) + 1) % 2 == 0 else "cis/trans",
            "stated": _states_configuration(written, run, ends),
        }
        for run, ends in stereogenic
    ]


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
