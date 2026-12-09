"""L4: three-dimensional coordinates, generated deterministically.

An energy needs coordinates and a SMILES string has none. Generating them is
where reproducibility is normally lost: conformer embedding is stochastic, so
an unseeded run returns a different energy each time and two assessments of the
same molecule disagree for no chemical reason.

The seed is therefore pinned, recorded, and part of every result. What comes
back is the energy of a named conformer set and not the energy of the molecule:
the lowest of a handful of deterministically generated conformers is not the
global minimum, and nothing here pretends it is. A caller comparing two
molecules is comparing two conformer searches of equal, declared shallowness.

Embedding failure is never a refutation. It is out of scope, reported as such,
and `__init__` records the measurement that settled it.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import rdkit
from rdkit import Chem
from rdkit.Chem import AllChem

from valence.l0_perception.species import species

#: Fixed so that a rerun is the rerun. Changing it changes every energy this
#: layer has ever reported, so it is a measurement change and not a tidy-up.
EMBED_SEED = 20251209

#: How many conformers are generated and optimised. Four is enough to beat a
#: single arbitrary embedding and nowhere near enough to find a global minimum,
#: which is why the shallowness is declared rather than hidden.
CONFORMERS = 4

#: Above this the wall cost stops being predictable, and an engine that hangs
#: is worse than one that says it did not try.
MAX_HEAVY_ATOMS = 60

#: ETKDG gives up after this many tries on one conformer.
EMBED_ITERATIONS = 400

GEOMETRY_SCOPE = (
    f"The lowest of {CONFORMERS} conformers embedded with ETKDGv3 at seed "
    f"{EMBED_SEED} under RDKit {rdkit.__version__}. Not a global minimum, and "
    "not comparable with an energy from a different seed, conformer count or "
    "toolkit version"
)


class PhysicalScopeError(ValueError):
    """The question is outside this layer's declared scope.

    Distinct from a tool failure on purpose. Out of scope becomes `unknown`:
    no rule applied. A tool failure becomes `error`: a rule tried and could
    not finish. Collapsing the two would let a crash read as "nothing to say".
    """


@dataclass(frozen=True)
class Conformers:
    """Coordinates for one species, with everything needed to reproduce them."""

    identity: str
    xyz: tuple[str, ...]
    charge: int
    unpaired_electrons: int
    heavy_atoms: int
    settings: dict[str, Any]

    def __post_init__(self) -> None:
        if not self.xyz:
            raise ValueError("Conformers with no coordinates is not a result")


def conformers(smiles: str, *, seed: int = EMBED_SEED, count: int = CONFORMERS) -> Conformers:
    """Deterministic 3D coordinates for one connected species.

    Raises `PhysicalScopeError` for anything this layer declines to place in
    space, rather than placing it badly and reporting a number.
    """
    if count < 1:
        raise ValueError("At least one conformer is required")
    identified = species(smiles)
    mol = Chem.MolFromSmiles(identified.smiles)
    if mol is None:  # species() parsed it already, so this cannot happen
        raise PhysicalScopeError(f"RDKit rejected its own canonical output for {smiles}")

    if len(Chem.GetMolFrags(mol)) > 1:
        # Two fragments have no defined separation, and their interaction
        # energy would be an artefact of wherever the embedder put them.
        raise PhysicalScopeError(
            "More than one disconnected fragment; the energy of a pair at an "
            "arbitrary separation is not a property of the compound"
        )
    heavy = mol.GetNumHeavyAtoms()
    if heavy > MAX_HEAVY_ATOMS:
        raise PhysicalScopeError(
            f"{heavy} heavy atoms exceeds the declared ceiling of {MAX_HEAVY_ATOMS}"
        )

    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    params.maxIterations = EMBED_ITERATIONS
    # Pruning is RMSD-dependent and would make the conformer count vary with
    # the molecule; a fixed count keeps the cost and the result predictable.
    embedded = AllChem.EmbedMultipleConfs(mol, numConfs=count, params=params)
    if not embedded:
        raise PhysicalScopeError(
            f"ETKDGv3 could not embed {identified.smiles} in {EMBED_ITERATIONS} "
            "iterations; this is an embedding limit and says nothing about the compound"
        )

    return Conformers(
        identity=identified.smiles,
        xyz=tuple(Chem.MolToXYZBlock(mol, confId=conf) for conf in embedded),
        charge=Chem.GetFormalCharge(mol),
        unpaired_electrons=sum(atom.GetNumRadicalElectrons() for atom in mol.GetAtoms()),
        heavy_atoms=heavy,
        settings={
            "embedding": "ETKDGv3",
            "seed": seed,
            "conformers_requested": count,
            "conformers_embedded": len(embedded),
            "embed_iterations": EMBED_ITERATIONS,
            "rdkit_version": rdkit.__version__,
            "scope": GEOMETRY_SCOPE,
        },
    )
