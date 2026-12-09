"""L0: computed descriptors of one species.

"Give me this molecule's properties" is a reasonable question with an
unreasonable number of wrong answers, and the wrong answers all come from the
same place: presenting three different kinds of number as one table.

So every descriptor here declares which kind it is.

`exact` is fixed by the structure alone. A molecular formula is not an estimate
of anything, and two programs that disagree about it have a bug.

`convention` is exact once a convention is fixed, and the convention is a
choice someone made. "Rotatable bonds" is a count under Lipinski's counting
rules, not a physical quantity; a different rule gives a different integer for
the same molecule and neither is wrong.

`proxy` is exactly computed and stands in for a measurable it is not. Crippen
logP is the number Wildman and Crippen's atom contributions produce. It is not
a measured octanol-water partition coefficient, and how far it sits from one
for any given molecule is not established here. Reporting it as "logP" is the
single most common way a descriptor table becomes a false claim.

Nothing here is a stability, solubility, toxicity, reactivity or feasibility
claim, and nothing here is a verdict: a descriptor cannot refute anything, so
these are data and never enter the verdict algebra.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Literal

import rdkit
from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, Lipinski, rdMolDescriptors

from valence.l0_perception.species import species

Kind = Literal["exact", "convention", "proxy"]

KINDS: tuple[str, ...] = ("exact", "convention", "proxy")

KIND_SCOPE = {
    "exact": "Fixed by the structure alone. Two correct implementations agree",
    "convention": (
        "Exact once a counting convention is fixed, and the convention is a "
        "choice. A different convention gives a different value for the same "
        "molecule without either being wrong"
    ),
    "proxy": (
        "Exactly computed, and standing in for a measurable it is not. The "
        "deviation from measurement is a property of the published fit and is "
        "not established here for any particular molecule"
    ),
}


@dataclass(frozen=True)
class Descriptor:
    """One named number, with the kind of number it is."""

    name: str
    value: Any
    kind: Kind
    definition: str
    citation: str
    units: str | None = None
    proxy_for: str | None = None

    def __post_init__(self) -> None:
        if self.kind not in KINDS:
            raise ValueError(f"Descriptor {self.name} names an unknown kind {self.kind}")
        if self.kind == "proxy" and not self.proxy_for:
            raise ValueError(f"Descriptor {self.name} is a proxy and must name what for")
        if self.kind != "proxy" and self.proxy_for:
            raise ValueError(f"Descriptor {self.name} names a proxy target but is not a proxy")
        if not self.citation.strip():
            raise ValueError(f"Descriptor {self.name} has no citation")

    def payload(self) -> dict[str, Any]:
        return {
            "name": self.name,
            "value": self.value,
            "kind": self.kind,
            "units": self.units,
            "definition": self.definition,
            "citation": self.citation,
            "proxy_for": self.proxy_for,
            "scope": KIND_SCOPE[self.kind],
        }


_STRUCTURE = "Determined by the molecular graph, including isotopes and charge"
_RDKIT = f"RDKit {rdkit.__version__}"


def _stereo(mol: Chem.Mol) -> tuple[int, int]:
    """Assigned and unassigned tetrahedral centres, counted separately.

    An unassigned centre is missing information, not an absent one. Collapsing
    the two counts into "stereocentres" loses the distinction that decides
    whether two records are the same compound.
    """
    found = Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False)
    assigned = sum(1 for _, label in found if label != "?")
    return assigned, len(found) - assigned


def descriptors(smiles: str) -> tuple[Descriptor, ...]:
    """Every encoded descriptor for one species, in a fixed order."""
    identified = species(smiles)
    mol = Chem.MolFromSmiles(identified.smiles)
    if mol is None:  # species() has already parsed it, so this cannot happen
        raise ValueError(f"RDKit rejected its own canonical output for {smiles}")
    assigned, unassigned = _stereo(mol)

    return (
        Descriptor(
            "formula",
            rdMolDescriptors.CalcMolFormula(mol),
            "exact",
            "Hill-ordered molecular formula",
            _STRUCTURE,
        ),
        Descriptor(
            "monoisotopic_mass",
            round(Descriptors.ExactMolWt(mol), 5),
            "exact",
            "Sum of the principal isotope masses of every atom, hydrogens included",
            "Atomic masses: IUPAC, as tabulated by RDKit",
            units="Da",
        ),
        Descriptor(
            "average_mass",
            round(Descriptors.MolWt(mol), 4),
            "exact",
            "Sum of standard atomic weights, hydrogens included",
            "Standard atomic weights: IUPAC, as tabulated by RDKit",
            units="Da",
        ),
        Descriptor(
            "formal_charge", Chem.GetFormalCharge(mol), "exact", "Net formal charge", _STRUCTURE
        ),
        Descriptor(
            "radical_electrons",
            Descriptors.NumRadicalElectrons(mol),
            "exact",
            "Count of unpaired electrons",
            _STRUCTURE,
        ),
        Descriptor(
            "heavy_atoms", mol.GetNumHeavyAtoms(), "exact", "Non-hydrogen atoms", _STRUCTURE
        ),
        Descriptor(
            "fragments",
            len(Chem.GetMolFrags(mol)),
            "exact",
            "Disconnected components; a salt or co-crystal has more than one",
            _STRUCTURE,
        ),
        Descriptor(
            "assigned_stereocentres",
            assigned,
            "exact",
            "Tetrahedral centres whose configuration is specified",
            _STRUCTURE,
        ),
        Descriptor(
            "unassigned_stereocentres",
            unassigned,
            "exact",
            "Tetrahedral centres whose configuration is not specified: missing "
            "information, not absent stereochemistry",
            _STRUCTURE,
        ),
        Descriptor(
            "rings",
            mol.GetRingInfo().NumRings(),
            "convention",
            "Rings in RDKit's symmetrized smallest set of smallest rings",
            f"SSSR is not unique for fused systems; {_RDKIT} symmetrizes it",
        ),
        Descriptor(
            "aromatic_rings",
            rdMolDescriptors.CalcNumAromaticRings(mol),
            "convention",
            "SSSR rings every atom of which RDKit perceives as aromatic",
            f"Aromaticity model: {_RDKIT} default",
        ),
        Descriptor(
            "rotatable_bonds",
            Lipinski.NumRotatableBonds(mol),
            "convention",
            "Single non-ring bonds between non-terminal heavy atoms, amides excluded",
            "Veber, Johnson, Cheng, Smith, Ward, Kopple, J. Med. Chem. 2002, 45, 2615",
        ),
        Descriptor(
            "hydrogen_bond_donors",
            Lipinski.NumHDonors(mol),
            "convention",
            "Nitrogen and oxygen atoms carrying at least one hydrogen",
            "Lipinski, Lombardo, Dominy, Feeney, Adv. Drug Deliv. Rev. 1997, 23, 3",
        ),
        Descriptor(
            "hydrogen_bond_acceptors",
            Lipinski.NumHAcceptors(mol),
            "convention",
            "Nitrogen and oxygen atoms counted under Lipinski's rule",
            "Lipinski, Lombardo, Dominy, Feeney, Adv. Drug Deliv. Rev. 1997, 23, 3",
        ),
        Descriptor(
            "heteroatoms",
            rdMolDescriptors.CalcNumHeteroatoms(mol),
            "exact",
            "Heavy atoms that are neither carbon nor hydrogen",
            _STRUCTURE,
        ),
        Descriptor(
            "topological_polar_surface_area",
            round(rdMolDescriptors.CalcTPSA(mol), 3),
            "proxy",
            "Sum of tabulated fragment contributions for nitrogen and oxygen. "
            "Sulfur and phosphorus are omitted, which is this toolkit's default "
            "and a documented departure from the paper, so a value here can "
            "differ from one another tool reports for the same molecule",
            "Ertl, Rohde, Selzer, J. Med. Chem. 2000, 43, 3714",
            units="A^2",
            proxy_for="polar surface area computed from a three-dimensional conformer",
        ),
        Descriptor(
            "crippen_logp",
            round(Crippen.MolLogP(mol), 4),
            "proxy",
            "Sum of fitted atom-type contributions",
            "Wildman, Crippen, J. Chem. Inf. Comput. Sci. 1999, 39, 868",
            proxy_for="the measured octanol-water partition coefficient",
        ),
        Descriptor(
            "crippen_molar_refractivity",
            round(Crippen.MolMR(mol), 4),
            "proxy",
            "Sum of fitted atom-type contributions",
            "Wildman, Crippen, J. Chem. Inf. Comput. Sci. 1999, 39, 868",
            units="cm^3/mol",
            proxy_for="measured molar refractivity",
        ),
        Descriptor(
            "fraction_sp3_carbon",
            round(rdMolDescriptors.CalcFractionCSP3(mol), 4),
            "proxy",
            "Proportion of carbons that are sp3 hybridised",
            "Lovering, Bikker, Humblet, J. Med. Chem. 2009, 52, 6752",
            proxy_for="three-dimensional saturation, as a shape descriptor",
        ),
    )


def descriptor_report(smiles: str) -> dict[str, Any]:
    """The descriptor table, grouped by the kind of number each value is."""
    found = descriptors(smiles)
    grouped: dict[str, list[dict[str, Any]]] = {kind: [] for kind in KINDS}
    for descriptor in found:
        grouped[descriptor.kind].append(descriptor.payload())
    return {
        "identity": species(smiles).smiles,
        "rdkit_version": rdkit.__version__,
        "kind_scope": dict(KIND_SCOPE),
        "descriptors": grouped,
        "limitation": (
            "Computed descriptors only. None of these is a measured physical "
            "property, and none is a stability, solubility, reactivity or "
            "feasibility claim. A proxy is the quantity its own definition "
            "produces, never the measurable it stands in for. Two toolkits can "
            "report different values for the same named descriptor, so the "
            "toolkit version above is part of the result"
        ),
    }
