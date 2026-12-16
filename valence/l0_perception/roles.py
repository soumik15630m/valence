"""L0: which atoms can be attacked, and which can attack.

Perception, not assessment. A perceived site is a substructure match under the
pinned conventions; it is not a claim that the site reacts, and the absence of a
site is not a claim that it cannot. Nothing here declares a rule or emits a
verdict.

Two things are deliberate and both cost something.

The table is written to be chemically complete rather than discriminating. A
carbonyl oxygen is a nucleophile because amide chlorination proceeds through it,
an arene carbon is a nucleophile because electrophilic substitution exists, and
including them means most precursor pairs perceive a complementary pair. That is
the correct answer to "which atoms can attack" and the wrong instrument for
"does this step make sense", and `docs/reactivity-scope.md` records the
measurement that separates the two.

Every site names its reactive centre as the **first atom of its SMARTS**, so a
consumer that needs the atom rather than the fragment has it. That convention is
load-bearing for the bond-level rule at L2 and is asserted by a test.

Also here, and belonging with the table rather than with any rule: the taxonomy
that classifies a precursor set the table cannot pair, and the narrowest claim
the table could make. Both exist to be measured on reported chemistry, which is
what a coverage number is worth; `unclassified` is the honest bucket and a
census reporting none of it is hiding something.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from itertools import combinations
from typing import Any, Literal

from rdkit import Chem

from valence.l0_perception.species import ChemistryError
from valence.verdict import digest

#: Bumping this invalidates recorded coverage measurements: the residue census
#: counts rows against a specific table, so the table identifies the run.
ROLE_TABLE_VERSION = "valence-roles-v1"

Role = Literal["electrophile", "nucleophile"]

ROLES: tuple[str, ...] = ("electrophile", "nucleophile")


@dataclass(frozen=True)
class Site:
    """One named site where a bond can form, on one side of it."""

    name: str
    role: Role
    smarts: str
    parent: str | None
    citation: str
    note: str = ""

    def __post_init__(self) -> None:
        if self.role not in ROLES:
            raise ValueError(f"Site {self.name} names an unknown role {self.role}")
        if not self.citation.strip():
            raise ValueError(f"Site {self.name} has no citation")


POLAR = "Polar bond formation; Ingold 1933 and subsequent"
ACYL = "Nucleophilic acyl substitution; standard carbonyl reactivity"
PI_DONOR = "Electrophilic addition and substitution at a pi system"

#: Sites that can be attacked. The first SMARTS atom is the centre attacked.
ELECTROPHILES: tuple[Site, ...] = (
    Site("carbonyl_carbon", "electrophile", "[CX3]=[OX1]", None, POLAR),
    Site(
        "aromatic_carbonyl_carbon",
        "electrophile",
        "[cX3]=[OX1]",
        None,
        "Acyl substitution at an aromatic carbonyl; isatoic anhydride and pyridones",
        note="RDKit writes these carbons aromatic, so the aliphatic pattern misses them",
    ),
    Site("aldehyde_carbon", "electrophile", "[CX3H1](=[OX1])[#6]", "carbonyl_carbon", POLAR),
    Site("ketone_carbon", "electrophile", "[CX3](=[OX1])([#6])[#6]", "carbonyl_carbon", POLAR),
    Site("acyl_halide_carbon", "electrophile", "[CX3](=[OX1])[F,Cl,Br,I]", "carbonyl_carbon", ACYL),
    Site(
        "anhydride_carbon",
        "electrophile",
        "[CX3](=[OX1])[OX2][CX3]=[OX1]",
        "carbonyl_carbon",
        ACYL,
    ),
    Site("ester_carbon", "electrophile", "[CX3](=[OX1])[OX2][#6]", "carbonyl_carbon", ACYL),
    Site("amide_carbon", "electrophile", "[CX3](=[OX1])[NX3]", "carbonyl_carbon", ACYL),
    Site("thiocarbonyl_carbon", "electrophile", "[CX3]=[SX1]", None, POLAR),
    Site("imine_carbon", "electrophile", "[CX3]=[NX2]", None, POLAR),
    Site("iminium_carbon", "electrophile", "[CX3]=[NX3+]", None, POLAR),
    Site("nitrile_carbon", "electrophile", "[CX2]#[NX1]", None, POLAR),
    Site("isocyanate_carbon", "electrophile", "[CX2](=[OX1])=[NX2]", None, POLAR),
    Site("isothiocyanate_carbon", "electrophile", "[CX2](=[SX1])=[NX2]", None, POLAR),
    Site("carbon_dioxide_carbon", "electrophile", "[CX2](=[OX1])=[OX1]", None, POLAR),
    Site(
        "alkyl_halide_carbon",
        "electrophile",
        "[CX4][F,Cl,Br,I]",
        None,
        "Nucleophilic substitution at saturated carbon; Hughes and Ingold",
    ),
    Site(
        "alkyl_sulfonate_carbon",
        "electrophile",
        "[CX4][OX2][SX4](=[OX1])=[OX1]",
        None,
        "Sulfonate and sulfate esters as alkylating agents",
        note="Covers tosylate, mesylate, triflate and dialkyl sulfate",
    ),
    Site(
        "aryl_halide_carbon",
        "electrophile",
        "[c][F,Cl,Br,I]",
        None,
        "Nucleophilic aromatic substitution; oxidative addition",
        note="Activation is not assessed: an unactivated aryl halide matches too",
    ),
    Site(
        "aryl_sulfonate_carbon",
        "electrophile",
        "[c][OX2][SX4](=[OX1])=[OX1]",
        None,
        "Aryl pseudohalides in cross-coupling",
    ),
    Site(
        "epoxide_carbon",
        "electrophile",
        "[CX4r3]1[OX2r3][CX4r3]1",
        None,
        "Ring opening of strained ethers",
    ),
    Site(
        "aziridine_carbon",
        "electrophile",
        "[CX4r3]1[NX3r3][CX4r3]1",
        None,
        "Ring opening of strained amines",
    ),
    Site(
        "michael_acceptor_carbon",
        "electrophile",
        "[CX3]=[CX3][CX3]=[OX1]",
        None,
        "Conjugate addition; Michael 1887",
        note="The centre is the beta carbon",
    ),
    Site(
        "cyano_acceptor_carbon",
        "electrophile",
        "[CX3]=[CX3][CX2]#[NX1]",
        "michael_acceptor_carbon",
        "Conjugate addition to an acrylonitrile",
    ),
    Site(
        "nitro_acceptor_carbon",
        "electrophile",
        "[CX3]=[CX3][$([NX3](=[OX1])=[OX1]),$([NX3+](=[OX1])[OX1-])]",
        "michael_acceptor_carbon",
        "Conjugate addition to a nitroalkene",
    ),
    Site(
        "sulfonyl_acceptor_carbon",
        "electrophile",
        "[CX3]=[CX3][SX4](=[OX1])=[OX1]",
        "michael_acceptor_carbon",
        "Conjugate addition to a vinyl sulfone",
    ),
    Site(
        "acetal_carbon",
        "electrophile",
        "[CX4]([OX2][#6])[OX2][#6]",
        None,
        "Oxocarbenium formation from acetals and orthoesters",
        note="Matches orthoesters, which carry three such oxygens",
    ),
    Site(
        "enol_ether_alpha_carbon",
        "electrophile",
        "[CX3]([OX2][#6])=[CX3]",
        None,
        "Oxocarbenium from an enol ether under acid; dihydropyran protection",
        note="Needs acid activation, which is a condition this engine is not given",
    ),
    Site("carbocation", "electrophile", "[C+]", None, "Carbocation capture; Hughes and Ingold"),
    Site(
        "oxonium_carbon",
        "electrophile",
        "[CX4][OX3+]",
        None,
        "Trialkyloxonium alkylation; Meerwein 1937",
    ),
    Site("sulfonium_carbon", "electrophile", "[CX4][SX3+]", None, "Sulfonium alkylation"),
    Site(
        "sulfonyl_halide_sulfur",
        "electrophile",
        "[SX4](=[OX1])(=[OX1])[F,Cl,Br,I]",
        None,
        "Sulfonylation at sulfur",
    ),
    Site(
        "sulfinyl_halide_sulfur",
        "electrophile",
        "[SX3](=[OX1])[F,Cl,Br,I]",
        None,
        "Thionyl halide activation of an acid or alcohol",
    ),
    Site(
        "phosphoryl_halide_phosphorus",
        "electrophile",
        "[PX4](=[OX1])[F,Cl,Br,I]",
        None,
        "Phosphoryl halide activation; Vilsmeier and related",
    ),
    Site(
        "phosphorus_halide",
        "electrophile",
        "[P;X3,X5][F,Cl,Br,I]",
        None,
        "Phosphorus tri- and pentahalide activation",
    ),
    Site(
        "phosphoryl_ester_phosphorus",
        "electrophile",
        "[PX4](=[OX1])([OX2][#6])[OX2][#6]",
        None,
        "Phosphorylation by a phosphate ester",
    ),
    Site("silyl_halide_silicon", "electrophile", "[Si][F,Cl,Br,I]", None, "Silylation at silicon"),
    Site(
        "silyl_sulfonate_silicon",
        "electrophile",
        "[Si][OX2][SX4](=[OX1])=[OX1]",
        "silyl_halide_silicon",
        "Silyl triflate as a silylating agent",
    ),
    Site(
        "boron_lewis_acid",
        "electrophile",
        "[BX3]([F,Cl,Br,I])[F,Cl,Br,I]",
        None,
        "Boron trihalide as a Lewis acid",
        note="Carbon-bound boron is a nucleophile and is listed as one",
    ),
    Site(
        "halogen_electrophile",
        "electrophile",
        "[F,Cl,Br,I][F,Cl,Br,I]",
        None,
        "Electrophilic halogenation by a dihalogen",
    ),
    Site(
        "n_halo_imide_halogen",
        "electrophile",
        "[Cl,Br,I][NX3]([CX3]=[OX1])[CX3]=[OX1]",
        "halogen_electrophile",
        "N-halosuccinimide as an electrophilic halogen source",
    ),
    Site(
        "peroxide_oxygen",
        "electrophile",
        "[OX2][OX2]",
        None,
        "Electrophilic oxygen transfer from a peroxide or peracid",
    ),
)

#: Sites that can attack. The first SMARTS atom is the attacking centre.
NUCLEOPHILES: tuple[Site, ...] = (
    Site(
        "amine_nitrogen",
        "nucleophile",
        "[NX3;!$([NX3][CX3]=[OX1]);!$([NX3](=[OX1])=[OX1]);!$([NX3+](=[OX1])[OX1-]);"
        "!$([NX3][SX4](=[OX1])=[OX1])]",
        None,
        POLAR,
        note="Includes ammonia, which carries three hydrogens",
    ),
    Site(
        "aniline_nitrogen",
        "nucleophile",
        "[NX3;!$([NX3][CX3]=[OX1]);!$([NX3+](=[OX1])[OX1-])][c]",
        "amine_nitrogen",
        POLAR,
    ),
    Site(
        "hydrazine_nitrogen",
        "nucleophile",
        "[NX3][NX3]",
        "amine_nitrogen",
        "Alpha effect; hydrazine and substituted hydrazines",
    ),
    Site(
        "hydroxylamine_nitrogen",
        "nucleophile",
        "[NX3][OX2;H0,H1]",
        "amine_nitrogen",
        "Alpha effect; hydroxylamines and oximes",
    ),
    Site("azanide_nitrogen", "nucleophile", "[NX2-,NX1-2]", None, POLAR),
    Site(
        "amide_nitrogen",
        "nucleophile",
        "[NX3][CX3]=[OX1]",
        None,
        "Amide and carbamate nitrogen under basic alkylation",
        note="Weak; delocalised into the carbonyl",
    ),
    Site(
        "heteroaryl_nitrogen",
        "nucleophile",
        "[nX2]",
        None,
        "Pyridine-type nitrogen lone pair",
    ),
    Site(
        "hydroxyl_oxygen",
        "nucleophile",
        "[OX2;H1,H2]",
        None,
        POLAR,
        note="Includes water, which carries two hydrogens",
    ),
    Site("alkoxide_oxygen", "nucleophile", "[OX1-]", None, POLAR),
    Site(
        "carboxylate_oxygen",
        "nucleophile",
        "[OX1-][CX3]=[OX1]",
        "alkoxide_oxygen",
        "Carboxylate as an O-nucleophile",
    ),
    Site(
        "carbonyl_oxygen",
        "nucleophile",
        "[OX1]=[CX3]",
        None,
        "Carbonyl oxygen lone pair; activation by an acid or a halide reagent",
        note="This is how amide chlorination and Vilsmeier chemistry begin",
    ),
    Site(
        "ether_oxygen",
        "nucleophile",
        "[OX2]([#6])[#6]",
        None,
        "Ether oxygen lone pair",
        note="Weak; relevant to oxonium and silylation chemistry",
    ),
    Site("thiol_sulfur", "nucleophile", "[SX2;H1,H2]", None, POLAR),
    Site("thiolate_sulfur", "nucleophile", "[SX1-]", None, POLAR),
    Site("sulfide_sulfur", "nucleophile", "[SX2]([#6])[#6]", None, "Thioether lone pair"),
    Site(
        "phosphine_phosphorus",
        "nucleophile",
        "[PX3]([#6])([#6])[#6]",
        None,
        "Phosphine lone pair",
    ),
    Site(
        "phosphite_phosphorus",
        "nucleophile",
        "[PX3]([OX2])([OX2])[OX2]",
        None,
        "Trialkyl phosphite as a P-nucleophile; Michaelis and Arbuzov",
        note="Three oxygens, not three carbons, so the phosphine pattern misses it",
    ),
    Site(
        "sulfonamide_nitrogen",
        "nucleophile",
        "[NX3][SX4](=[OX1])(=[OX1])",
        None,
        "Sulfonamide nitrogen under basic alkylation and acylation",
        note="Weak, and excluded from amine_nitrogen for that reason; listed on its own",
    ),
    Site(
        "azide_nitrogen",
        "nucleophile",
        "[$([NX1-][NX2+]#[NX1]),$([NX2]=[NX2+]=[NX1-])]",
        None,
        "Azide as a nitrogen nucleophile",
    ),
    Site("cyanide_carbon", "nucleophile", "[CX1-]#[NX1]", None, "Cyanide as a carbon nucleophile"),
    Site("halide_anion", "nucleophile", "[F-,Cl-,Br-,I-]", None, POLAR),
    Site(
        "enolisable_carbon",
        "nucleophile",
        "[CX4;H1,H2,H3][CX3]=[OX1]",
        None,
        "Enolate formation and aldol addition",
        note="The centre is the alpha carbon",
    ),
    Site(
        "cyano_stabilised_carbon",
        "nucleophile",
        "[CX4;H1,H2,H3][CX2]#[NX1]",
        "enolisable_carbon",
        "Carbon acid alpha to a nitrile",
    ),
    Site(
        "nitro_stabilised_carbon",
        "nucleophile",
        "[CX4;H1,H2,H3][$([NX3](=[OX1])=[OX1]),$([NX3+](=[OX1])[OX1-])]",
        "enolisable_carbon",
        "Carbon acid alpha to a nitro group",
    ),
    Site("carbanion", "nucleophile", "[C-]", None, POLAR),
    Site(
        "enol_carbon",
        "nucleophile",
        "[CX3]=[CX3][OX2;H0,H1]",
        None,
        "Enol and enol ether as a carbon nucleophile",
        note="Covers silyl enol ethers, whose oxygen carries no hydrogen",
    ),
    Site(
        "enamine_carbon",
        "nucleophile",
        "[CX3]=[CX3][NX3]",
        None,
        "Enamine as a carbon nucleophile; Stork 1954",
    ),
    Site(
        "organometal_carbon",
        "nucleophile",
        "[#6][Mg,Li,Zn,Cu,Al,Sn,Cd,Hg,Ce,Ti,Na,K]",
        None,
        "Carbon bound to an electropositive metal; Grignard and related",
    ),
    Site(
        "boron_carbon",
        "nucleophile",
        "[#6][BX3,BX4]",
        None,
        "Transmetalation from boron; Suzuki and Miyaura",
    ),
    Site(
        "silicon_carbon",
        "nucleophile",
        "[#6][Si]",
        None,
        "Allyl- and vinylsilane as a carbon nucleophile; Hosomi and Sakurai",
    ),
    Site("alkene_carbon", "nucleophile", "[CX3]=[CX3]", None, PI_DONOR),
    Site("alkyne_carbon", "nucleophile", "[CX2]#[CX2]", None, PI_DONOR),
    Site(
        "arene_carbon",
        "nucleophile",
        "[cX3H]",
        None,
        PI_DONOR,
        note="Ring activation is not assessed: benzene matches as readily as phenol",
    ),
    Site(
        "hydride_donor",
        "nucleophile",
        "[BH1,BH2,BH3,BH4,AlH1,AlH2,AlH3,AlH4,SiH1,SiH2,SiH3,SnH1,SnH2,SnH3]",
        None,
        "Hydride transfer from a boron, aluminium, silicon or tin hydride",
    ),
)

SITE_LIST: tuple[Site, ...] = ELECTROPHILES + NUCLEOPHILES
SITES: dict[str, Site] = {s.name: s for s in SITE_LIST}

if len(SITES) != len(SITE_LIST):
    raise ValueError("Duplicate site name in the role table")

ROLE_TABLE: dict[str, Any] = {
    "version": ROLE_TABLE_VERSION,
    "centre": "the first atom of each SMARTS",
    "sites": [
        {"name": s.name, "role": s.role, "smarts": s.smarts, "parent": s.parent}
        for s in SITE_LIST
    ],
}
ROLE_TABLE_DIGEST = digest(ROLE_TABLE)

SITE_SCOPE = (
    "Substructure perception over the encoded site table only. A perceived site "
    "is not a claim that it reacts, and an unperceived one is not a claim that "
    "it cannot: the table is incomplete and no conditions are supplied. "
    "Activation, steric access and competing sites are not assessed"
)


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
    current = SITES.get(name)
    while current is not None and current.parent is not None:
        chain.append(current.parent)
        current = SITES.get(current.parent)
    return tuple(chain)


@dataclass(frozen=True)
class SiteMatch:
    """Where a site was perceived, and on which atom."""

    name: str
    role: Role
    centre: int
    atoms: tuple[int, ...]

    def payload(self) -> dict[str, Any]:
        return {
            "name": self.name,
            "role": self.role,
            "centre": self.centre,
            "atoms": list(self.atoms),
        }


def site_matches(smiles: str, name: str) -> tuple[SiteMatch, ...]:
    """Every match of one site, centre first.

    RDKit returns match tuples in query-atom order, which is what makes "the
    first SMARTS atom is the centre" a usable convention rather than a comment.
    """
    site = SITES.get(name)
    if site is None:
        raise KeyError(f"Unknown site {name!r}")
    found = _mol(smiles).GetSubstructMatches(_pattern(site.smarts), uniquify=True)
    return tuple(
        SiteMatch(name=site.name, role=site.role, centre=match[0], atoms=tuple(match))
        for match in sorted(found)
    )


def perceive_mol(mol: Chem.Mol) -> tuple[SiteMatch, ...]:
    """Every site in the table that matches, in table order then atom order.

    Takes a molecule rather than a string because the bond-level rule at L2 must
    perceive the reactant side of a mapped reaction, where the atom indices that
    matter are the ones in that multi-fragment molecule. A site pattern is
    connected, so no match spans two fragments.
    """
    out: list[SiteMatch] = []
    for site in SITE_LIST:
        pattern = _pattern(site.smarts)
        if not mol.HasSubstructMatch(pattern):
            continue
        for match in sorted(mol.GetSubstructMatches(pattern, uniquify=True)):
            out.append(
                SiteMatch(name=site.name, role=site.role, centre=match[0], atoms=tuple(match))
            )
    return tuple(out)


def perceive(smiles: str) -> tuple[SiteMatch, ...]:
    return perceive_mol(_mol(smiles))


def roles(smiles: str) -> dict[str, frozenset[str]]:
    """The site names present, by role, with each match's ancestors included."""
    present: dict[str, set[str]] = {role: set() for role in ROLES}
    for match in perceive(smiles):
        present[match.role].add(match.name)
        present[match.role].update(ancestors(match.name))
    return {role: frozenset(names) for role, names in present.items()}


def centres(smiles: str, role: Role) -> frozenset[int]:
    """The atom indices that can act in `role`, as perceived."""
    if role not in ROLES:
        raise ValueError(f"Unknown role {role!r}")
    return frozenset(m.centre for m in perceive(smiles) if m.role == role)


def profile(smiles: str) -> dict[str, Any]:
    """A reportable perception record for one species."""
    present = roles(smiles)
    return {
        "electrophile_sites": sorted(present["electrophile"]),
        "nucleophile_sites": sorted(present["nucleophile"]),
        "electrophile_centres": sorted(centres(smiles, "electrophile")),
        "nucleophile_centres": sorted(centres(smiles, "nucleophile")),
        "role_table": ROLE_TABLE_VERSION,
        "role_table_digest": ROLE_TABLE_DIGEST,
        "scope": SITE_SCOPE,
    }


#: Metals whose presence means the bond-forming electrophile is a complex this
#: table does not describe, and usually one the record does not list either.
TRANSITION_METALS: frozenset[str] = frozenset(
    "Sc Ti V Cr Mn Fe Co Ni Cu Zn Y Zr Nb Mo Tc Ru Rh Pd Ag Cd Hf Ta W Re Os Ir Pt Au Hg".split()
)

#: Why a precursor set can carry no cross-molecule pair, in the order they are
#: tested. Each names chemistry the table does not encode; `unclassified` is the
#: honest residue and a census that reports none of it is hiding something.
UNPAIRED_FAMILIES: dict[str, str] = {
    "transition_metal": "A transition metal is present, so the electrophile is a complex",
    "redox_reagent": "A reductant or oxidant is present and its partner is not a listed species",
    "inorganic_reagent": "A small inorganic component stands in for an omitted acid, base or salt",
    "pi_system_only": "Every perceived site is a pi donor, which is the pericyclic case",
    "unclassified": "No encoded family explains it",
}


def _elements(smiles: str) -> frozenset[str]:
    return frozenset(atom.GetSymbol() for atom in _mol(smiles).GetAtoms())


def _is_redox_reagent(smiles: str) -> bool:
    mol = _mol(smiles)
    if mol.GetNumHeavyAtoms() == 0 and all(a.GetSymbol() == "H" for a in mol.GetAtoms()):
        # Dihydrogen, which the corpus writes `[H][H]`.
        return True
    if mol.HasSubstructMatch(_pattern("[OX1]=[OX1]")):
        return True
    if mol.HasSubstructMatch(_pattern("[OX2][OX2]")):
        return True
    return mol.HasSubstructMatch(
        _pattern("[BH1,BH2,BH3,BH4,AlH1,AlH2,AlH3,AlH4,SiH1,SiH2,SiH3,SnH1,SnH2,SnH3]")
    )


#: Above this a component is an organic participant rather than a stand-in for
#: a reagent the record omitted. Sulfuric acid has five heavy atoms.
MAX_INORGANIC_HEAVY_ATOMS = 5

PI_SITES: frozenset[str] = frozenset({"alkene_carbon", "alkyne_carbon", "arene_carbon"})


def classify_unpaired(components: list[str] | tuple[str, ...]) -> dict[str, Any]:
    """Why a precursor set carries no cross-molecule pair.

    Two separate answers. `missing` says which side of the pair the perception
    could not find, which is mechanical. `family` names chemistry that would
    explain it, which is a claim, or `unclassified`, which is the admission.
    """
    perceived = [perceive(component) for component in components]
    has_electrophile = [any(m.role == "electrophile" for m in p) for p in perceived]
    has_nucleophile = [any(m.role == "nucleophile" for m in p) for p in perceived]
    if not any(has_electrophile) and not any(has_nucleophile):
        missing = "both"
    elif not any(has_electrophile):
        missing = "electrophile"
    elif not any(has_nucleophile):
        missing = "nucleophile"
    else:
        missing = "cross_molecule"

    family = "unclassified"
    for component in components:
        elements = _elements(component)
        if elements & TRANSITION_METALS:
            family = "transition_metal"
            break
        if _is_redox_reagent(component):
            family = "redox_reagent"
            break
        if "C" not in elements and _mol(component).GetNumHeavyAtoms() <= MAX_INORGANIC_HEAVY_ATOMS:
            family = "inorganic_reagent"
            break
    else:
        perceived_names = {m.name for p in perceived for m in p}
        if perceived_names and perceived_names <= PI_SITES:
            family = "pi_system_only"

    return {
        "missing": missing,
        "family": family,
        "family_reason": UNPAIRED_FAMILIES[family],
        "components": list(components),
    }


def no_perceived_reactivity(components: list[str] | tuple[str, ...]) -> bool:
    """No component carries any site of either role.

    The narrowest thing this table can say, and the candidate a scoped
    refutation would be built on. It is not one, and must not become one: an
    empty perception is an incomplete table failing to find a site, not a proof
    that none exists, and the soundness contract admits a refutation only from
    an exhaustive or exact search. Measured on reported reactions so that the
    claim rests on a number rather than on the feeling that it is safe.
    """
    return not any(perceive(component) for component in components)


def complementary_pairs(components: list[str] | tuple[str, ...]) -> list[dict[str, Any]]:
    """Cross-molecule site pairs: one component attacked, a different one attacking.

    Distinct components only, by position, so two copies of the same reagent are
    still two components. One molecule carrying both halves of a step is not a
    pair here; that is an intramolecular question and outside this function.
    """
    perceived = [perceive(component) for component in components]
    out: list[dict[str, Any]] = []
    for left, right in combinations(range(len(components)), 2):
        for i, j in ((left, right), (right, left)):
            attacked = [m for m in perceived[i] if m.role == "electrophile"]
            attacking = [m for m in perceived[j] if m.role == "nucleophile"]
            if not attacked or not attacking:
                continue
            out.append(
                {
                    "electrophile_component": i,
                    "electrophile_sites": sorted({m.name for m in attacked}),
                    "electrophile_centres": sorted({m.centre for m in attacked}),
                    "nucleophile_component": j,
                    "nucleophile_sites": sorted({m.name for m in attacking}),
                    "nucleophile_centres": sorted({m.centre for m in attacking}),
                }
            )
    return out
