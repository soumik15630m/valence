"""L1: conservation.

A finding here only matters if it is sound, so this layer is deliberately
narrow about what it is willing to refute.

Counting atoms cannot refute much. A reported reaction routinely omits
by-products, and those by-products carry skeleton atoms away: Boc deprotection
sheds isobutylene and carbon dioxide, a Suzuki coupling sheds boron. Demanding a
closed equality balance therefore refutes two of the most common reaction
classes in the corpus. Excess on the precursor side is normal chemistry.

What survives as sound at the count level is narrow: an enforced element the
product requires and no precursor supplies at all. Everything stronger needs an
atom map, which is why `L1.provenance.atom_map` and not the balance rule is the
powerful falsifier in this layer.
"""

from __future__ import annotations

from collections import Counter
from collections.abc import Sequence
from typing import Any

from rdkit import Chem

from valence.l0_perception.species import ChemistryError, Element, composition, identity
from valence.numeric.linalg import (
    bounded_integer_solution,
    feasible_strictly_positive,
    search_space,
)
from valence.ruleset import SCOPE_REPRESENTED, rule
from valence.verdict import Verdict

#: Elements whose source a reported reaction routinely leaves unlisted:
#: hydrogen from acid, base or reductant, oxygen from air, solvent or oxidant,
#: halide from a salt, alkali and alkaline earth metals from bases and
#: counter-ions. No finding is made about these. Everything else is skeleton.
OMITTABLE: frozenset[str] = frozenset(
    {"H", "O", "Cl", "Br", "I", "Na", "K", "Li", "Cs", "Rb", "Ca", "Mg", "Zn", "Ag"}
)

#: Bounds for the closure observation only. No refutation depends on them.
MAX_PRODUCT_COEFFICIENT = 4
MAX_PRECURSOR_COEFFICIENT = 8
MAX_SEARCH_SPACE = 500_000

DEFICIT_SCOPE = (
    "An enforced element is one outside the omittable set "
    f"({', '.join(sorted(OMITTABLE))}), whose source a reported reaction routinely "
    "leaves unlisted, isotope labels of those elements included: deuterium arrives "
    "by exchange with an unlisted D2O as readily as hydrogen does. The finding is "
    "that no listed precursor supplies the element-isotope pair at all, not that "
    "the quantities disagree. " + SCOPE_REPRESENTED
)
CLOSURE_SCOPE = (
    "An observation, never a refutation. Precursor excess is ordinary chemistry: "
    "unlisted by-products carry skeleton atoms away, so an open balance is not a "
    "defect. " + SCOPE_REPRESENTED
)
REDOX_SCOPE = (
    "Carbon oxidation states only, summed over the listed species. An "
    "observation, never a refutation: oxidants and reductants are among the "
    "species a reported reaction most often omits. " + SCOPE_REPRESENTED
)
CHARGE_SCOPE = (
    "An observation, never a refutation: counter-ions are routinely absent from "
    "a reported reaction. " + SCOPE_REPRESENTED
)
PROVENANCE_SCOPE = (
    "The supplied atom map is taken as given. The finding applies only to a map "
    "that labels every product atom and labels none of them twice, where a "
    "product label appears in no precursor; such a map contradicts itself. An "
    "incomplete map yields no finding. " + SCOPE_REPRESENTED
)

#: Pauling electronegativity, enough elements to cover organic chemistry.
# fmt: off
ELECTRONEGATIVITY: dict[str, float] = {
    "H": 2.20, "Li": 0.98, "Be": 1.57, "B": 2.04, "C": 2.55, "N": 3.04, "O": 3.44,
    "F": 3.98, "Na": 0.93, "Mg": 1.31, "Al": 1.61, "Si": 1.90, "P": 2.19, "S": 2.58,
    "Cl": 3.16, "K": 0.82, "Ca": 1.00, "Ti": 1.54, "Cr": 1.66, "Mn": 1.55, "Fe": 1.83,
    "Co": 1.88, "Ni": 1.91, "Cu": 1.90, "Zn": 1.65, "Ga": 1.81, "Ge": 2.01, "As": 2.18,
    "Se": 2.55, "Br": 2.96, "Rb": 0.82, "Sr": 0.95, "Zr": 1.33, "Mo": 2.16, "Ru": 2.20,
    "Rh": 2.28, "Pd": 2.20, "Ag": 1.93, "Cd": 1.69, "In": 1.78, "Sn": 1.96, "Sb": 2.05,
    "Te": 2.10, "I": 2.66, "Cs": 0.79, "Ba": 0.89, "Pt": 2.28, "Au": 2.54, "Hg": 2.00,
    "Tl": 1.62, "Pb": 2.33, "Bi": 2.02,
}
# fmt: on


def skeleton_elements(
    product: str, precursors: Sequence[str], *, omittable: frozenset[str] = OMITTABLE
) -> tuple[str, ...]:
    present: set[str] = set()
    for smiles in (product, *precursors):
        present.update(symbol for symbol, _ in composition(smiles))
    return tuple(sorted(present - omittable))


def _label(key: Element) -> str:
    symbol, isotope = key
    return f"{isotope}{symbol}" if isotope else symbol


def deficit(product: str, precursors: Sequence[str]) -> dict[str, Any]:
    """Enforced element-isotope pairs the product needs and nothing supplies.

    Sound regardless of stoichiometry: no choice of coefficients can produce an
    atom that appears in no precursor.
    """
    if not precursors:
        raise ChemistryError("At least one precursor is required", "nothing_listed")
    enforced = set(skeleton_elements(product, precursors))
    supplied: Counter[Element] = Counter()
    for smiles in precursors:
        supplied.update(composition(smiles))
    required = composition(product)
    missing = sorted(
        (key for key in required if key[0] in enforced and supplied[key] == 0),
        key=_label,
    )
    return {
        "status": "unsourced" if missing else "sourced",
        "enforced_elements": sorted(enforced),
        "unsourced": [_label(key) for key in missing],
        "required": {
            _label(k): v for k, v in sorted(required.items(), key=lambda kv: _label(kv[0]))
        },
        "supplied": {
            _label(k): v for k, v in sorted(supplied.items(), key=lambda kv: _label(kv[0]))
        },
    }


@rule(
    id="L1.balance.deficit",
    layer="L1",
    summary="Every enforced element the product contains needs some listed source",
    scope=DEFICIT_SCOPE,
    citation="Conservation of mass; no stoichiometry creates an absent element",
    emits=("refutation", "consistency"),
)
def check_deficit(product: str, precursors: Sequence[str], **_: Any) -> list[Verdict]:
    result = deficit(product, precursors)
    if result["status"] == "unsourced":
        return [
            Verdict(
                rule="L1.balance.deficit",
                layer="L1",
                kind="refutation",
                claim=(
                    "The product contains "
                    + ", ".join(result["unsourced"])
                    + " and no listed precursor supplies it"
                ),
                scope=DEFICIT_SCOPE,
                derivation=(
                    f"Enforced elements: {', '.join(result['enforced_elements'])}",
                    f"Required by the product: {result['required']}",
                    f"Supplied by the listed precursors: {result['supplied']}",
                    "No coefficient choice can source an element that is absent",
                ),
                data=result,
            )
        ]
    return [
        Verdict(
            rule="L1.balance.deficit",
            layer="L1",
            kind="consistency",
            claim="Every enforced element in the product has a listed source",
            scope=DEFICIT_SCOPE,
            data=result,
        )
    ]


def closure(product: str, precursors: Sequence[str]) -> dict[str, Any]:
    """Whether a closed stoichiometry exists with no unlisted by-product.

    An open balance is reported, not held against the claim. The per-element
    surplus is the useful part: it says which atoms must be leaving in something
    the record does not mention.
    """
    if not precursors:
        raise ChemistryError("At least one precursor is required", "nothing_listed")
    enforced = skeleton_elements(product, precursors)
    if not enforced:
        return {
            "status": "unknown",
            "reason": "no_skeleton_element_outside_the_omittable_set",
            "enforced_elements": [],
        }
    keys = tuple(
        sorted(
            {
                key
                for smiles in (product, *precursors)
                for key in composition(smiles)
                if key[0] in set(enforced)
            },
            key=_label,
        )
    )
    columns: list[list[int]] = [[composition(p)[k] for k in keys] for p in precursors]
    columns.append([-composition(product)[k] for k in keys])
    labels = [*precursors, product]

    surplus = {
        _label(k): sum(composition(p)[k] for p in precursors) - composition(product)[k]
        for k in keys
    }
    rational = feasible_strictly_positive(columns, range(len(columns)))
    if rational is None:
        return {
            "status": "open",
            "reason": "no_closed_stoichiometry_exists_over_the_enforced_elements",
            "enforced_elements": list(enforced),
            "surplus_at_unit_coefficients": surplus,
        }
    bounds = [(1, MAX_PRECURSOR_COEFFICIENT) for _ in precursors]
    bounds.append((1, MAX_PRODUCT_COEFFICIENT))
    if search_space(bounds) > MAX_SEARCH_SPACE:
        return {
            "status": "unknown",
            "reason": "integer_search_space_too_large_for_an_exhaustive_decision",
            "enforced_elements": list(enforced),
        }
    integral = bounded_integer_solution(columns, bounds)
    if integral is None:
        return {
            "status": "open",
            "reason": "no_closed_integer_stoichiometry_within_the_declared_bounds",
            "enforced_elements": list(enforced),
            "surplus_at_unit_coefficients": surplus,
            "bound": {
                "product": MAX_PRODUCT_COEFFICIENT,
                "precursor": MAX_PRECURSOR_COEFFICIENT,
            },
        }
    return {
        "status": "closed",
        "reason": "a_closed_integer_stoichiometry_exists",
        "enforced_elements": list(enforced),
        "coefficients": dict(zip(labels, integral, strict=True)),
        "surplus_at_unit_coefficients": surplus,
    }


@rule(
    id="L1.balance.closure",
    layer="L1",
    summary="Record whether a closed stoichiometry exists with no unlisted by-product",
    scope=CLOSURE_SCOPE,
    citation="Stoichiometric conservation of mass; Dalton 1808",
    emits=("estimate", "unknown"),
)
def check_closure(product: str, precursors: Sequence[str], **_: Any) -> list[Verdict]:
    result = closure(product, precursors)
    if result["status"] == "unknown":
        return [
            Verdict(
                rule="L1.balance.closure",
                layer="L1",
                kind="unknown",
                claim=result["reason"],
                scope=CLOSURE_SCOPE,
                data=result,
            )
        ]
    closed = result["status"] == "closed"
    return [
        Verdict(
            rule="L1.balance.closure",
            layer="L1",
            kind="estimate",
            claim=(
                "A closed stoichiometry exists over the enforced elements"
                if closed
                else "No closed stoichiometry exists; skeleton atoms leave in an "
                "unlisted by-product"
            ),
            scope=CLOSURE_SCOPE,
            data=result,
        )
    ]


def oxidation_states(smiles: str) -> dict[int, int]:
    """Oxidation state per atom index, by the electronegativity convention.

    Each bond assigns its order to the more electronegative partner as negative
    and to the other as positive; a bond between like atoms contributes nothing.
    Implicit hydrogens are added explicitly first so they are counted.
    """
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ChemistryError(f"Uninterpretable SMILES: {smiles!r}")
    mol = Chem.AddHs(mol)
    states: dict[int, int] = {}
    for atom in mol.GetAtoms():
        symbol = atom.GetSymbol()
        if symbol not in ELECTRONEGATIVITY:
            raise ChemistryError(f"No electronegativity recorded for {symbol}")
        state = atom.GetFormalCharge()
        for bond in atom.GetBonds():
            other = bond.GetOtherAtom(atom)
            other_symbol = other.GetSymbol()
            if other_symbol not in ELECTRONEGATIVITY:
                raise ChemistryError(f"No electronegativity recorded for {other_symbol}")
            mine, theirs = ELECTRONEGATIVITY[symbol], ELECTRONEGATIVITY[other_symbol]
            if mine == theirs:
                continue
            order = int(round(bond.GetBondTypeAsDouble()))
            state += -order if mine > theirs else order
        states[atom.GetIdx()] = state
    return states


def carbon_oxidation_total(smiles: str) -> int:
    """Summed oxidation state of carbon only.

    Summing over every atom is useless: the total is identically zero for any
    neutral species. Carbon is where organic redox bookkeeping lives.
    """
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ChemistryError(f"Uninterpretable SMILES: {smiles!r}")
    with_hydrogens = Chem.AddHs(mol)
    states = oxidation_states(smiles)
    return sum(
        state
        for index, state in states.items()
        if with_hydrogens.GetAtomWithIdx(index).GetSymbol() == "C"
    )


def electron_balance(product: str, precursors: Sequence[str]) -> dict[str, Any]:
    """Net change in summed carbon oxidation state across the listed species."""
    left = sum(carbon_oxidation_total(p) for p in precursors)
    right = carbon_oxidation_total(product)
    return {
        "precursor_carbon_oxidation_total": left,
        "product_carbon_oxidation_total": right,
        "net_change": right - left,
    }


@rule(
    id="L1.redox.electrons",
    layer="L1",
    summary="Record the net change in carbon oxidation state across the listed species",
    scope=REDOX_SCOPE,
    citation="IUPAC oxidation state definition; Karen et al., Pure Appl. Chem. 2016",
    emits=("estimate", "error"),
)
def check_redox(product: str, precursors: Sequence[str], **_: Any) -> list[Verdict]:
    try:
        result = electron_balance(product, precursors)
    except ChemistryError as exc:
        return [
            Verdict(
                rule="L1.redox.electrons",
                layer="L1",
                kind="error",
                claim=str(exc),
                scope=REDOX_SCOPE,
            )
        ]
    net = result["net_change"]
    if net == 0:
        claim = "Carbon oxidation state is unchanged across the listed species"
    elif net < 0:
        claim = f"Carbon is reduced by {-net} with no listed reductant"
    else:
        claim = f"Carbon is oxidised by {net} with no listed oxidant"
    return [
        Verdict(
            rule="L1.redox.electrons",
            layer="L1",
            kind="estimate",
            claim=claim,
            scope=REDOX_SCOPE,
            data=result,
        )
    ]


def charge_balance(product: str, precursors: Sequence[str]) -> dict[str, Any]:
    left = sum(identity(p).charge for p in precursors)
    right = identity(product).charge
    return {"precursor_charge": left, "product_charge": right, "net_change": right - left}


@rule(
    id="L1.charge.net",
    layer="L1",
    summary="Record the net formal charge change across the listed species",
    scope=CHARGE_SCOPE,
    citation="Conservation of charge",
    emits=("estimate",),
)
def check_charge(product: str, precursors: Sequence[str], **_: Any) -> list[Verdict]:
    result = charge_balance(product, precursors)
    net = result["net_change"]
    return [
        Verdict(
            rule="L1.charge.net",
            layer="L1",
            kind="estimate",
            claim=(
                "Formal charge balances across the listed species"
                if net == 0
                else f"Net formal charge change of {net:+d} has no listed counter-ion"
            ),
            scope=CHARGE_SCOPE,
            data=result,
        )
    ]


def map_validity(mapped_reaction: str) -> dict[str, Any]:
    """Whether a supplied atom map is self-consistent, before asking what it shows.

    Validity and provenance are different questions and a consumer needs them
    apart: a map that labels one atom twice, or has an atom change element
    across the arrow, is broken and proves nothing either way, while a valid
    map that leaves a product atom unsourced is a finding about the chemistry.
    Collapsing the two would let a broken map refute a reaction.
    """
    if ">>" not in mapped_reaction:
        raise ChemistryError("A mapped reaction must contain '>>'", "uninterpretable")
    left, right = mapped_reaction.split(">>")
    reactants, products = Chem.MolFromSmiles(left), Chem.MolFromSmiles(right)
    if reactants is None or products is None:
        raise ChemistryError("Uninterpretable mapped reaction", "uninterpretable")
    sides = (("product", products), ("reactant", reactants))
    for side, mol in sides:
        numbers = [a.GetAtomMapNum() for a in mol.GetAtoms() if a.GetAtomMapNum()]
        duplicates = sorted({n for n in numbers if numbers.count(n) > 1})
        if duplicates:
            return {
                "status": "invalid",
                "reason": f"duplicate_{side}_map_numbers",
                "duplicates": duplicates,
            }
    # A map number names one atom on both sides, so the atom it names cannot
    # change element or isotope across the arrow. A map that says it does is
    # not a weaker map, it is an invalid one.
    labels = {
        side: {
            a.GetAtomMapNum(): (a.GetSymbol(), a.GetIsotope())
            for a in mol.GetAtoms()
            if a.GetAtomMapNum()
        }
        for side, mol in sides
    }
    transmuted = sorted(
        number
        for number, label in labels["product"].items()
        if number in labels["reactant"] and labels["reactant"][number] != label
    )
    if transmuted:
        return {
            "status": "invalid",
            "reason": "mapped_element_or_isotope_changes_across_the_arrow",
            "transmuted": transmuted,
        }
    if any(a.GetAtomMapNum() == 0 for a in products.GetAtoms()):
        return {"status": "incomplete", "reason": "unmapped_product_atoms"}
    return {"status": "valid", "reason": "every_product_atom_is_labelled_consistently"}


def mapped_provenance(mapped_reaction: str) -> dict[str, Any]:
    """Check a supplied atom map for product atoms it leaves unsourced."""
    validity = map_validity(mapped_reaction)
    if validity["status"] != "valid":
        return validity
    left, right = mapped_reaction.split(">>")
    reactants, products = Chem.MolFromSmiles(left), Chem.MolFromSmiles(right)
    product_maps = [a.GetAtomMapNum() for a in products.GetAtoms()]
    reactant_maps = {a.GetAtomMapNum() for a in reactants.GetAtoms() if a.GetAtomMapNum()}
    unsourced = sorted(set(product_maps) - reactant_maps)
    return {
        "status": "unsourced" if unsourced else "complete",
        "unsourced_product_maps": unsourced,
        "product_atom_count": len(product_maps),
    }


@rule(
    id="L1.provenance.atom_map",
    layer="L1",
    summary="A self-consistent complete atom map gives every product atom an origin",
    scope=PROVENANCE_SCOPE,
    citation="Atom-atom mapping provenance; Chen et al., J. Cheminform. 2013",
    emits=("refutation", "consistency", "unknown"),
)
def check_mapped_provenance(
    product: str, precursors: Sequence[str], *, mapped_reaction: str | None = None, **_: Any
) -> list[Verdict]:
    if mapped_reaction is None:
        return [
            Verdict(
                rule="L1.provenance.atom_map",
                layer="L1",
                kind="unknown",
                claim="No atom map was supplied",
                scope=PROVENANCE_SCOPE,
            )
        ]
    try:
        result = mapped_provenance(mapped_reaction)
    except ChemistryError as exc:
        return [
            Verdict(
                rule="L1.provenance.atom_map",
                layer="L1",
                kind="unknown",
                claim=str(exc),
                scope=PROVENANCE_SCOPE,
            )
        ]
    if result["status"] == "unsourced":
        return [
            Verdict(
                rule="L1.provenance.atom_map",
                layer="L1",
                kind="refutation",
                claim="A product atom has no origin in any listed precursor",
                scope=PROVENANCE_SCOPE,
                derivation=(
                    "The supplied map labels every product atom and labels none twice",
                    f"Product labels absent from the precursors: "
                    f"{result['unsourced_product_maps']}",
                    "A map that claims completeness cannot leave a product atom unsourced",
                ),
                data=result,
            )
        ]
    if result["status"] == "complete":
        return [
            Verdict(
                rule="L1.provenance.atom_map",
                layer="L1",
                kind="consistency",
                claim="Every product atom is sourced from a listed precursor",
                scope=PROVENANCE_SCOPE,
                data=result,
            )
        ]
    return [
        Verdict(
            rule="L1.provenance.atom_map",
            layer="L1",
            kind="unknown",
            claim=result["reason"],
            scope=PROVENANCE_SCOPE,
            data=result,
        )
    ]
