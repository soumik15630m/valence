"""L4: energies, and the one condition under which they mean anything.

A total energy from any electronic-structure method is a number on an arbitrary
scale. Two such numbers may be subtracted only when they describe the same
atoms in the same charge state: the difference between C2H6O and C2H4O is not
a reaction energy, it is the energy of a hydrogen molecule that nobody
mentioned. Retrosynthesis proposals routinely omit by-products, so most
proposed steps do not balance and most reaction energies are therefore not
computable. That is reported as `unknown`, with the surplus named.

This is the whole reason the layer refuses more often than it answers. A
reaction energy printed for an unbalanced equation is not a weak result, it is
a wrong one.

Three more things every number here carries, because each is a way the result
gets over-read:

It is a gas-phase electronic energy at zero kelvin. No zero-point, thermal or
entropic correction, and no solvent. It is not an enthalpy and not a free
energy, so it does not predict which way a reaction runs in a flask.

It is a conformer-set energy. `geometry` says how shallow the search is.

Its deviation from experiment is not established here. GFN2-xTB has published
benchmark accuracies; none of them is measured at this boundary, so no error
bar is attached that would imply otherwise. The convergence thresholds the
program actually met are recorded instead, and those are a precision, not an
accuracy.

Nothing in this module refutes anything.
"""

from __future__ import annotations

from collections.abc import Sequence
from typing import Any

from valence.l0_perception.species import ChemistryError, Element, composition, identity, species
from valence.l4_physical.geometry import (
    GEOMETRY_SCOPE,
    PhysicalScopeError,
    conformers,
)
from valence.l4_physical.xtb import (
    HARTREE_KJ_PER_MOL,
    METHOD,
    PINNED_VERSION,
    XtbFailure,
    XtbUnavailable,
    run,
)
from valence.numeric.linalg import bounded_integer_solution
from valence.ruleset import rule
from valence.verdict import Verdict

#: Bounds on the stoichiometric coefficients, matching L1's. A step needing
#: more than this is not one this layer will price.
MAX_PRODUCT_COEFFICIENT = 4
MAX_PRECURSOR_COEFFICIENT = 8

#: Species whose ground state is not the one their SMILES implies. Molecular
#: oxygen is the case that matters in organic chemistry: written O=O it has no
#: explicit radical electrons, so the spin state taken from the structure is a
#: singlet, and the ground state is a triplet.
#:
#: Measured at this boundary rather than assumed: GFN2-xTB places singlet O2
#: 6.9 kJ/mol *below* the triplet, where experiment has the triplet lower by
#: about 1 eV. The method is a closed-shell single-determinant parameterisation
#: and does not describe this molecule, so it is declined in either spin state
#: rather than answered in one the method gets backwards.
KNOWN_SPIN_MISMATCH = {
    "O=O": "molecular oxygen; the ground state is a triplet and GFN2-xTB orders it wrongly",
}

#: Each species costs a conformer set and an optimisation, so the species count
#: is the cost. A reaction with more listed species than this is declined
#: rather than left to run for an unpredictable time.
MAX_SPECIES = 6

ENERGY_SCOPE = (
    f"A {METHOD.upper()}-xTB {PINNED_VERSION} gas-phase electronic energy difference at "
    "zero kelvin over an exactly balanced equation, with no zero-point, "
    "thermal, entropic or solvation correction. Not an enthalpy and not a free "
    "energy. The method's deviation from experiment is not established at this "
    "boundary. Open-shell species and molecular oxygen are declined rather than "
    f"computed. Geometry: {GEOMETRY_SCOPE}"
)

GAP_SCOPE = (
    f"A {METHOD.upper()}-xTB {PINNED_VERSION} frontier orbital gap of the optimised gas-phase "
    "species. A gap is not a stability: it correlates with kinetic persistence "
    "qualitatively and within a series of like compounds, and a small gap is "
    "not evidence that a compound cannot be isolated. No threshold is encoded "
    "and none is implied. In a reaction context this reports the product only; "
    "ask about a precursor through assess_molecule. Open-shell species are "
    f"declined. Geometry: {GEOMETRY_SCOPE}"
)


def _label(element: Element) -> str:
    symbol, isotope = element
    return symbol if not isotope else f"{isotope}{symbol}"


def balanced_stoichiometry(product: str, precursors: Sequence[str]) -> dict[str, Any]:
    """Integer coefficients balancing every atom and the total charge, or why not.

    Stricter than L1's closure on purpose. Closure works over skeleton
    elements, which is right for deciding whether a by-product is missing. An
    energy difference needs every atom, hydrogen included, and the charge too:
    a proton unaccounted for is tens of kJ/mol.
    """
    if not precursors:
        raise ChemistryError("At least one precursor is required")

    keys = tuple(
        sorted(
            {key for smiles in (product, *precursors) for key in composition(smiles)}, key=_label
        )
    )
    columns: list[list[int]] = [
        [composition(p)[k] for k in keys] + [identity(p).charge] for p in precursors
    ]
    columns.append([-composition(product)[k] for k in keys] + [-identity(product).charge])
    labels = [*precursors, product]

    surplus = {
        _label(k): sum(composition(p)[k] for p in precursors) - composition(product)[k]
        for k in keys
    }
    surplus = {element: count for element, count in surplus.items() if count}
    charge_surplus = sum(identity(p).charge for p in precursors) - identity(product).charge

    bounds = [(1, MAX_PRECURSOR_COEFFICIENT) for _ in precursors]
    bounds.append((1, MAX_PRODUCT_COEFFICIENT))

    integral = bounded_integer_solution(columns, bounds)
    if integral is None:
        return {
            "status": "unbalanced",
            "reason": (
                "no integer coefficients balance every atom and the charge within "
                "the declared bounds; an energy difference between different atom "
                "sets is not a reaction energy"
            ),
            "atom_surplus_at_unit_coefficients": surplus,
            "charge_surplus_at_unit_coefficients": charge_surplus,
            "bound": {
                "product": MAX_PRODUCT_COEFFICIENT,
                "precursor": MAX_PRECURSOR_COEFFICIENT,
            },
        }
    return {
        "status": "balanced",
        "reason": "every atom and the total charge balance",
        "coefficients": dict(zip(labels, integral, strict=True)),
    }


def _require_in_scope(placed: Any) -> None:
    """Refuse the chemistry this method is not parameterised for.

    An open-shell species is declined rather than computed. GFN2-xTB is a
    closed-shell single-determinant method, and its failure on the commonest
    open-shell molecule is measured above, not supposed. Declining is
    `unknown`: no number, and no pretence of one.
    """
    if placed.identity in KNOWN_SPIN_MISMATCH:
        raise PhysicalScopeError(
            f"{placed.identity} is excluded: {KNOWN_SPIN_MISMATCH[placed.identity]}"
        )
    if placed.unpaired_electrons:
        raise PhysicalScopeError(
            f"{placed.identity} carries {placed.unpaired_electrons} unpaired "
            "electrons; this method is a closed-shell parameterisation and an "
            "open-shell energy from it is not supported here"
        )


def species_energy(smiles: str, **options: Any) -> dict[str, Any]:
    """Lowest optimised conformer energy for one species, with its provenance."""
    placed = conformers(smiles)
    _require_in_scope(placed)
    runs = [
        run(
            xyz,
            charge=placed.charge,
            unpaired_electrons=placed.unpaired_electrons,
            optimise=True,
            **options,
        )
        for xyz in placed.xyz
    ]
    best = min(runs, key=lambda r: r.total_energy_hartree)
    return {
        "identity": placed.identity,
        "energy_hartree": best.total_energy_hartree,
        "homo_lumo_gap_ev": best.homo_lumo_gap_ev,
        "conformers_computed": len(runs),
        "energy_spread_kj_per_mol": round(
            (max(r.total_energy_hartree for r in runs) - best.total_energy_hartree)
            * HARTREE_KJ_PER_MOL,
            3,
        ),
        "geometry": placed.settings,
        "calculation": best.settings,
    }


def reaction_energy(product: str, precursors: Sequence[str], **options: Any) -> dict[str, Any]:
    """Electronic reaction energy over a balanced equation, or why there is none."""
    if len(precursors) + 1 > MAX_SPECIES:
        return {
            "status": "declined",
            "reason": (
                f"{len(precursors) + 1} listed species exceeds the declared ceiling "
                f"of {MAX_SPECIES}; each one costs a conformer search and an optimisation"
            ),
        }
    balance = balanced_stoichiometry(product, precursors)
    if balance["status"] != "balanced":
        # Nested rather than merged: spreading the balance would overwrite this
        # status with its own and the caller would read "unbalanced" as a result.
        return {"status": "declined", "reason": balance["reason"], "balance": balance}

    coefficients = balance["coefficients"]
    energies = {smiles: species_energy(smiles, **options) for smiles in {product, *precursors}}

    reactant_side = sum(coefficients[p] * energies[p]["energy_hartree"] for p in precursors)
    product_side = coefficients[product] * energies[product]["energy_hartree"]
    delta = product_side - reactant_side

    return {
        "status": "computed",
        "coefficients": coefficients,
        "reaction_energy_hartree": delta,
        "reaction_energy_kj_per_mol": round(delta * HARTREE_KJ_PER_MOL, 3),
        "direction": "downhill" if delta < 0 else "uphill",
        "species": energies,
    }


@rule(
    id="L4.energetics.reaction_energy",
    layer="L4",
    summary="Compute the electronic reaction energy where the equation balances exactly",
    scope=ENERGY_SCOPE,
    citation=("GFN2-xTB; Bannwarth, Ehlert, Grimme, J. Chem. Theory Comput. 2019, 15, 1652"),
    emits=("estimate", "unknown", "error"),
)
def check_reaction_energy(product: str, precursors: Sequence[str], **_: Any) -> list[Verdict]:
    try:
        result = reaction_energy(product, precursors)
    except (PhysicalScopeError, XtbUnavailable) as exc:
        return [
            Verdict(
                rule="L4.energetics.reaction_energy",
                layer="L4",
                kind="unknown",
                claim=str(exc),
                scope=ENERGY_SCOPE,
            )
        ]
    except (XtbFailure, ChemistryError) as exc:
        return [
            Verdict(
                rule="L4.energetics.reaction_energy",
                layer="L4",
                kind="error",
                claim=f"{type(exc).__name__}: {exc}",
                scope=ENERGY_SCOPE,
            )
        ]

    if result["status"] != "computed":
        return [
            Verdict(
                rule="L4.energetics.reaction_energy",
                layer="L4",
                kind="unknown",
                claim=result["reason"],
                scope=ENERGY_SCOPE,
                data=result,
            )
        ]
    return [
        Verdict(
            rule="L4.energetics.reaction_energy",
            layer="L4",
            kind="estimate",
            claim=(
                f"The balanced equation is {result['direction']} by "
                f"{abs(result['reaction_energy_kj_per_mol'])} kJ/mol of electronic energy"
            ),
            scope=ENERGY_SCOPE,
            data=result,
        )
    ]


@rule(
    id="L4.stability.frontier_gap",
    layer="L4",
    summary="Compute the frontier orbital gap of one optimised species",
    scope=GAP_SCOPE,
    citation=("GFN2-xTB; Bannwarth, Ehlert, Grimme, J. Chem. Theory Comput. 2019, 15, 1652"),
    emits=("estimate", "unknown", "error"),
    subject="species",
)
def check_frontier_gap(product: str, precursors: Sequence[str], **_: Any) -> list[Verdict]:
    del precursors
    try:
        result = species_energy(product)
    except (PhysicalScopeError, XtbUnavailable) as exc:
        return [
            Verdict(
                rule="L4.stability.frontier_gap",
                layer="L4",
                kind="unknown",
                claim=str(exc),
                scope=GAP_SCOPE,
            )
        ]
    except (XtbFailure, ChemistryError) as exc:
        return [
            Verdict(
                rule="L4.stability.frontier_gap",
                layer="L4",
                kind="error",
                claim=f"{type(exc).__name__}: {exc}",
                scope=GAP_SCOPE,
            )
        ]
    return [
        Verdict(
            rule="L4.stability.frontier_gap",
            layer="L4",
            kind="estimate",
            claim=(
                f"The optimised species has a frontier orbital gap of "
                f"{round(result['homo_lumo_gap_ev'], 3)} eV"
            ),
            scope=GAP_SCOPE,
            data=result,
        )
    ]


def physical_report(smiles: str, **options: Any) -> dict[str, Any]:
    """Computed physical quantities for one species, or the reason there are none."""
    try:
        result = species_energy(smiles, **options)
    except PhysicalScopeError as exc:
        return {"status": "out_of_scope", "reason": str(exc), "identity": species(smiles).smiles}
    except XtbUnavailable as exc:
        return {"status": "unavailable", "reason": str(exc), "identity": species(smiles).smiles}
    except XtbFailure as exc:
        return {"status": "error", "reason": str(exc), "identity": species(smiles).smiles}
    return {
        "status": "computed",
        **result,
        "limitation": (
            "A gas-phase electronic energy and frontier gap at zero kelvin. "
            "Neither is a stability, a solubility or a feasibility claim, and "
            "neither has an error against experiment established here"
        ),
    }
