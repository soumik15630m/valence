"""L4: energies, and the conditions under which they mean anything.

Every expected value here comes from chemistry established outside this code.
Sign tests and orderings, not absolute energies: a GFN2-xTB total energy is a
number on an arbitrary scale, and asserting the one this program happens to
print would test nothing but that it still prints it.

What is asserted:

- conjugation narrows the frontier gap, monotonically, across a polyene series
- hydrogenating an alkene is downhill
- an unbalanced equation yields no energy at all
- a tool failure or a missing binary never becomes a number
- the chemistry this method is not parameterised for is declined

The expensive tests are marked and skipped where the pinned binary is absent,
so the suite still runs without it. The skip is reported rather than silent.
"""

from __future__ import annotations

import pytest

from valence import assess_molecule, assess_reaction, compute_physical
from valence.l0_perception.species import ChemistryError
from valence.l4_physical import xtb
from valence.l4_physical.energetics import (
    ENERGY_SCOPE,
    GAP_SCOPE,
    KNOWN_SPIN_MISMATCH,
    MAX_SPECIES,
    balanced_stoichiometry,
    reaction_energy,
    species_energy,
)
from valence.l4_physical.geometry import (
    CONFORMERS,
    EMBED_SEED,
    MAX_HEAVY_ATOMS,
    PhysicalScopeError,
    conformers,
)
from valence.ruleset import OPTIONAL_LAYERS, RULES, SUBJECTS

needs_xtb = pytest.mark.skipif(
    not xtb.available(),
    reason=f"no working xtb {xtb.PINNED_VERSION}: absent, wrong version, or a build "
    "that cannot finish a calculation",
)

# C=C through C=CC=CC=CC=C. Longer conjugation, narrower gap: particle in a box,
# and the ultraviolet spectra of the polyenes.
POLYENES = ("C=C", "C=CC=C", "C=CC=CC=C", "C=CC=CC=CC=C")


# --- the balance gate, which needs no external program -----------------------


def test_an_equation_missing_its_by_product_does_not_balance():
    """Esterification without the water: the commonest case in a route."""
    result = balanced_stoichiometry("CCOC(C)=O", ["CCO", "CC(=O)O"])
    assert result["status"] == "unbalanced"
    assert result["atom_surplus_at_unit_coefficients"] == {"H": 2, "O": 1}


def test_an_equation_needing_coefficients_still_balances():
    result = balanced_stoichiometry("O", ["[H][H]", "O=O"])
    assert result["status"] == "balanced"
    assert result["coefficients"] == {"[H][H]": 2, "O=O": 1, "O": 2}


def test_a_balanced_equation_is_recognised_at_unit_coefficients():
    result = balanced_stoichiometry("C1CCCCC1", ["C1=CCCCC1", "[H][H]"])
    assert result["status"] == "balanced"
    assert set(result["coefficients"].values()) == {1}


def test_hydrogen_is_counted_so_an_addition_is_not_mistaken_for_a_balance():
    """The reason this is stricter than L1's closure, which may omit hydrogen."""
    result = balanced_stoichiometry("CCO", ["C=C", "O"])
    assert result["status"] == "balanced"
    assert balanced_stoichiometry("CC=O", ["CCO"])["status"] == "unbalanced"


def test_charge_must_balance_too():
    """A proton unaccounted for is tens of kilojoules."""
    result = balanced_stoichiometry("CC(=O)[O-]", ["CC(=O)O"])
    assert result["status"] == "unbalanced"
    assert result["charge_surplus_at_unit_coefficients"] == 1


def test_charge_alone_can_make_an_otherwise_balanced_equation_unbalanced():
    """Same atoms on both sides, different charge: the charge row is the only
    thing that can catch it, so this fails if that row is dropped."""
    # Methyl anion and methyl cation: C1H3 on both sides, charge -1 against +1.
    # Every atom row sums to zero, so only the charge row can catch this.
    result = balanced_stoichiometry("[CH3-]", ["[CH3+]"])
    assert result["status"] == "unbalanced"
    assert not result["atom_surplus_at_unit_coefficients"]
    assert result["charge_surplus_at_unit_coefficients"] == 2


def test_an_isotope_is_a_different_atom_for_balance():
    assert balanced_stoichiometry("[2H]CO", ["CO"])["status"] == "unbalanced"


def test_no_precursors_is_refused():
    with pytest.raises(ChemistryError):
        balanced_stoichiometry("CCO", [])


# --- the declared scope ------------------------------------------------------


def test_a_salt_is_declined_rather_than_placed_at_an_arbitrary_separation():
    with pytest.raises(PhysicalScopeError, match="fragment"):
        conformers("CC(=O)[O-].[Na+]")


def test_a_molecule_past_the_size_ceiling_is_declined():
    big = "C" * (MAX_HEAVY_ATOMS + 5)
    with pytest.raises(PhysicalScopeError, match="heavy atoms"):
        conformers(big)


def test_the_conformer_settings_are_recorded_so_an_energy_is_reproducible():
    placed = conformers("CCO")
    assert placed.settings["seed"] == EMBED_SEED
    assert placed.settings["conformers_requested"] == CONFORMERS
    assert placed.settings["rdkit_version"]
    assert len(placed.xyz) == placed.settings["conformers_embedded"]


def test_the_same_molecule_gives_the_same_coordinates_twice():
    """An unseeded embedding would make every energy a different number."""
    assert conformers("CC(=O)Oc1ccccc1C(=O)O").xyz == conformers("CC(=O)Oc1ccccc1C(=O)O").xyz


def test_a_different_seed_is_a_different_conformer_set():
    """So that pinning the seed is load-bearing rather than decorative."""
    assert conformers("CCCCCCO", seed=1).xyz != conformers("CCCCCCO", seed=2).xyz


def test_charge_and_spin_come_from_the_structure():
    assert conformers("CC(=O)[O-]").charge == -1
    assert conformers("C[NH3+]").charge == 1
    assert conformers("CCO").unpaired_electrons == 0
    assert conformers("C[CH2]").unpaired_electrons == 1


def test_a_reaction_with_too_many_species_is_declined_before_any_calculation():
    many = ["C"] * MAX_SPECIES
    result = reaction_energy("CCO", many)
    assert result["status"] == "declined"
    assert "ceiling" in result["reason"]


# --- parsing: a missing number never becomes a default -----------------------


MINIMAL_OUTPUT = """
   *** GEOMETRY OPTIMIZATION CONVERGED AFTER 10 ITERATIONS ***
          | TOTAL ENERGY              -11.394338583687 Eh   |
          | HOMO-LUMO GAP              12.882506406043 eV   |
normal termination of xtb
"""


def test_the_final_block_is_parsed_and_not_the_first_summary():
    """With --opt the unoptimised summary is printed first; taking it is wrong."""
    two_blocks = (
        "          | TOTAL ENERGY              -11.387546324874 Eh   |\n"
        "          | HOMO-LUMO GAP              12.454292870361 eV   |\n" + MINIMAL_OUTPUT
    )
    energy, gap = xtb.parse(two_blocks, optimise=True)
    assert energy == pytest.approx(-11.394338583687)
    assert gap == pytest.approx(12.882506406043)


def test_output_with_no_energy_raises_rather_than_returning_zero():
    with pytest.raises(xtb.XtbFailure, match="no final total energy"):
        xtb.parse("normal termination of xtb\n", optimise=False)


def test_output_with_no_gap_raises():
    partial = "          | TOTAL ENERGY  -11.0 Eh   |\nnormal termination of xtb\n"
    with pytest.raises(xtb.XtbFailure, match="HOMO-LUMO gap"):
        xtb.parse(partial, optimise=False)


def test_a_run_that_did_not_terminate_normally_is_a_failure():
    truncated = MINIMAL_OUTPUT.replace("normal termination of xtb", "")
    with pytest.raises(xtb.XtbFailure, match="normal termination"):
        xtb.parse(truncated, optimise=True)


def test_an_unconverged_geometry_is_a_failure_even_with_an_energy_present():
    """xtb can exit zero here, so the exit code alone is not enough."""
    unconverged = MINIMAL_OUTPUT.replace(
        "*** GEOMETRY OPTIMIZATION CONVERGED AFTER 10 ITERATIONS ***",
        "FAILED TO CONVERGE GEOMETRY OPTIMIZATION",
    )
    with pytest.raises(xtb.XtbFailure, match="did not converge"):
        xtb.parse(unconverged, optimise=True)


def test_an_unconverged_scf_is_a_failure():
    with pytest.raises(xtb.XtbFailure, match="SCF"):
        xtb.parse("SCF not converged\n" + MINIMAL_OUTPUT, optimise=True)


def test_an_optimisation_with_no_convergence_marker_is_a_failure():
    silent = MINIMAL_OUTPUT.replace(
        "   *** GEOMETRY OPTIMIZATION CONVERGED AFTER 10 ITERATIONS ***", ""
    )
    with pytest.raises(xtb.XtbFailure, match="no convergence was reported"):
        xtb.parse(silent, optimise=True)
    # The same output is fine for a single point, which optimises nothing.
    assert xtb.parse(silent, optimise=False)[0] == pytest.approx(-11.394338583687)


# --- the version pin --------------------------------------------------------


def test_a_version_other_than_the_pinned_one_is_refused(monkeypatch: pytest.MonkeyPatch):
    """An energy from a different xTB is a different measurement."""
    monkeypatch.setattr(xtb, "installed_version", lambda: "6.6.0")
    with pytest.raises(xtb.XtbUnavailable, match="pinned"):
        xtb.require()
    assert xtb.available() is False


def test_a_build_that_reports_the_pinned_version_but_cannot_run_is_not_available(
    monkeypatch: pytest.MonkeyPatch,
):
    """Reporting the pinned version is not the same as being the pinned build.

    Debian's xtb 6.7.1-3 answers --version normally and then dies on a malformed
    Fortran format descriptor. Admitting it on the version alone turns a broken
    installation into failing chemistry rather than an absent layer.
    """
    monkeypatch.setattr(xtb, "installed_version", lambda: xtb.PINNED_VERSION)

    def dies(*_args, **_kwargs):
        raise xtb.XtbFailure('xtb exited 2: (1x,"("f7.2"%)")')

    monkeypatch.setattr(xtb, "run", dies)
    xtb._produces_a_number.cache_clear()
    try:
        assert xtb.available() is False
    finally:
        xtb._produces_a_number.cache_clear()


def test_the_probe_asks_for_a_real_calculation_and_not_a_cheaper_imitation(
    monkeypatch: pytest.MonkeyPatch,
):
    """A probe that skipped the parse would pass on the build that breaks in it."""
    monkeypatch.setattr(xtb, "installed_version", lambda: xtb.PINNED_VERSION)
    seen: dict = {}

    def record(xyz, **kwargs):
        seen["xyz"] = xyz
        seen["optimise"] = kwargs.get("optimise")
        return object()

    monkeypatch.setattr(xtb, "run", record)
    xtb._produces_a_number.cache_clear()
    try:
        assert xtb.available() is True
    finally:
        xtb._produces_a_number.cache_clear()
    assert seen["optimise"] is True
    assert seen["xyz"].splitlines()[0].strip() == "2"


def test_a_working_installation_is_only_probed_once(monkeypatch: pytest.MonkeyPatch):
    """The answer is a property of the installation, not of each caller."""
    monkeypatch.setattr(xtb, "installed_version", lambda: xtb.PINNED_VERSION)
    calls = []
    monkeypatch.setattr(xtb, "run", lambda *a, **k: calls.append(1))
    xtb._produces_a_number.cache_clear()
    try:
        assert xtb.available() is True
        assert xtb.available() is True
    finally:
        xtb._produces_a_number.cache_clear()
    assert len(calls) == 1


def test_a_missing_binary_is_reported_and_never_guessed(monkeypatch: pytest.MonkeyPatch):
    monkeypatch.setattr(xtb.shutil, "which", lambda _name: None)
    with pytest.raises(xtb.XtbUnavailable, match="not on PATH"):
        xtb.installed_version()
    assert xtb.available() is False


def test_a_missing_binary_makes_the_rule_unknown_and_not_an_estimate(
    monkeypatch: pytest.MonkeyPatch,
):
    monkeypatch.setattr(xtb.shutil, "which", lambda _name: None)
    assessment = assess_molecule("CCO", layers=["L4"])
    assert [v.kind for v in assessment.verdicts] == ["unknown"]
    assert assessment.outcome == "unknown"


def test_a_tool_failure_makes_the_rule_an_error_and_not_an_estimate(
    monkeypatch: pytest.MonkeyPatch,
):
    def explode(*_args, **_kwargs):
        raise xtb.XtbFailure("xtb exceeded the 180.0s budget")

    monkeypatch.setattr("valence.l4_physical.energetics.run", explode)
    assessment = assess_molecule("CCO", layers=["L4"])
    assert [v.kind for v in assessment.verdicts] == ["error"]
    assert assessment.outcome == "error"


# --- the layer does not run unless asked -------------------------------------


def test_l4_is_declared_optional():
    assert "L4" in OPTIONAL_LAYERS


def test_no_l4_rule_runs_unless_the_layer_is_named():
    for subjects in (("reaction",), ("species",), ("reaction", "species", "mixture")):
        assert not any(r.layer == "L4" for r in RULES.selected(subjects=subjects))
    named = RULES.selected(["L4"], subjects=SUBJECTS)
    assert {rule.id for rule in named} == {
        "L4.energetics.reaction_energy",
        "L4.stability.frontier_gap",
    }


def test_naming_an_unknown_layer_is_refused_rather_than_silently_empty():
    with pytest.raises(ValueError, match="Unknown layers"):
        RULES.selected(["L9"], subjects=("species",))


def test_no_l4_rule_may_refute():
    """The layer's founding constraint, asserted rather than trusted."""
    for rule in RULES.by_layer("L4"):
        assert "refutation" not in rule.emits, rule.id


# --- what the scope statements must say --------------------------------------


def test_the_energy_scope_disclaims_what_an_electronic_energy_is_not():
    lowered = ENERGY_SCOPE.lower()
    for phrase in ("not an enthalpy", "not a free", "solvation", "balanced", "zero kelvin"):
        assert phrase in lowered, phrase


def test_the_gap_scope_refuses_to_call_a_gap_a_stability():
    lowered = GAP_SCOPE.lower()
    assert "not a stability" in lowered
    assert "no threshold is encoded" in lowered


def test_the_scopes_name_the_pinned_program_and_the_conformer_settings():
    for scope in (ENERGY_SCOPE, GAP_SCOPE):
        assert xtb.PINNED_VERSION in scope
        assert str(EMBED_SEED) in scope


# --- chemistry the method is not parameterised for ---------------------------


def test_molecular_oxygen_is_declined_rather_than_computed_in_the_wrong_state():
    """Measured: GFN2-xTB orders the O2 spin states backwards. See the module."""
    assert "O=O" in KNOWN_SPIN_MISMATCH
    with pytest.raises(PhysicalScopeError, match="triplet"):
        species_energy("O=O")


def test_an_open_shell_species_is_declined():
    with pytest.raises(PhysicalScopeError, match="unpaired"):
        species_energy("C[CH2]")


def test_a_declined_species_is_unknown_and_carries_no_number():
    assessment = assess_molecule("C[CH2]", layers=["L4"])
    assert [v.kind for v in assessment.verdicts] == ["unknown"]
    assert not assessment.verdicts[0].data


# --- real calculations -------------------------------------------------------


@needs_xtb
def test_conjugation_narrows_the_frontier_gap_monotonically():
    """Independently established: the polyene ultraviolet absorptions red-shift."""
    gaps = [compute_physical(smiles)["homo_lumo_gap_ev"] for smiles in POLYENES]
    assert gaps == sorted(gaps, reverse=True), dict(zip(POLYENES, gaps, strict=True))
    assert gaps[0] - gaps[-1] > 1.0


@needs_xtb
def test_hydrogenating_an_alkene_is_downhill():
    result = reaction_energy("C1CCCCC1", ["C1=CCCCC1", "[H][H]"])
    assert result["status"] == "computed"
    assert result["reaction_energy_kj_per_mol"] < 0
    assert result["direction"] == "downhill"


@needs_xtb
def test_an_unbalanced_step_yields_no_energy():
    result = reaction_energy("CCOC(C)=O", ["CCO", "CC(=O)O"])
    assert result["status"] == "declined"
    assert "reaction_energy_kj_per_mol" not in result
    assert result["balance"]["atom_surplus_at_unit_coefficients"] == {"H": 2, "O": 1}


@needs_xtb
def test_the_same_calculation_twice_gives_the_same_energy():
    """Single-threaded on purpose: a reduction over more threads reorders."""
    first = species_energy("CCO")
    second = species_energy("CCO")
    assert first["energy_hartree"] == second["energy_hartree"]
    assert first["homo_lumo_gap_ev"] == second["homo_lumo_gap_ev"]


@needs_xtb
def test_a_computed_species_records_its_whole_provenance():
    result = species_energy("CCO")
    assert result["calculation"]["version"] == xtb.PINNED_VERSION
    assert result["calculation"]["method"] == "gfn2"
    assert result["calculation"]["threads"] == 1
    assert result["calculation"]["solvation"].startswith("none")
    assert result["geometry"]["seed"] == EMBED_SEED
    assert result["conformers_computed"] == CONFORMERS
    assert result["energy_spread_kj_per_mol"] >= 0


@needs_xtb
def test_the_reported_energy_is_the_lowest_conformer_found():
    """Not the first, and not the worst.

    Checked two ways that do not restate the implementation: a flexible chain
    must show a strictly positive spread below its worst conformer, and the
    reported energy must not be above an independently computed conformer of
    the same molecule.
    """
    placed = conformers("CCCCCCO")
    result = species_energy("CCCCCCO")
    assert result["conformers_computed"] > 1
    assert result["energy_spread_kj_per_mol"] > 0

    one_conformer = xtb.run(
        placed.xyz[0],
        charge=placed.charge,
        unpaired_electrons=placed.unpaired_electrons,
        optimise=True,
    )
    assert result["energy_hartree"] <= one_conformer.total_energy_hartree


@needs_xtb
def test_the_reaction_energy_rule_produces_an_estimate_and_never_a_refutation():
    assessment = assess_reaction("C1CCCCC1", ["C1=CCCCC1", "[H][H]"], layers=["L4"])
    kinds = {v.kind for v in assessment.verdicts}
    assert "refutation" not in kinds
    assert "estimate" in kinds
    assert assessment.outcome != "refuted"
    assert assessment.feasibility == "unresolved"


@needs_xtb
def test_the_public_report_states_its_limitation():
    report = compute_physical("CCO")
    assert report["status"] == "computed"
    lowered = report["limitation"].lower()
    assert "stability" in lowered
    assert "feasibility" in lowered
    assert "not established" in lowered or "established here" in lowered


@needs_xtb
def test_the_public_report_says_so_when_it_has_nothing():
    report = compute_physical("CC(=O)[O-].[Na+]")
    assert report["status"] == "out_of_scope"
    assert "fragment" in report["reason"]
    assert "energy_hartree" not in report


@needs_xtb
def test_a_charged_species_is_computed_in_its_own_charge_state():
    neutral = species_energy("CC(=O)O")
    anion = species_energy("CC(=O)[O-]")
    assert neutral["calculation"]["charge"] == 0
    assert anion["calculation"]["charge"] == -1
    # Removing a proton costs energy; the anion plus nothing is not lower.
    assert anion["energy_hartree"] > neutral["energy_hartree"]
