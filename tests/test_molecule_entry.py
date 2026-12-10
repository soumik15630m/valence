"""The molecule entry point: one species, no transformation claimed.

The obligation that matters here is negative. `assess_molecule` must run the
rules that reason about a species and must not run the rules that reason about
a transformation, because the latter would be reasoning from precursors that
were never offered. The L1 balance rules raise on an empty precursor list and
the engine records that as `error`, so admitting them would turn every molecule
submitted into an error carrying no finding.
"""

from __future__ import annotations

import pytest

from valence import assess_molecule, assess_reaction
from valence.l0_perception.species import ChemistryError
from valence.ruleset import OPTIONAL_LAYERS, RULES, SUBJECTS, Rule, Ruleset
from valence.verdict import Verdict

# Ordinary, unambiguously real compounds. Nothing encoded may refute these.
ORDINARY = {
    "benzene": "c1ccccc1",
    "aspirin": "CC(=O)Oc1ccccc1C(=O)O",
    "caffeine": "Cn1c(=O)c2c(ncn2C)n(C)c1=O",
    "glucose": "OCC1OC(O)C(O)C(O)C1O",
    "water": "O",
}

# Strained and famously isolable. A rule that refutes one of these is wrong.
STRAINED_BUT_REAL = {
    "cyclooctyne": "C1CCCC#CCC1",
    "norbornene": "C1=CC2CCC1C2",
    "cubane": "C12C3C4C1C5C4C3C25",
    "cyclooctatetraene": "C1=CC=CC=CC=C1",
    "cyclopropene": "C1=CC1",
}

# Not isolable under ordinary preparative conditions, with the finding that
# should name each one.
UNISOLABLE = {
    "bicyclo[2.2.1]hept-1-ene": ("C1=C2CCC1CC2", "anti_bredt"),
    "cycloheptyne": ("C1CCC#CCC1", "strained_ring_alkyne"),
    "cyclobutadiene": ("C1=CC=C1", "antiaromatic_four_ring"),
}

SPECIES_RULE_IDS = frozenset(r.id for r in RULES.by_subject("species"))


def _verdict(rule_id: str, kind: str) -> Verdict:
    return Verdict(
        rule=rule_id,
        layer="L2",
        kind=kind,
        claim="fixture",
        scope="fixture",
        derivation=("fixture",) if kind == "refutation" else (),
    )


def _fixture_rule(rule_id: str, subject: str, kind: str) -> Rule:
    return Rule(
        id=rule_id,
        layer="L2",
        summary="fixture rule",
        scope="fixture scope",
        citation="fixture citation",
        emits=(kind,),
        check=lambda product, precursors, **_: [_verdict(rule_id, kind)],
        subject=subject,
    )


@pytest.mark.parametrize("name", sorted(ORDINARY))
def test_an_ordinary_molecule_is_neither_refuted_nor_an_error(name):
    """An error here would mean a rule ran that had nothing to reason from."""
    assessment = assess_molecule(ORDINARY[name])
    assert not assessment.refutations
    errors = [v for v in assessment.verdicts if v.kind == "error"]
    assert not errors, [v.claim for v in errors]
    assert assessment.outcome in ("consistent", "unknown")


@pytest.mark.parametrize("name", sorted(STRAINED_BUT_REAL))
def test_a_strained_but_isolable_species_is_not_refuted(name):
    assessment = assess_molecule(STRAINED_BUT_REAL[name])
    assert not assessment.refutations, assessment.refutations


@pytest.mark.parametrize("name", sorted(UNISOLABLE))
def test_an_unisolable_species_is_refuted_with_its_derivation(name):
    smiles, finding = UNISOLABLE[name]
    assessment = assess_molecule(smiles)
    assert assessment.outcome == "refuted"
    refutations = assessment.refutations
    assert refutations
    assert any(v.data.get("finding") == finding for v in refutations)
    for verdict in refutations:
        assert verdict.derivation, "a refutation must carry its derivation"
        assert verdict.scope.strip()


def test_no_transformation_rule_reaches_the_molecule_entry_point():
    """The whole point of the subject declaration.

    L1's element sourcing is the rule that would turn every molecule into an
    error, so it is named here rather than left to a set comparison.
    """
    assessment = assess_molecule(ORDINARY["aspirin"])
    fired = {v.rule for v in assessment.verdicts} | {
        v.rule for v in assessment.conformal_rejections
    }
    assert fired <= SPECIES_RULE_IDS
    assert "L1.balance.deficit" not in fired
    assert "L1.balance.deficit" in {r.id for r in RULES.by_subject("reaction")}


def test_a_reaction_rule_in_the_ruleset_is_never_run():
    """Selection is by declared subject, not by rule id or layer."""
    ruleset = Ruleset(version="fixture-ruleset-1")
    ruleset.register(_fixture_rule("L2.fixture.species", "species", "consistency"))
    ruleset.register(_fixture_rule("L2.fixture.reaction", "reaction", "refutation"))

    assessment = assess_molecule(ORDINARY["benzene"], ruleset=ruleset)

    assert {v.rule for v in assessment.verdicts} == {"L2.fixture.species"}
    assert assessment.outcome == "consistent"
    # The same ruleset through the reaction entry point does run both, so the
    # fixture rule is live and the assertion above is about selection.
    reaction = assess_reaction("c1ccccc1", ["c1ccccc1"], ruleset=ruleset)
    assert {v.rule for v in reaction.verdicts} == {
        "L2.fixture.species",
        "L2.fixture.reaction",
    }


def test_coverage_counts_only_the_species_rules():
    assessment = assess_molecule(ORDINARY["benzene"])
    # What runs unasked, which is the species rules minus the optional layers:
    # L4 starts a quantum chemistry program and is not billed by default.
    species_rules = RULES.selected(subjects=("species",))
    assert assessment.coverage.rules_evaluated == len(species_rules)
    assert assessment.coverage.rules_evaluated < len(RULES)
    assert assessment.coverage.layers_run == tuple(sorted({r.layer for r in species_rules}))


def test_feasibility_is_unresolved_for_a_molecule_too():
    assessment = assess_molecule(ORDINARY["caffeine"])
    assert assessment.feasibility == "unresolved"
    assert assessment.payload()["chemical_feasibility"] == "unresolved"


def test_the_subject_records_the_species_and_the_pinned_perception():
    assessment = assess_molecule(ORDINARY["aspirin"])
    subject = assessment.subject
    assert subject["species"]["formula"] == "C9H8O4"
    assert subject["perception"] == "valence-perception-v1"
    assert subject["perception_digest"]
    assert "isolable" in subject["claim"]


def test_an_unperceivable_molecule_raises_rather_than_passing():
    with pytest.raises(ChemistryError):
        assess_molecule("this is not a molecule")


def test_layers_can_be_narrowed_without_admitting_reaction_rules():
    ruleset = Ruleset(version="fixture-ruleset-2")
    ruleset.register(_fixture_rule("L2.fixture.species", "species", "consistency"))
    ruleset.register(_fixture_rule("L2.fixture.reaction", "reaction", "refutation"))

    assessment = assess_molecule(ORDINARY["water"], ruleset=ruleset, layers=["L2"])

    assert {v.rule for v in assessment.verdicts} == {"L2.fixture.species"}
    assert assess_molecule(ORDINARY["water"], ruleset=ruleset, layers=["L1"]).outcome == "unknown"


def test_promotion_preserves_the_declared_subject():
    """A promoted species rule that silently became a reaction rule would
    disappear from the molecule entry point without any test noticing."""
    ruleset = Ruleset(version="fixture-ruleset-3")
    ruleset.register(_fixture_rule("L2.fixture.species", "species", "refutation"))

    promoted = ruleset.promote(
        "L2.fixture.species",
        false_refutations=0,
        sample=1000,
        reference_set="fixture reference set",
    )

    assert promoted.promotion == "mandatory"
    assert promoted.subject == "species"
    assert ruleset.by_subject("species") == (promoted,)


def test_the_manifest_declares_every_rules_subject():
    manifest = RULES.manifest()
    subjects = {entry["id"]: entry["subject"] for entry in manifest["rules"]}
    assert subjects["L2.structure.isolable"] == "species"
    assert subjects["L1.balance.deficit"] == "reaction"
    assert subjects["L3.mixture.reactive_pair"] == "mixture"
    assert set(subjects.values()) <= set(SUBJECTS)


def test_an_unknown_subject_is_refused_at_declaration():
    with pytest.raises(ValueError, match="subject"):
        _fixture_rule("L2.fixture.bad", "molecule", "consistency")
    with pytest.raises(ValueError, match="subject"):
        Ruleset().by_subject("molecule")


def test_an_optional_layer_is_a_species_rule_that_does_not_run_unasked():
    """The gap between the two selections is the optional layers, nothing else."""
    declared = {rule.id for rule in RULES.by_subject("species")}
    default = {rule.id for rule in RULES.selected(subjects=("species",))}
    withheld = declared - default
    assert withheld
    assert {RULES.rule(rule_id).layer for rule_id in withheld} <= set(OPTIONAL_LAYERS)
