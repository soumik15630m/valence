"""What each entry point runs, and what it must not.

A rule's subject fixes its call convention: a reaction or species rule is handed
a product and its precursors, a mixture rule a list of components. An entry
point that runs a subject it cannot call does not fail loudly - the engine
catches the TypeError and records it as an `error` verdict, and `error` outranks
`consistent` in adjudication. So the mismatch is invisible in the rule list and
decisive in the outcome: every clean reaction comes back `error`.

That happened. `assess_reaction` ran every rule in the ruleset, and acquired the
defect the day a mixture rule joined it. The tests here are the ones that were
missing: not that the right rules run, but that a clean claim reaches the
outcome a clean claim should reach.
"""

from __future__ import annotations

import pytest

from valence import RULES, assess_mixture, assess_molecule, assess_reaction
from valence.engine import _run, _run_mixture
from valence.ruleset import Rule
from valence.verdict import Verdict

#: Esterification: balanced, sourced, nothing to refute or fail on.
CLEAN_REACTION = ("CCOC(C)=O", ["CCO", "CC(=O)O"])


# --- the outcome of a clean claim -------------------------------------------


def test_a_clean_reaction_is_consistent_and_not_an_error():
    """The regression that started this file. `error` here is a bug, not a finding."""
    assessment = assess_reaction(*CLEAN_REACTION)
    assert [v.rule for v in assessment.verdicts if v.kind == "error"] == []
    assert assessment.outcome == "consistent"


def test_a_clean_molecule_is_consistent_and_not_an_error():
    assessment = assess_molecule("CCO")
    assert [v.rule for v in assessment.verdicts if v.kind == "error"] == []
    assert assessment.outcome == "consistent"


def test_a_clean_mixture_is_not_an_error():
    assessment = assess_mixture(["CCO", "CC(=O)O"])
    assert [v.rule for v in assessment.verdicts if v.kind == "error"] == []
    assert assessment.outcome != "error"


# --- which subjects each entry point runs -----------------------------------


def test_no_mixture_rule_runs_under_a_reaction():
    """A reaction is not a claim that its precursors sit together unchanged."""
    assessment = assess_reaction(*CLEAN_REACTION)
    fired = {v.rule for v in assessment.verdicts}
    mixture_rules = {r.id for r in RULES.ordered() if r.subject == "mixture"}
    assert mixture_rules
    assert fired.isdisjoint(mixture_rules)


def test_species_rules_do_run_under_a_reaction():
    """A product that cannot exist refutes the transformation claiming it."""
    assessment = assess_reaction("C1=C2CCC1CC2", ["C1=CCC1CC2CC2"])
    assert any(v.rule == "L2.structure.isolable" for v in assessment.refutations)


def test_no_reaction_or_mixture_rule_runs_under_a_molecule():
    assessment = assess_molecule("CCO")
    fired = {v.rule for v in assessment.verdicts}
    other = {r.id for r in RULES.ordered() if r.subject != "species"}
    assert fired.isdisjoint(other)


def test_a_mixture_runs_its_components_through_the_species_rules():
    """A thing that cannot exist cannot be a component either."""
    assessment = assess_mixture(["C1=C2CCC1CC2", "CCO"])
    assert any(v.rule == "L2.structure.isolable" for v in assessment.refutations)
    assert assessment.outcome == "refuted"


# --- the optional layer, at every entry point -------------------------------


def test_no_entry_point_runs_an_optional_layer_unasked():
    """`assess_mixture` used to select its own rules and so billed xTB by default."""
    for assessment in (
        assess_reaction(*CLEAN_REACTION),
        assess_molecule("CCO"),
        assess_mixture(["CCO", "CC(=O)O"]),
    ):
        assert "L4" not in assessment.coverage.layers_run
        assert all(v.layer != "L4" for v in assessment.verdicts)


def test_a_mixture_can_still_ask_for_the_optional_layer():
    assessment = assess_mixture(["CCO", "CC(=O)O"], layers=["L4"])
    assert assessment.coverage.layers_run == ("L4",)


# --- the guard that makes the mismatch impossible ---------------------------


def test_selected_will_not_guess_which_subjects_an_entry_point_can_call():
    with pytest.raises(ValueError, match="must name the subjects"):
        RULES.selected()


def test_an_unknown_subject_is_refused_rather_than_silently_empty():
    with pytest.raises(ValueError, match="Unknown rule subjects"):
        RULES.selected(subjects=("reaction", "molecule"))


def test_running_a_mixture_rule_by_the_reaction_convention_raises():
    """Rather than becoming an error verdict that outranks every consistency."""
    mixture_rule = next(r for r in RULES.ordered() if r.subject == "mixture")
    with pytest.raises(ValueError, match="takes a mixture"):
        _run(mixture_rule, "CCO", ["CC(=O)O"], {})


def test_running_a_species_rule_by_the_mixture_convention_raises():
    species_rule = RULES.rule("L2.structure.isolable")
    with pytest.raises(ValueError, match="does not take a mixture"):
        _run_mixture(species_rule, ["CCO", "CC(=O)O"], {})


def _raising_rule(subject: str) -> Rule:
    """A rule whose check really raises.

    Built by hand: the `rule` decorator registers into the shared ruleset, and
    every rule that ships catches its own exceptions and returns an `error`
    verdict itself - so passing one bad input would exercise the rule's handler
    and not the engine's.
    """

    def check(*_: object, **__: object) -> list[Verdict]:
        raise RuntimeError("the rule itself broke")

    return Rule(
        id=f"T.raising.{subject}",
        layer="L0",
        summary="a rule that raises",
        scope="none",
        citation="none",
        emits=("error",),
        check=check,
        subject=subject,
    )


def test_a_rule_that_raises_is_recorded_as_an_error_not_dropped():
    """The guards must not have swallowed the error path they sit next to."""
    verdicts = _run(_raising_rule("species"), "CCO", [], {})
    assert [v.kind for v in verdicts] == ["error"]
    assert "the rule itself broke" in verdicts[0].claim


def test_a_mixture_rule_that_raises_is_recorded_as_an_error_too():
    verdicts = _run_mixture(_raising_rule("mixture"), ["CCO", "CC(=O)O"], {})
    assert [v.kind for v in verdicts] == ["error"]
    assert "the rule itself broke" in verdicts[0].claim
