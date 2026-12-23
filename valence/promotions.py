"""The recorded act of promoting a rule to mandatory.

A rule becomes `mandatory` here and nowhere else, and it becomes mandatory by
passing the gate rather than by declaring itself through it. The counts below
are what was measured; `Ruleset.promote` recomputes the Clopper-Pearson bound
from them on every import and raises if it does not clear
`MAX_FALSE_REFUTATION`. So editing a count to something the evidence does not
support does not produce an optimistic rule, it produces a package that will
not import.

That is deliberate. The alternative - `promotion="mandatory"` on the rule
declaration with a hand-written `error_rate` - would let a number nobody
measured license a decisive refutation.

What mandatory means, and does not
----------------------------------

It means: this engine has measured this rule's false-refutation rate on a named
reference set, and the upper bound cleared the ceiling, so a consumer may treat
its refutation as decisive rather than advisory. The measurement travels with
every refutation the rule emits.

It does not change anything inside Valence. The verdict algebra is unchanged, a
refutation is still a refutation, and adjudication does not read the promotion
state. Nor does it reach into ChemLab's structural verification, which has its
own separate notion of a mandatory check and does not consult this one.

The reference set, and its limitation
-------------------------------------

Both rules are promoted on 5,000 reactions reported in patents, not on the
expert-labelled set. This is recorded rather than smoothed over, because the
two are not the same quantity: `MAX_FALSE_REFUTATION` was derived from
ChemLab's contradiction cost on *expert-plausible proposals*, and agreement
with reported chemistry is a different and weaker claim. The expert partition
holds 406 rows and the gate needs 748, so it could never license a promotion
however good the rules became.

Worth keeping in view: this same reported-reaction measurement is what caught
`L2.structure.isolable` refuting steroid enones, at a time when its score on
the expert set was a clean 0 of 406.
"""

from __future__ import annotations

import json
import pathlib

from valence.l1_conservation import balance as _balance  # noqa: F401  (registers L1)
from valence.l2_reactivity import structure as _structure  # noqa: F401  (registers L2)
from valence.ruleset import RULES, Rule, Ruleset

#: The measurement run, shipped with the package. The counts below are read from
#: it rather than transcribed, so there is no second copy of the numbers to
#: drift: editing a count means editing the recorded run, which is the artifact
#: a reader can check and re-measure.
#: Inside the package, not beside it: an installed wheel must be able to decide
#: whether a rule may refute decisively, so this is code's data, not a document.
#: Re-measured four times on 2026-12-23: when `L2.structure.isolable` gained a
#: trans-ring finding, when that finding moved to admission and the rule went
#: back to three, when admission took on the cumulene and metal-geometry
#: refusals, and when the cumulene end test widened past carbon.
#: A bound measured against a different encoded set does not cover
#: this one, even where the counts come out the same, and an admission refusal
#: changes which rows the rules are asked about at all. Every earlier run is
#: kept beside this one: each is the evidence for the promotion as it stood, and
#: an artifact is not deleted because a newer one agrees.
MEASUREMENT_FILE = (
    pathlib.Path(__file__).resolve().parent
    / "evaluation"
    / "false-refutation-2026-12-23-ruleset-0.13.0.json"
)

#: The set both promotions rest on, named precisely enough to repeat.
REFERENCE_SET = (
    "lowe-identity-v1-2026-10-31 reported reactions, every 331st clean row, "
    "first 5000; measured by ChemLab scripts/measure_valence_false_refutation.py "
    "and recorded in valence/evaluation/false-refutation-2026-12-23-ruleset-0.13.0.json"
)

#: The rules this engine claims a measured false-refutation rate for. Naming
#: them here rather than promoting whatever the run happens to contain keeps the
#: claim deliberate: a future run covering ten rules does not promote eight of
#: them by arriving.
#:
#: `L2.structure.isolable`'s single refutation on this set is a corpus row whose
#: precursor cannot exist - a norbornadiene with a double bond drawn onto each
#: bridgehead. It is counted as a false refutation anyway. A measurement that
#: discards its own inconvenient rows is not a measurement, and the bound clears
#: with it included.
MEASURED = ("L1.balance.deficit", "L2.structure.isolable")


def measurements(path: pathlib.Path = MEASUREMENT_FILE) -> dict[str, dict[str, int]]:
    """Read the recorded counts for every rule this engine promotes.

    Only the counts are taken. The bound the run recorded is deliberately
    ignored and recomputed by the gate, so a wrong number in the artifact
    cannot license anything by being written down.
    """
    recorded = json.loads(path.read_text(encoding="ascii"))
    missing = set(MEASURED) - set(recorded["rules"])
    if missing:
        raise ValueError(f"{path.name} records no measurement for {sorted(missing)}")
    return {
        rule_id: {
            "false_refutations": recorded["rules"][rule_id]["refutations"],
            "sample": recorded["rules"][rule_id]["examined"],
        }
        for rule_id in MEASURED
    }


MEASUREMENTS: dict[str, dict[str, int]] = measurements()


def apply(ruleset: Ruleset = RULES) -> tuple[Rule, ...]:
    """Promote every measured rule, or raise if the evidence does not license it."""
    return tuple(
        ruleset.promote(
            rule_id,
            false_refutations=counts["false_refutations"],
            sample=counts["sample"],
            reference_set=REFERENCE_SET,
        )
        for rule_id, counts in MEASUREMENTS.items()
        if ruleset.rule(rule_id).promotion != "mandatory"
    )


PROMOTED = apply()
