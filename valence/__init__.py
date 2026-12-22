"""Valence: a chemistry reasoning engine.

It reports what is inconsistent with a reaction claim and what it cannot
decide. It never reports that a reaction works.

Everything a consumer needs is re-exported here. A consumer that imports a
layer module instead is bound to this package's internal shape, and the layers
move: `__all__` is the contract, and it is enforced by `tests/test_architecture`.
"""

#: The library's own version, and the single place it is written. setuptools
#: reads this attribute, so the distribution and the import can never disagree.
__version__ = "0.2.0"

from valence.engine import (
    assess_mixture,
    assess_molecule,
    assess_reaction,
    assess_route,
    compute_physical,
    describe_molecule,
)
from valence.l0_perception.groups import PROTECTING_GROUPS
from valence.l0_perception.roles import profile as perceive_reactive_sites
from valence.l0_perception.species import (
    CONVENTIONS,
    CONVENTIONS_DIGEST,
    IDENTITY_POLICY,
    IDENTITY_POLICY_DIGEST,
    ChemistryError,
    Identity,
    elements,
    heavy_atoms,
    identity,
    stereo_relation,
    tautomer_relation,
    without_stereo,
)
from valence.l1_conservation.balance import deficit, map_validity
from valence.l2_reactivity.templates import (
    TEMPLATE_SETTINGS,
    TEMPLATE_SETTINGS_DIGEST,
    apply_template,
    extract_template,
)
from valence.l2_reactivity.transformation import assess_route_compatibility, bond_edits
from valence.l4_physical.xtb import PINNED_VERSION as XTB_PINNED_VERSION
from valence.l5_learned.conformal import Calibration
from valence.ruleset import MAX_FALSE_REFUTATION, RULES, RULESET_VERSION
from valence.verdict import BOUNDARY_VERSION, Assessment, Verdict, digest

__all__ = [
    "__version__",
    "BOUNDARY_VERSION",
    "CONVENTIONS",
    "CONVENTIONS_DIGEST",
    "IDENTITY_POLICY",
    "IDENTITY_POLICY_DIGEST",
    "MAX_FALSE_REFUTATION",
    "PROTECTING_GROUPS",
    "RULES",
    "RULESET_VERSION",
    "TEMPLATE_SETTINGS",
    "TEMPLATE_SETTINGS_DIGEST",
    "XTB_PINNED_VERSION",
    "Assessment",
    "Calibration",
    "ChemistryError",
    "Identity",
    "Verdict",
    "apply_template",
    "assess_mixture",
    "assess_molecule",
    "assess_reaction",
    "assess_route",
    "assess_route_compatibility",
    "bond_edits",
    "compute_physical",
    "deficit",
    "describe_molecule",
    "digest",
    "elements",
    "extract_template",
    "heavy_atoms",
    "identity",
    "map_validity",
    "perceive_reactive_sites",
    "stereo_relation",
    "tautomer_relation",
    "without_stereo",
]
