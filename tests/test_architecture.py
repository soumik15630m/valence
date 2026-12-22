"""The layer rule, enforced instead of documented.

`docs/design.md` states that a layer consumes only layers below it, and that
`valence.verdict` is the one module carrying a compatibility obligation. Both
are structural claims about imports, so they are checked here rather than left
to review. A new module that fits nowhere in the tier map fails this file,
which is the intended way to force the question of where it belongs.
"""

from __future__ import annotations

import ast
import pathlib
import sys

import pytest

#: Found on disk rather than by importing the package. A layering violation is
#: usually a circular import, and importing to diagnose it would turn a clean
#: failure naming the two modules into an opaque collection error.
ROOT = pathlib.Path(__file__).resolve().parent.parent / "valence"

#: Strictly increasing. A module may import from a lower tier and never from an
#: equal or higher one, so the ordering is the architecture.
TIER: dict[str, int] = {
    "verdict": 0,
    "numeric": 0,
    "ruleset": 1,
    "l0_perception": 2,
    "l1_conservation": 3,
    "l2_reactivity": 4,
    "l3_mechanism": 5,
    "l4_physical": 6,
    "l5_learned": 7,
    "promotions": 8,
    "engine": 9,
    "__init__": 10,
}

LAYER_PACKAGES = (
    "numeric",
    "l0_perception",
    "l1_conservation",
    "l2_reactivity",
    "l3_mechanism",
    "l4_physical",
    "l5_learned",
)

#: The whole supported surface. Growing it is a deliberate act, not a drift.
PUBLIC_API = {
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
}


def modules() -> list[pathlib.Path]:
    return sorted(p for p in ROOT.rglob("*.py") if "__pycache__" not in p.parts)


def unit(path: pathlib.Path) -> str:
    """The tier key a module belongs to: its package, or its own stem."""
    relative = path.relative_to(ROOT)
    return relative.parts[0] if len(relative.parts) > 1 else relative.stem


def imported_units(path: pathlib.Path) -> set[str]:
    tree = ast.parse(path.read_text(encoding="utf-8"))
    found: set[str] = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom):
            if node.level:
                raise AssertionError(f"{path} uses a relative import; absolute only")
            module = node.module or ""
            if module == "valence":
                found.update(alias.name for alias in node.names)
            elif module.startswith("valence."):
                found.add(module.split(".")[1])
        elif isinstance(node, ast.Import):
            for alias in node.names:
                if alias.name.startswith("valence."):
                    found.add(alias.name.split(".")[1])
    return found


def test_every_module_has_a_declared_tier():
    unplaced = sorted({unit(p) for p in modules()} - set(TIER))
    assert not unplaced, f"these have no declared tier: {unplaced}"


@pytest.mark.parametrize("path", modules(), ids=lambda p: str(p.relative_to(ROOT)))
def test_a_module_imports_only_from_a_lower_tier(path):
    here = unit(path)
    own = TIER[here]
    for dependency in sorted(imported_units(path)):
        if dependency not in TIER or dependency == here:
            # A layer's own modules may use each other; L0's group perception
            # is built on L0's species. The rule is about consuming other
            # layers, not about cohesion inside one.
            continue
        assert TIER[dependency] < own, (
            f"{path.relative_to(ROOT)} (tier {own}) imports {dependency} "
            f"(tier {TIER[dependency]}); a layer consumes only layers below it"
        )


def test_the_boundary_module_stands_alone():
    """verdict.py is the compatibility obligation, so it depends on nothing."""
    assert imported_units(ROOT / "verdict.py") == set()


def test_the_registry_depends_only_on_the_boundary():
    assert imported_units(ROOT / "ruleset.py") <= {"verdict"}


def test_no_layer_imports_the_orchestrator():
    offenders = [
        str(p.relative_to(ROOT))
        for p in modules()
        if unit(p) in LAYER_PACKAGES and "engine" in imported_units(p)
    ]
    assert not offenders, f"orchestration must not be a dependency of a layer: {offenders}"


def test_every_layer_package_says_what_it_is_for():
    for package in LAYER_PACKAGES:
        init = ROOT / package / "__init__.py"
        assert init.exists(), f"{package} has no __init__.py"
        assert ast.get_docstring(ast.parse(init.read_text(encoding="utf-8"))), (
            f"{package} has no module docstring saying what the layer is for"
        )


def test_the_public_surface_is_exactly_what_is_declared():
    import valence

    assert set(valence.__all__) == PUBLIC_API
    for name in PUBLIC_API:
        assert hasattr(valence, name), f"{name} is exported but absent"


def test_the_package_ships_a_typing_marker():
    """The library is fully typed; without the marker a consumer gets none of it."""
    assert (ROOT / "py.typed").exists()


# --- standing on its own ----------------------------------------------------

#: Everything `valence` may import besides the standard library and itself.
#: Both are declared in pyproject and exercised by this suite, so a third entry
#: here is a new dependency and should be argued for in a review, not noticed
#: later by a consumer whose install broke.
PERMITTED_THIRD_PARTY = frozenset({"rdkit", "rdchiral"})

#: Packages that consume this engine. Naming one in library code would invert
#: the dependency: a consumer may depend on the engine, never the reverse.
CONSUMERS = frozenset({"chemlab"})


def third_party_imports(path: pathlib.Path) -> set[str]:
    tree = ast.parse(path.read_text(encoding="utf-8"))
    found: set[str] = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            found.update(alias.name.split(".")[0] for alias in node.names)
        elif isinstance(node, ast.ImportFrom) and node.module and not node.level:
            found.add(node.module.split(".")[0])
    return {name for name in found if name not in sys.stdlib_module_names}


def test_the_library_imports_nothing_but_its_declared_dependencies():
    """An undeclared import works here and fails in a consumer's clean install."""
    for path in modules():
        extra = third_party_imports(path) - PERMITTED_THIRD_PARTY - {"valence"}
        assert not extra, f"{path.relative_to(ROOT.parent)} imports undeclared {sorted(extra)}"


def test_no_module_imports_a_consumer_of_this_engine():
    """The dependency runs one way. ChemLab consumes Valence; Valence knows nothing of it.

    Naming a consumer in library code would make the engine unusable without it
    and would let a consumer's conventions decide chemistry here, which is the
    arrangement both projects exist to avoid.
    """
    for path in modules():
        named = third_party_imports(path) & CONSUMERS
        assert not named, f"{path.relative_to(ROOT.parent)} imports a consumer: {sorted(named)}"


def test_the_declared_dependencies_are_the_ones_actually_imported():
    """A dependency nobody imports is a dependency nobody is testing."""
    declared = set()
    text = (ROOT.parent / "pyproject.toml").read_text(encoding="utf-8")
    inside = text.split("dependencies = [", 1)[1].split("]", 1)[0]
    for part in inside.split(","):
        name = part.strip().strip('"').strip()
        if name:
            declared.add(name.split(">")[0].split("=")[0].split("[")[0])
    assert declared == set(PERMITTED_THIRD_PARTY), (
        f"pyproject declares {sorted(declared)}, this file permits {sorted(PERMITTED_THIRD_PARTY)}"
    )
    used: set[str] = set()
    for path in modules():
        used |= third_party_imports(path) - {"valence"}
    assert used == declared, f"declared {sorted(declared)} but import {sorted(used)}"


def test_the_readme_documents_exactly_the_published_api():
    """A published surface a reader cannot find is not published.

    The table is the consumer-facing half of `__all__`, so it rots the moment
    an export is added without a row. Checked by name rather than by prose: what
    each name answers is for a human, that it is listed is for this test.
    """
    import re

    import valence

    readme = (ROOT.parent / "README.md").read_text(encoding="utf-8")
    section = readme.split("## The published API", 1)
    assert len(section) == 2, "the README has no published-API section"
    body = section[1].split("\n## ", 1)[0]
    table = [line for line in body.splitlines() if line.startswith("| `")]
    assert table, "the published-API section has no table"
    # Only the first cell names exports; the second is prose about them.
    documented = {
        name for line in table for name in re.findall(r"`([A-Za-z_]\w*)`", line.split("|")[1])
    }
    missing = sorted(set(valence.__all__) - documented)
    stale = sorted(documented - set(valence.__all__))
    assert not missing, f"exported but undocumented: {missing}"
    assert not stale, f"documented but not exported: {stale}"
