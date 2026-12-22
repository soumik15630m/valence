"""Check that the built wheel is a usable library on its own.

Run with the interpreter of an environment that has the wheel installed, from a
working directory outside the checkout. The suite cannot cover this: every test
runs against the source tree, so a module, a data file or a dependency that the
wheel fails to carry still passes there. This asks the only question the suite
cannot - whether what we publish works where the source does not exist.

No import from the project: this is the consumer's side of the boundary.
"""

import importlib.metadata as md
import pathlib
import sys

import valence


def main() -> int:
    here = pathlib.Path(valence.__file__).resolve()
    root = here.parent

    servers = [
        entry
        for entry in sys.path
        if (pathlib.Path(entry or ".") / "valence" / "__init__.py").is_file()
    ]
    if servers != [str(root.parent)]:
        print(f"FAIL: valence is served from {servers}, not the install alone")
        return 1
    print(f"imported from {here}")

    installed = md.version("valence-chem")
    if installed != valence.__version__:
        print(f"FAIL: distribution reports {installed}, the package says {valence.__version__}")
        return 1
    print(f"version agrees: {installed}")

    unresolvable = [name for name in valence.__all__ if not hasattr(valence, name)]
    if unresolvable:
        print(f"FAIL: exported but absent: {unresolvable}")
        return 1
    print(f"public names resolvable: {len(valence.__all__)}")

    # py.typed and the measurement are package data, the two things a wheel
    # silently drops. `valence.promotions` reads the measurement at import, so a
    # wheel without it would have failed above - checked anyway, because a later
    # refactor could make that read lazy and hide the loss.
    for required in (root / "py.typed", root / "evaluation"):
        if not required.exists():
            print(f"FAIL: package data missing: {required.name}")
            return 1
    if not list((root / "evaluation").glob("*.json")):
        print("FAIL: no measurement data in the wheel")
        return 1
    print("package data present")

    # Every entry point, through the package namespace only.
    product, precursors = "CC(=O)OCC", ["CC(=O)O", "CCO"]
    answers = {
        "assess_reaction": len(valence.assess_reaction(product, precursors).verdicts),
        "assess_molecule": len(valence.assess_molecule("c1ccccc1").verdicts),
        "assess_mixture": len(valence.assess_mixture(precursors).verdicts),
        "assess_route": len(valence.assess_route([{"product": product, "precursors": precursors}])),
    }
    if not all(answers.values()):
        print(f"FAIL: an entry point answered with nothing: {answers}")
        return 1
    print(f"entry points answer: {answers}")

    # rdchiral is a declared dependency and only this path needs it, so an
    # install that resolved it wrongly fails here rather than at a consumer.
    mapped = "[CH3:1][C:2](=[O:3])[OH:4].[CH3:5][OH:6]>>[CH3:1][C:2](=[O:3])[O:6][CH3:5]"
    if valence.extract_template(mapped)["status"] != "extracted":
        print("FAIL: template extraction does not work in the installed package")
        return 1
    print("rdchiral path works")

    try:
        valence.identity("not a molecule")
    except valence.ChemistryError:
        print("ChemistryError raises from the package namespace")
    else:
        print("FAIL: an unperceivable input did not raise")
        return 1

    print(f"OK: valence-chem {installed} works as an installed library")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
