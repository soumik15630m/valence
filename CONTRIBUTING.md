# Contributing

The engine's value is that a refutation can be trusted. Everything below
protects that, so a change that weakens one of these is not a tradeoff to be
argued; it is out of scope.

## Running the checks

```
python -m pip install -e ".[dev]"
python -m ruff check . && python -m ruff format --check .
python -m mypy valence
python -m pytest -q
```

CI runs exactly these on 3.11, 3.12 and 3.13.

## What a new rule has to carry

A rule with no test proving it fires is dead code; `audit` asserts this and the
suite fails on it. Every rule needs:

- an id, a layer and a declared `subject`: `reaction`, `species` or `mixture`.
  The subject is the call convention, so getting it wrong is not cosmetic;
- a citation, and a scope statement saying what the finding does **not** claim;
- an `emits` declaration listing the verdict kinds it can produce;
- a test that it fires on chemistry that cannot happen, and a test that it stays
  silent on real chemistry. The second matters more.

A rule ships `advisory`. Promotion to `mandatory` is a separate recorded act
that needs a measured false-refutation rate on a named reference set, read as a
one-sided upper confidence bound rather than the observed rate. Promote by
adding the rule to `valence/promotions.py` with its run under
`valence/evaluation/`, never by declaring `promotion="mandatory"` on the rule:
the gate recomputes the bound at import, so a count the evidence does not
support must fail the import rather than ship a confident rule.

## Things that will be sent back

- A refutation grounded in floating point, or in a search that was not
  exhaustive. Failing to find a solution is `unknown`.
- Averaging verdict kinds into one number, or any invented confidence tier.
- A refuting rule that fires on documented chemistry. It is presumed wrong until
  shown otherwise.
- A layer importing from a layer above it. `tests/test_architecture.py` fails.
- Widening `valence.__all__` without saying why. The public surface is asserted.

## Layout

```
valence/
  verdict.py          the boundary; depends on nothing
  ruleset.py          rule registry and the promotion gate
  engine.py           orchestration
  numeric/            exact arithmetic, no chemistry
  l0_perception/      identity, composition, tautomer and resonance ensemble
  l1_conservation/    element sourcing, closure, redox, charge, atom maps
  l2_reactivity/      isolability, groups, selectivity obligations
  l3_mechanism/       elementary steps and the budgeted search
  l5_learned/         conformal prediction
```

Imports run one way only, down that list. L4, the physical layer, is absent on
purpose; `docs/design.md` records why.

## Running the physical layer's tests

L4 calls an external program. Without it the L4 tests skip, reporting why, and
the rest of the suite is unaffected:

```
pytest -rs
```

To run them, use the pinned image rather than installing xtb on the host:

```
docker build -f docker/xtb.Dockerfile -t valence-xtb:local .
docker run --rm -v "$PWD:/valence" -w /valence -e PYTHONPATH=/valence   valence-xtb:local python -m pytest -q
```

The version in that Dockerfile is the one L4's contract tests were written
against, and `xtb.require()` refuses any other. Changing it changes every
energy the layer has reported, so treat it as a measurement change.
