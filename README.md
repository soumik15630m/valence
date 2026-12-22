# Valence

A chemistry reasoning engine. It reports which encoded chemical knowledge is
*inconsistent* with a proposed reaction or route, and what it could not decide.

It never reports that a reaction works. That requires an experiment, which this
engine does not perform. `chemical_feasibility` is `unresolved` in every
assessment it produces.

```python
from valence import assess_reaction

result = assess_reaction("Fc1ccccc1", ["c1ccccc1"])
result.outcome  # 'refuted'
result.refutations[0].claim  # product contains F, no listed precursor supplies it
result.refutations[0].scope  # what the refutation does and does not assert
result.feasibility  # 'unresolved'
```

A molecule can be asked about on its own, with no transformation claimed:

```python
from valence import assess_molecule

assess_molecule("C1=C2CCC1CC2").outcome  # 'refuted', a bridgehead alkene
assess_molecule("C1CCCC#CCC1").outcome  # not refuted; cyclooctyne is real
```

Only rules that reason about a species run there. `refuted` means an encoded
rule contradicts the species under that rule's scope; anything else means the
encoded rules found nothing, which is not the same as the compound being fine.

And species can be put together, with no transformation claimed:

```python
from valence import assess_mixture

a = assess_mixture(["CO", "CCBr"])
[v.data["step"] for v in a.verdicts if v.data.get("step")]  # ['sn2_at_sp3_carbon']
```

A pairing is an open question, never a finding. No conditions are supplied and
no barrier is computed, so it says the components are not independent under the
encoded step library, not that the mixture reacts. Refutation in a mixture comes
from a component that cannot exist, never from the pairing rule.

And a molecule can simply be described, with no claim assessed at all:

```python
from valence import describe_molecule

report = describe_molecule("Cn1c(=O)c2c(ncn2C)n(C)c1=O")
report["descriptors"]["exact"][0]["value"]  # 'C8H10N4O2'
report["descriptors"]["proxy"][1]["name"]  # 'crippen_logp'
report["descriptors"]["proxy"][1]["proxy_for"]  # 'the measured octanol-water ...'
```

Every descriptor says which kind of number it is. `exact` is fixed by the
structure, so two correct implementations agree on it. `convention` is exact
once a counting rule is chosen, and the rule is somebody's choice. `proxy` is
exactly computed and stands in for a measurable it is not: Crippen logP is the
number the Crippen atom contributions produce, which for caffeine is -1.03
against a measured octanol-water logP near zero.

This is not an `Assessment` and carries no verdict. A descriptor cannot be
inconsistent with anything, so handing it back in the same envelope as a
refutation would only invite someone to average the two.

Physical quantities are computed on request, because they are not free:

```python
from valence import compute_physical

report = compute_physical("CCO")
report["homo_lumo_gap_ev"]  # 12.888
report["calculation"]["version"]  # '6.7.1', the pinned xTB
report["calculation"]["solvation"]  # 'none, gas phase'
```

Reaction energies come through `assess_reaction(..., layers=["L4"])` and only
where the equation balances exactly, atom for atom and charge for charge. Most
proposed steps omit a by-product, so most get `unknown` with the surplus named:
the difference between two different atom sets is not a reaction energy.

No rule in L4 may refute anything, and a test enforces that. What the layer
computes sits beside the verdicts and never over them.

## Installing

Not published to an index. Install it from the repository, pinning the commit
you tested against:

```
pip install "valence-chem @ git+https://github.com/soumik15630m/valence.git@<commit>"
```

`rdkit` and `rdchiral` come with it, and they are the only runtime dependencies.
`tests/test_architecture.py` fails if a third one appears, because an undeclared
import works in this tree and breaks in yours. L4 additionally needs an `xtb`
binary on PATH; without one the layer reports that it is unavailable and
nothing else is affected.

## The published API

`from valence import <name>`. These names are the whole contract, and
`__all__` is enforced against this list by `tests/test_architecture.py`. Reach
past them into a layer module and you are depending on an internal shape that
moves.

| name | answers |
| --- | --- |
| `assess_reaction` | is a proposed transformation inconsistent with an encoded rule? |
| `assess_route` | the same, each step independently |
| `assess_molecule` | can this species exist, with no transformation claimed? |
| `assess_mixture` | are these components independent of one another? |
| `assess_route_compatibility` | cross-step observations a per-step pass cannot make |
| `Assessment`, `Verdict` | the result envelope and one rule's finding |
| `BOUNDARY_VERSION` | the one compatibility obligation a consumer must check |
| `RULES`, `RULESET_VERSION` | the rule registry and its version |
| `MAX_FALSE_REFUTATION` | the measured bound a rule must meet to refute |
| `identity`, `Identity` | the exact citable identity of a species |
| `IDENTITY_POLICY`, `IDENTITY_POLICY_DIGEST` | what identity admits and refuses |
| `CONVENTIONS`, `CONVENTIONS_DIGEST` | the pinned perception settings |
| `ChemistryError` | raised for an input that cannot be perceived |
| `elements`, `heavy_atoms` | which elements a species has, and how many atoms |
| `without_stereo` | the same connectivity with stereo dropped, never a key |
| `stereo_relation`, `tautomer_relation` | how two identities relate |
| `deficit` | element-isotope pairs the product needs and nothing supplies |
| `map_validity`, `bond_edits` | whether an atom map is self-consistent, and what it says |
| `extract_template`, `apply_template` | the retro template a mapped reaction encodes, and its replay |
| `TEMPLATE_SETTINGS`, `TEMPLATE_SETTINGS_DIGEST` | the pinned application settings |
| `perceive_reactive_sites` | a reportable perception record for one species |
| `describe_molecule` | computed descriptors, each labelled by kind |
| `compute_physical`, `XTB_PINNED_VERSION` | L4 energies and the pinned program version |
| `Calibration` | conformal scores from held-out labelled examples |
| `PROTECTING_GROUPS` | the encoded group patterns |
| `digest` | the content address a consumer must key evidence by |
| `__version__` | this library's version |

## Why verdict kinds, not scores

Averaging heterogeneous evidence into one plausibility number destroys the
difference between a proof and a guess. Verdicts are typed instead, and the
types are never mixed:

| Kind | Force |
| --- | --- |
| `refutation` | Inconsistent with a cited rule under a stated scope |
| `consistency` | Not inconsistent. Never a proof |
| `estimate` | A computed number with declared error |
| `conformal` | A coverage claim about a procedure at a stated alpha |
| `unknown` | No rule applies. Terminal and first class |

A refutation is never outvoted by accumulated consistency. Learned judgement
never reaches `refuted` on its own, acts only at a caller-supplied alpha, and is
always reported separately so that what it removed stays visible.

## Scope is part of every finding

A refutation reading "the listed precursors cannot supply fluorine" is not a
claim of chemical impossibility: an omitted reagent could supply it. That
limitation is printed with the verdict, not buried in documentation.

## Layout

The directories are the layers, and imports run one way only, down this list.
`tests/test_architecture.py` fails the build if they do not.

```
valence/
  verdict.py          the boundary; the only compatibility obligation
  ruleset.py          rule registry and the promotion gate
  promotions.py       the recorded promotions, applied through the gate
  engine.py           orchestration
  numeric/            exact arithmetic, no chemistry in it
  evaluation/         the measurement runs promotions.py reads
  l0_perception/      identity, composition, tautomer and resonance ensemble
  l1_conservation/    element sourcing, closure, redox, charge, atom maps
  l2_reactivity/      isolability, groups, selectivity obligations
  l3_mechanism/       elementary steps and the budgeted search
  l4_physical/        GFN2-xTB energies and frontier gaps, off by default
  l5_learned/         conformal prediction
```

L4 is optional and does not run unless a caller names it: it starts an external
quantum chemistry program, and nothing in it can refute anything.

## Status

Implemented and tested: L0 perception, species and descriptors, L1
conservation, L2 isolability and selectivity, L3 mechanism search and the
mixture entry point, L4 physical estimates, L5 conformal prediction, the verdict
algebra, the rule registry and its promotion gate.

A refuting rule is `advisory` until it has been measured on a named reference
set and shown not to raise the false-refutation rate. The gate reads a one-sided
upper confidence bound rather than the observed rate, so a clean run on a small
sample is not mistaken for a guarantee: 748 clean samples are needed to clear
the 0.004 ceiling.

Two rules are now `mandatory`. On 5,000 reactions reported in patents,
`L1.balance.deficit` refutes 0 and `L2.structure.isolable` refutes 1, bounding
their rates at 0.00060 and 0.00095. The run is shipped at
`valence/evaluation/false-refutation-2026-12-09.json` and `valence.promotions`
reads its counts at import, recomputing the bound rather than trusting the one
recorded there; a count the evidence does not support fails the import. Each
refutation those rules emit carries the bound and names the set.

Two limits on that, stated rather than smoothed over. The reference set is
reported chemistry, not the 406 expert-plausible proposals the ceiling was
derived from, and agreement with reported reactions is a weaker claim than
leaving good proposals alone; the expert partition is too small to license a
promotion at all. And `mandatory` means a consumer *may* treat the refutation as
decisive. It changes nothing inside this engine, where a refutation was already
a refutation, and nothing downstream unless a consumer chooses to read it.

That same measurement is what found the worst defect this engine has shipped:
the anti-Bredt rule was refuting steroid enones. `docs/design.md` records it.

## License

Apache-2.0.
