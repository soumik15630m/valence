# Valence design

## The one question

Given a proposed transformation or route, which encoded chemical knowledge is
*inconsistent* with it, and what could not be decided?

Not "will this work". That needs an experiment. `chemical_feasibility` is
`unresolved` in every assessment, permanently and by construction.

## Scope decisions, 2026-12-09

The owner set the programme: Valence is to be the rulebook of chemistry, and
ChemLab an infrastructure system consuming it whose goal is retrosynthesis.
Four decisions follow, two of which change what this document previously said.
They are recorded here because a later reader would otherwise correct them back.

**1. A score ships beside the verdicts, never inside them.** This document
refuses a single plausibility number, and the hard gate still forbids averaging
verdict kinds into one. The decision does not relax that. What is authorised is
a separate calibrated quantity that

- is not derived from the verdicts, by averaging or otherwise;
- cannot refute, and cannot change `outcome`;
- carries the calibration set it came from and its measured error;
- is absent when no calibration covers the subject, rather than defaulted to a
  midpoint, because a manufactured 0.5 is the invented confidence tier the gate
  exists to prevent.

Not implemented. A score with no calibration behind it is exactly the thing
this engine refuses, so it ships when the calibration does, not before.

Confirmed afterwards by the owner: no aggregation. Whatever number eventually
ships is a measurement of its own, never a summary of the verdicts. The gate
forbidding averaged verdict kinds stands unamended, and this decision adds no
exception to it.

**2. "Can these exist together" is a separate question from "do these react".**
Both are wanted. `assess_reaction` keeps its meaning - precursors and a claimed
product - and mixture assessment gets its own entry point rather than being
folded into it. Conditions are still not supplied to the engine, so a mixture
finding is scoped to what is decidable without them. Implemented; see "Mixtures".

**3. ChemLab proposes, Valence validates, a separate system judges.** Valence
is not in ChemLab's search loop. It does not prune candidates and it does not
rank them. Two rules now being mandatory does not soften this: a measured
false-refutation rate says a refutation is worth acting on, not that Valence
gets to act on it. Judgement - deciding what to do about a refutation - belongs
to a third component that can be argued with separately, and ChemLab's
verification has its own notion of a mandatory check that does not consult this
one.

**4. Finished means all four open items.** A direct molecule entry point,
wider rule and mechanism coverage, a reference set large enough to promote
rules, and the physical layer. The target is a chemistry rulebook that answers
for a molecule, for a proposed reaction and for a mixture.

Implemented since: the molecule entry point and the rule `subject` declaration
that makes it safe, the mixture entry point, the descriptor report, and L4.

Still open: a reference set large enough to promote rules on the quantity the
ceiling was derived from. Two rules were promoted on reported chemistry instead,
which is a weaker claim and is recorded as one.

## Layers

```
 L5  learned judgement   conformal prediction over a named calibration set
 L4  physical            geometry and GFN2-xTB energies; runs only when asked
 L3  mechanism           elementary steps, budgeted mechanism search
 L2  reactivity          groups, isolability, selectivity obligations
 L1  conservation        element sourcing, closure, redox, charge, atom maps
 L0  species             identity, composition, tautomer and resonance ensemble
 ----------------------------------------------------------------------------
 L6  adjudication        the verdict algebra; the only public surface
```

A layer consumes only layers below it. L5 may propose but may never refute
except through the conformal path in L6.

L4, the physical layer, is **not implemented**. See "What is deliberately absent".

## The verdict algebra

Heterogeneous evidence averaged into one plausibility number destroys the
difference between a proof and a guess, so verdicts are typed and never mixed.

| Kind | Force |
| --- | --- |
| `refutation` | Inconsistent with a cited rule under a stated scope |
| `consistency` | Not inconsistent. Never a proof |
| `estimate` | A computed number with declared error |
| `conformal` | A coverage claim about a procedure at a stated alpha |
| `unknown` | No rule applies. Terminal and first class |
| `error` | The check could not run. Never positive evidence |

Combination, in `valence.verdict.adjudicate`:

- any `refutation` decides the outcome, and its derivation is attached;
- accumulated `consistency` never outvotes one refutation, and never becomes
  proof;
- an `error` is not averaged away by support;
- a `conformal` rejection is ignored unless the caller supplies an alpha, is
  recorded separately from deterministic verdicts, cannot reach `refuted`, and
  is reversible by raising alpha;
- `unknown` is never silently converted into anything else.

Every verdict prints its scope. A refutation reading "the listed precursors
cannot supply fluorine" is not a claim of chemical impossibility; an omitted
reagent could supply it, and the scope says so.

## L0: two notions of sameness

`Identity` is exact and citable: no salt stripping, no neutralisation, no
tautomer merging, atom map numbers removed because they are labelling rather
than substance. `Species` is an ensemble of tautomers and resonance
contributors, because mechanistic reasoning needs the reactive state. An enol
attacks; the canonical ketone does not.

Perception settings are pinned and hashed in `CONVENTIONS`: the aromaticity
model, tautomer enumeration bounds and the hydrogen convention each silently
change which rules fire.

Hydrogen is counted in `composition`. A balance equation that drops hydrogen
cannot tell an addition from a substitution.

## L1: what counting can and cannot refute

The original plan was a closed integer balance over the "skeleton" elements,
assuming carbon is never omitted from a reported reaction. **That assumption is
false and the measurement is in the test suite.** Carbon-bearing by-products are
routinely unlisted:

| Reaction | Precursor C | Product C | Why |
| --- | ---: | ---: | --- |
| Boc deprotection | 12 | 7 | sheds isobutylene and carbon dioxide |
| Suzuki coupling | 13 | 13, boron 1 to 0 | sheds the boron residue |

A closed-balance rule refutes both, and both are among the most common classes
in the corpus. Precursor excess is ordinary chemistry.

What survives as sound is narrow:

- `L1.balance.deficit` (**refutation**) - the product contains an enforced
  element that no listed precursor supplies at all. No stoichiometry can source
  an absent element, so this holds without coefficient assumptions.
- `L1.balance.closure` (**estimate**) - whether a closed stoichiometry exists,
  with the per-element surplus. Reported, never held against the claim.
- `L1.redox.electrons` (**estimate**) - net change in summed *carbon* oxidation
  state. Summing over all atoms is useless: the total is identically zero for
  any neutral species.
- `L1.charge.net` (**estimate**) - counter-ions are routinely absent.
- `L1.provenance.atom_map` (**refutation**) - a map that labels every product
  atom, labels none twice, and still leaves a product label absent from the
  precursors contradicts itself.

Enforced elements are everything outside `OMITTABLE`: hydrogen from acid, base
or reductant, oxygen from air, solvent or oxidant, halide from a salt, alkali
and alkaline earth metals from bases and counter-ions.

**The atom map, not arithmetic, is the powerful falsifier in this layer.**
Toluene from benzene alone is impossible, but benzene does supply carbon, so
counting cannot refute it; the atom-map rule can.

### Exact arithmetic

`valence.linalg` decides feasibility exactly over `Fraction`, with a Phase-I
simplex using Bland's rule for guaranteed termination. Floating point cannot
ground a refutation: a rounding error there means telling a chemist their
correct reaction is impossible. There is no mainstream Python package providing
exact rational linear feasibility, which is why this is written rather than
imported. Soundness is property-tested against brute force.

## The molecule entry point

`assess_molecule` asks one question about one species: is any encoded rule
inconsistent with it existing as an isolable compound. It is not `assess_reaction`
with an empty precursor list. Every rule declares a `subject`, `reaction` or
`species`, and only species rules run here.

The declaration is not bookkeeping. Handed a lone molecule, the L1 balance
rules raise on the empty precursor list; the engine records a raised rule as
`error`, so an entry point that ran every rule would report every molecule
submitted to it as an error carrying no finding. Selection by declared subject
is what prevents that, and a seeded-defect run confirms the tests catch it.

`refuted` here means an encoded rule contradicts the species under that rule's
printed scope. Anything else means the encoded rules found nothing, which is
not evidence that the compound is fine: the encoded set is three strain and
antiaromaticity findings.

## Describing a molecule, which is not assessing one

"Give it a molecule and it tells you the properties" is a stated goal, and the
honest version of it is narrower than it sounds. `describe_molecule` returns a
descriptor report, not an `Assessment`, and emits no verdict. A descriptor
cannot be inconsistent with anything, so it has no business in the verdict
algebra; returning a formula and a refutation in one envelope is an invitation
to average them.

What makes the report worth having is not the numbers - any toolkit produces
those - but that each one declares which of three kinds of number it is. The
three get conflated constantly, and every conflation turns a computation into a
claim nobody made.

| Kind | What it is | Example |
| --- | --- | --- |
| `exact` | Fixed by the structure alone. Two correct implementations agree | molecular formula, monoisotopic mass, fragment count |
| `convention` | Exact once a counting rule is fixed, and the rule is a choice | rotatable bonds, hydrogen-bond donors, ring count |
| `proxy` | Exactly computed, standing in for a measurable it is not | Crippen logP, topological polar surface area |

A `proxy` must name what it stands in for; the dataclass refuses to be
constructed otherwise. That constraint is the whole point. Crippen logP for
caffeine is -1.03 and caffeine's measured octanol-water logP is near zero, so a
report that called the field `logp` would be stating something false in its
column heading alone. How far a proxy sits from its measurable for any
particular molecule is not established here, and no error bar is invented to
suggest otherwise: that would be a fabricated confidence, which this project
does not ship anywhere else either.

The toolkit version is part of the result. A `convention` descriptor is only
reproducible against the toolkit whose convention it used, and the deviations
are real rather than hypothetical: this RDKit's topological polar surface area
omits sulfur and phosphorus by default, a documented departure from Ertl's
paper, so it reports 61.82 for caffeine where tools that include them report
58.44. Neither is wrong. Only an unlabelled one would be.

Separate stereocentre counts, rather than one total, because an unassigned
centre is missing information and not absent stereochemistry - the same
distinction identity-v1 turns on. Fragments are counted and never stripped, for
the same reason.

Deliberately absent: anything requiring a conformer, a force field or a
barrier, and anything fitted whose error is not established on a named set.
Stability is the obvious gap. L4 now computes a frontier orbital gap, which is
not a stability either; the physical layer section says what it is and is not.

## Mixtures

`assess_mixture` asks whether listed species are independent of each other.
That is a different question from `assess_reaction`, which is given a claimed
product, so it gets its own entry point and its own rule subject rather than
being folded in. A single component is refused and pointed at
`assess_molecule`.

Two kinds of rule run. Species rules run against each component, because
something that cannot exist as an isolable compound cannot be a component of a
mixture either, and that is the only path by which a mixture is refuted.
Mixture rules then run against the set.

What a mixture rule may conclude is narrow and one-directional on purpose.
`L3.mixture.reactive_pair` reuses the elementary step library rather than
introducing a reagent-versus-group table, which L2 already rejected as
unsound. If an encoded bimolecular step couples two components - with proton
transfer at a heteroatom treated as free, exactly as the mechanism search
treats it, because the encoded steps are written with an anionic nucleophile -
the pair and the step are named.

The verdict is `unknown`. Concentration, solvent, temperature and time are not
supplied, and no barrier is computed, so a pairing is an
open question about the mixture and not a finding that it reacts. The rule's
`emits` excludes `refutation` and a test asserts it, on the same basis as the
mechanism search: a library that is incomplete by construction must not be
allowed to speak in the language of impossibility.

Two limits are printed in the scope rather than left implicit. The absence of
a pairing is not a finding that a mixture is inert, and only pairs of distinct
components are examined, so one component reacting with itself is out of scope.

### A subject is a call convention, and getting it wrong was silent

Adding a third subject broke `assess_reaction` for four commits, and the way it
broke is worth recording because the shape recurs.

A rule's subject fixes how it is called: a reaction or species rule takes a
product and its precursors, a mixture rule takes a list of components.
`assess_reaction` ran every rule in the ruleset, so from the day
`L3.mixture.reactive_pair` was registered it was being handed a product and a
precursor list. The `TypeError` was caught by the engine's rule-crash handler
and recorded as an `error` verdict, and `error` outranks `consistent` in
adjudication. So **every clean reaction came back `error`** - not from a
chemical finding but from a calling mistake, wearing the costume of one.

Three things had to be true for that to stay invisible. The handler that turns a
crash into an `error` verdict is right for a rule that fails on its data and
wrong for the engine calling a rule it cannot call, and it did not distinguish
the two. The rule list looked correct, because the rule really is in the
ruleset. And the tests asserted which rules ran and that bad claims were
refuted, but never that a clean claim reached `consistent`.

The fix puts the decision in one place and makes the mistake loud.
`Ruleset.selected` requires the caller to name the subjects it can call - there
is no default, because the convenient default is the bug - and all three entry
points go through it, which also means `assess_mixture` stopped running the
optional L4 layer it had been billing xTB for by default. `_run` and
`_run_mixture` raise on a subject they cannot call rather than recording it,
because a defect in this file is not evidence about chemistry. And the tests
now assert the outcome of a clean claim at every entry point, which is the
assertion whose absence let this ship.

## L2: structural plausibility, and named open questions

The finding a chemist most wants - "those conditions would destroy that group" -
is not soundly available. The engine is given no conditions, and a flat
reagent-versus-group table is defeated by protecting groups, mild variants and
chemoselectivity. So L2 refutes only about the proposed *species*:

- `L2.structure.isolable` (**refutation**) - Bredt's rule violations, triple
  bonds in rings too small to hold them, fully conjugated four-membered
  carbocycles. Each carries a ring-size guard, because norbornene, cyclopropene,
  cyclooctyne, cyclooctatetraene and cubane are all isolable and must pass.
- `L2.selectivity.obligation` (**unknown**) - a group consumed at fewer sites
  than the substrate offers. Which site reacted is unexplained; that is an open
  question, not a defect.
- `L2.transformation.group_delta` (**estimate**) - what the step consumes and
  installs.
- `L2.transformation.bond_edits` (**observation**) - which bonds a supplied atom
  map says formed, broke or changed order, and where formal charge moved. The
  map names every atom, so the answer is complete where the map is, which is why
  it exists beside `group_delta`. Never a mechanism: the map says which atom
  became which, not how.

`L2.templates` extracts the retro template a mapped reaction encodes and applies
one to a product. Both are chemical operations - the answer depends only on the
SMARTS, never on which model proposed it - so the pinned application settings
live here rather than with any consumer. Nothing in that module refutes: a
template that does not apply is a statement about the template. Choosing which
template to try, binding it to a checkpoint and deciding what a successful
replay establishes are deliberately absent.

Cross-step observations live in `assess_route_compatibility`, which reports
protecting-group installation and removal points and persistent groups. It
asserts nothing about cross-step compatibility, because the conditions that
would decide it are not available.

## L3: mechanism

A budgeted breadth-first search over an elementary step library, so the shortest
explanation is the one returned and exhaustion is reported rather than hidden.
Proton transfer at a heteroatom is treated as free, on the same basis that
hydrogen is omittable in L1.

The library is polar plus one pericyclic step. It expresses O-, N- and
S-alkylation, the Williamson ether synthesis, E2 elimination, amide coupling,
the aldol addition and the Diels-Alder cycloaddition, recovering the textbook
sequence for the amide and the three-step enolate route for the aldol.
Organometallic and radical families are absent, so most cross-coupling
chemistry still returns `unknown`.

The aldol needed two steps that the heteroatom-only library could not express:
a carbon acid deprotonation alpha to a carbonyl, and addition of the resulting
carbanion to a carbonyl. Neither is treated as free, unlike proton transfer at
a heteroatom; a carbon acid is not a heteroatom acid and pretending otherwise
would let the search reach enolates for nothing.

**Failing to find a mechanism is `unknown` and never a refutation.** The library
is incomplete by construction. A system reporting "I could not explain this" as
"this cannot happen" would be a confident liar and nothing else in the stack
would deserve trust afterwards. The rule's `emits` declaration excludes
`refutation`, and a test asserts it.

An elementary step whose products cannot be sanitised is not an elementary step.
The trap is charge: a nucleophile that keeps its negative charge after forming a
bond gives an over-valent atom. Every step is probe-tested for valid products.

## L5: learned judgement

Split conformal prediction, not a confidence number. The claim is about the
procedure: under exchangeability with a named calibration set, a correct
candidate is rejected with probability at most alpha. That is measurable, and
`empirical_rejection_rate` measures it.

Two guards are enforced in code:

- a calibration set recording no measured failures **cannot** license rejection.
  A model that has never seen a failure can only learn what is unusual, which is
  not the same thing. Success-only corpora are for positives;
- an alpha tighter than `1/(n+1)` is refused rather than silently weakened.

Alpha is always the caller's, so a rejection stays reversible, and the route
record keeps what was removed visible.

## What is deliberately absent

**Barriers.** L4 now exists and computes energies, but no barrier: a transition
state needs a saddle-point search, and nothing here does one. "Will this
reaction go" is still unanswered, and a reaction energy is not an answer to it.

**Refutation from a computed geometry.** Still rejected, and this is why L4
refutes nothing. The one thing RDKit can do unaided - 3D embedding - was
measured: it correctly fails on an anti-Bredt bicycloheptene, and it also fails
on [1.1.1]propellane, which is a real synthesised compound. A check that
refutes real chemistry is worse than no check. Embedding failure is therefore
`unknown` in L4, never a finding.

**Reagent and condition reasoning.** No conditions are supplied to the engine.

**A rule that says two species cannot react.** Asked for, scoped and measured
before writing: `docs/reactivity-scope.md`. The precursor-set reading of it
contradicts reported chemistry 21 to 37 times more often than
`MAX_FALSE_REFUTATION` permits, so it cannot refute. The bond-level reading now
exists as `L2.reactivity.polar_pair`, which needs an atom map and is advisory:
it reports a complementary pair as a consistency and reports the absence of one
as an open question. The narrowest candidate for a scoped refutation was
measured, clears the ceiling, and is still not shipped, because a refutation
needs an exhaustive search and an empty perception is not one.

**Mandatory rules.** Two rules are mandatory, promoted on the owner's decision
once they cleared the ceiling on reported reactions. Every other refuting rule
is advisory. The act is recorded in `valence/promotions.py`; what it does and
does not mean is at the end of this section.

Promotion needs a false-refutation rate on a named reference set below
`MAX_FALSE_REFUTATION` (0.004, from ChemLab's measured 2/500 contradiction cost
on expert-plausible proposals). The gate reads a **one-sided Clopper-Pearson
upper bound**, not the observed rate, because those are not the same claim: zero
false refutations in a few hundred samples is perfectly consistent with a rate
well above the ceiling.

Measured on the development partition of ChemLab's 1,000-row expert benchmark
(406 expert-plausible proposals, identity-pinned, final-reference rows
excluded):

| Rule | False refutations | 95% upper bound | Verdict |
| --- | ---: | ---: | --- |
| `L1.balance.deficit` | 0 / 406 | 0.0074 | does not clear |
| `L2.structure.isolable` | 0 / 406 | 0.0074 | does not clear |

Neither clears 0.004, and no amount of further rule work changes that: it takes
`required_clean_sample(0.004)` = **748** consecutive clean plausible samples
before 95% confidence reaches the ceiling. 406 is not enough, and the 94
plausible rows in the frozen final-reference partition would not close the gap
even if spending them were allowed. Promotion waits for a larger labelled
reference set.

This is the whole point of putting the gate in code: on the observed rate alone
both rules would have been promoted on an estimate of zero.

### A second instrument: reported reactions, 2026-12-09

406 can never clear the gate, so the same quantity was measured on a different
and much larger named set: 5,000 reactions reported in patents, taken as every
331st clean row of ChemLab's pinned Lowe library. Documented chemistry is
chemistry a refuting rule must not contradict. The set is weaker evidence than
the expert one - patents carry publication bias and extraction error, so each
refutation has to be read before it is called false - but it is 12 times the
size.

The first run found a real defect. `L2.structure.isolable` refuted **50 of
5,000**, bound 0.0126, and all 25 recorded examples were the same mistake:
`anti_bredt` firing on **fused** rings. Its bridgehead test was "a carbon in two
rings with three ring bonds", which is equally true of a ring-fusion carbon.
Steroid enones were being refuted. Reading the examples also exposed a second
error in the same rule, which no example could have shown: the guard compared
RDKit's *smallest* rings against the ring-size ceiling, so bicyclo[3.3.1]non-1-
ene and bicyclo[4.3.1]dec-1-ene were refuted although both are isolable.

Both are now fixed. A bridged pair must share three or more atoms, which is what
separates a bridge from a fusion (two shared atoms) or a spiro centre (one). The
size that decides is Wiseman's - the largest cycle through the bridgehead, which
for a pair sharing `b` atoms has `r1 + r2 - 2b + 2` atoms - because one ring big
enough to hold the alkene is enough to make it isolable. Polycyclic cages are
excluded by scope rather than by arithmetic: three rings meet at a cage
bridgehead and the two-bridge formula overstates its cycle, so adamantene and
cubene are declared misses. A miss costs less than a false refutation.

| Rule | Refutations | 95% upper bound | Clears 0.004 |
| --- | ---: | ---: | --- |
| `L1.balance.deficit` | 0 / 5,000 | 0.00060 | yes |
| `L2.structure.isolable` | 1 / 5,000 | 0.00095 | yes |

The one remaining refutation is not a false one. The refuted precursor,
`C1=C2CCC(=C1)C2`, is C7H8 on a bicyclo[2.2.1] skeleton with a double bond at
**each** bridgehead - a mis-written norbornadiene, same formula with the bonds
moved onto the bridgeheads. Real norbornadiene, `C1=CC2C=CC1C2`, produces no
finding. The rule is right and the corpus row is wrong. The bound above keeps
counting it anyway, because a measurement that discounts its own inconvenient
rows is not a measurement.

### Promoting the two, and what that is worth

Both rules clear the ceiling on this set, and on 2026-12-10 the owner promoted
them. The recommendation at the time was not to: the two reference sets do not
measure the same quantity - expert-labelled plausibility is what
`MAX_FALSE_REFUTATION` was derived from, and reported-reaction agreement is a
weaker claim - and the expert partition can never license a promotion at 406
rows. The decision was taken anyway, which is the owner's to take. The
disagreement is recorded here rather than resolved by paraphrase.

So the limitation travels with the claim:

> Both promotions rest on 5,000 reactions reported in patents. Neither rests on
> expert-labelled plausibility, which is the quantity the ceiling was derived
> from and which no available set is large enough to measure.

**How it is recorded.** `valence/promotions.py` names the rules and calls
`Ruleset.promote`, which recomputes the Clopper-Pearson bound from the counts on
every import and raises if it does not clear the ceiling. The counts are read
from the shipped run at `valence/evaluation/false-refutation-2026-12-09.json`
rather than transcribed, so there is no second copy of the numbers to drift, and
the bound that run recorded is deliberately ignored and recomputed. The
alternative - `promotion="mandatory"` on the rule declaration with a
hand-written `error_rate` - would let a number nobody measured license a
decisive refutation. Editing a count to something the evidence does not support
does not produce an optimistic rule; it produces a package that will not import.

**What promotion changes.** Every refutation a promoted rule emits now carries
its bound and names its reference set, so a consumer reading a finding has the
measurement in hand rather than in a manifest it may never load. An advisory
rule's refutation carries neither, which is how it stays visibly advisory.

**What it does not change.** Nothing inside this engine. The verdict algebra is
untouched, adjudication never reads the promotion state, a refutation was
already a refutation, and `chemical_feasibility` is still permanently
`unresolved`. Nor does it reach ChemLab's structural verification, which has its
own separate notion of a mandatory check and does not consult this one.
`mandatory` here means only that a consumer *may* treat the refutation as
decisive, on measured grounds, if it chooses to.

## The physical layer

L4 was absent from this project on purpose and is now present, which is a
scope decision the owner made rather than one the code grew into. What the
decision bought, and what it deliberately did not, is worth writing down.

**One external program, pinned, checked at the boundary.** GFN2-xTB through the
`xtb` command line, version 6.7.1 from Debian trixie rather than an upstream
tarball, because a distribution package is pinnable and carries its own
provenance. The version is verified on every run: an energy from a different
xTB is a different measurement. `valence.l4_physical.xtb` is the only module in
the project that starts a process, so timeouts, scratch files and version drift
are one module's problem.

**Nothing in L4 refutes anything, and a test enforces it.** The rejected
alternative is recorded under what is deliberately absent: a refutation from a
computed geometry kills [1.1.1]propellane, a real compound. So L4 emits
`estimate`, `unknown` and `error`, and what it computes sits beside the
verdicts rather than over them. This is also the shape the owner asked for - a
number next to the findings, never able to overrule one.

**It does not run unless asked.** `OPTIONAL_LAYERS` holds L4, and both entry
points select through one method so neither can forget it. Evidence that costs
seconds per species and needs an external binary is requested, not billed.

**An energy means nothing unless the atoms match.** Two total energies may be
subtracted only for the same atoms in the same charge state. The difference
between C2H6O and C2H4O is not a reaction energy, it is the energy of a
hydrogen molecule nobody mentioned. So `balanced_stoichiometry` solves for
integer coefficients over every atom including hydrogen, plus a charge row, and
declines otherwise with the surplus named. This is stricter than L1's closure,
which works over skeleton elements because it is answering a different question.
Retrosynthesis proposals routinely omit by-products, so the honest consequence
is that **most proposed steps have no computable reaction energy**. An energy
printed for an unbalanced equation is not a weak result; it is a wrong one.

**What the numbers are not.** Gas-phase electronic energies at zero kelvin: no
zero-point, thermal or entropic correction and no solvent, so not an enthalpy
and not a free energy. Conformer-set energies: the lowest of four ETKDGv3
conformers at a pinned seed, which is not a global minimum. And no error bar
against experiment, because none is established at this boundary - GFN2-xTB has
published benchmark accuracies and none of them was measured here. The
convergence thresholds the program met are recorded instead, and those are a
precision, not an accuracy. For scale: the balanced combustion of hydrogen
comes out at -706 kJ/mol where the experimental enthalpy is -484.

**A frontier gap is not a stability.** It is reported because it is the one
cheap quantity that tracks kinetic persistence qualitatively within a series of
like compounds. No threshold is encoded and none is implied. The series test in
the suite is the honest use: conjugation narrows the gap monotonically from
ethene to octatetraene, which the polyene spectra established long ago.

**Chemistry this method cannot do is declined, not answered.** Measured at the
boundary rather than assumed: GFN2-xTB places singlet O2 6.9 kJ/mol *below* the
triplet, where experiment has the triplet lower by about 1 eV. It is a
closed-shell single-determinant parameterisation. So molecular oxygen is
excluded by name and open-shell species are excluded by their unpaired-electron
count, both as `unknown`. Disconnected fragments are declined too: the
interaction energy of a pair at whatever separation the embedder chose is an
artefact, not a property of the compound.

**Determinism.** One OpenMP thread, because a reduction over more threads sums
in a different order; a pinned embedding seed, because an unseeded conformer
search returns a different energy every call; and a fresh temporary directory
per run, because xtb writes `xtbrestart` into the working directory and reads
it back, which makes two runs in one directory silently dependent. Repeats are
bit-identical on one machine. Across machines and versions they are not
promised to be, the same caveat the rest of the project carries.

## Boundary and provenance

Only `valence.verdict` carries a compatibility obligation: the envelope with
payload, kind, scope, ruleset digest, provider versions and a content address.
Everything behind it may churn. A consumer pins a ruleset major version and
treats a verdict as an external artifact with recorded provenance, never as an
authority.

Adding a refuting rule is a breaking change: claims that were consistent may
become refuted. Bump the ruleset major version.

Every rule carries an id, a citation, an explicit scope and tests. `audit`
asserts that no registered rule lacks a test showing it fires; a rule that never
fires is dead code and does not ship.

## Validation

False refutation is the failure mode that matters. A rule that is 99% right
still destroys the tool if the 1% kills good chemistry, because a chemist who
sees one wrong rejection stops trusting every rejection.

Each refuting rule is therefore tested against both obligations: it fires on
chemistry that cannot happen, and it stays silent on chemistry that does. The
"must not refute" fixtures are real reactions - esterification, amide coupling,
Suzuki, Buchwald, Boc deprotection, hydrogenolysis, reductions - and real
strained-but-isolable species.

Measured so far, on the development partition only: the two refuting rules that
reach ChemLab fire on 19/408 and 2/408 expert-implausible proposals and on 0/406
expert-plausible ones. They raise the engine's contradiction coverage from
62/408 to 64/408 at no measured cost in false refutation.

Measured on 5,000 reported reactions, the same two rules refute 0 and 1, the
one being a corpus row whose precursor cannot exist. That is what fixing
`anti_bredt` was worth; before it, the same measurement said 50.

Still to do: an expert-labelled reference set large enough to promote anything,
and a likelihood ratio for the rules that do not yet reach ChemLab.
