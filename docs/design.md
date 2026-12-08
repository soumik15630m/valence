# Valence design

## The one question

Given a proposed transformation or route, which encoded chemical knowledge is
*inconsistent* with it, and what could not be decided?

Not "will this work". That needs an experiment. `chemical_feasibility` is
`unresolved` in every assessment, permanently and by construction.

## Layers

```
 L5  learned judgement   conformal prediction over a named calibration set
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

Cross-step observations live in `assess_route_compatibility`, which reports
protecting-group installation and removal points and persistent groups. It
asserts nothing about cross-step compatibility, because the conditions that
would decide it are not available.

## L3: mechanism

A budgeted breadth-first search over an elementary step library, so the shortest
explanation is the one returned and exhaustion is reported rather than hidden.
Proton transfer at a heteroatom is treated as free, on the same basis that
hydrogen is omittable in L1.

Only polar steps are encoded. The library expresses O-, N- and S-alkylation, the
Williamson ether synthesis, E2 elimination and amide coupling, recovering the
textbook three-step sequence for the last of these. Organometallic, radical and
pericyclic families are absent, so most cross-coupling chemistry returns
`unknown`.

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

**L4, the physical layer.** Barriers need semiempirical or higher theory; xTB is
not a dependency here. Force-field energies are not comparable across different
bonding, so they cannot give reaction thermodynamics. The one thing RDKit can do
unaided - 3D embedding - was measured and rejected: it correctly fails on an
anti-Bredt bicycloheptene, but it also fails on [1.1.1]propellane, which is a
real synthesised compound. A check that refutes real chemistry is worse than no
check, so nothing ships here.

**Reagent and condition reasoning.** No conditions are supplied to the engine.

**Mandatory rules.** Every refuting rule is `advisory`, and after a measurement
on real data it still is.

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
| `L1.balance.deficit` | 0 / 406 | 0.0074 | stays advisory |
| `L2.structure.isolable` | 0 / 406 | 0.0074 | stays advisory |

Neither clears 0.004, and no amount of further rule work changes that: it takes
`required_clean_sample(0.004)` = **748** consecutive clean plausible samples
before 95% confidence reaches the ceiling. 406 is not enough, and the 94
plausible rows in the frozen final-reference partition would not close the gap
even if spending them were allowed. Promotion waits for a larger labelled
reference set.

This is the whole point of putting the gate in code: on the observed rate alone
both rules would have been promoted on an estimate of zero.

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

Still to do: a reference set large enough to promote anything, and a likelihood
ratio for the rules that do not yet reach ChemLab.
