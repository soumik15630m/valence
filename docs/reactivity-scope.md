# Scope: a rule that can say "these two cannot react"

Scoping document, written before any of it was built. It exists because the rule
that was asked for, taken literally, was measured first and does not do what the
request wanted, and that is worth knowing before writing it rather than after.

Status, 2026-12-16: stages 1 and 2 are built and stage 3 is measured and not
shipped. What landed, and what the measurement said, is at the end under "What
was built". The analysis below is left as it was written.

## Where the request came from

A chemist read five routes this stack published and rejected most of them. On
one he gave the reason in full:

> just because they exist, it cannot react - there needs to be a chemical
> molecule that can be attacked (Electrophile) and another molecule that can
> attack (Nucleophile)

ChemLab's own measurement of the same archive agrees that something is missing.
Atom conservation refutes 4 of 113 published steps, 3.5%; the chemist rejects a
far larger share, and his reasons are about reactivity, not counting. At
`valence-ruleset-0.8.0` the reaction subject has twelve rules of which exactly
one, `L1.balance.deficit`, can refute, and that one rule is the 3.5%.

## What is already here

The pairing question is already asked, and already answered as an open question
on purpose.

`L3.mixture.reactive_pair` sweeps component pairs for a coupling by an encoded
bimolecular step. It emits `("unknown", "error")`, a test asserts that
`refutation` is not in its `emits`, and its scope statement says why: no
conditions are supplied, no barrier is computed, and the step library is
incomplete, so "no pairing found" is not a finding that the mixture is inert.
That module is a mixture rule. The chemist's objection is about a reaction - a
named product from named precursors - and the reaction subject has no
equivalent.

What the engine does not have is a notion of chemical role at all:

- `l0_perception/groups.py` perceives 41 functional groups with parentage. No
  group carries a role. Nothing in the engine knows which end of a bond is
  attacked and which end attacks.
- `l3_mechanism/search.py` encodes 13 elementary steps, 5 of them bimolecular:
  12 polar and 1 pericyclic. Organometallic and radical families are absent by
  declaration, in the rule's own scope statement.
- `L2.transformation.group_delta` and `L2.selectivity.obligation` do
  group-level bookkeeping and emit `estimate` / `unknown`. Neither refutes, and
  the module docstring gives the reason: a flat reagent-versus-group table is
  not sound when the engine is given no conditions.

So the missing piece is a role model, which does not exist. The rule on top of
it is one function, once roles exist.

## The literal rule, measured before writing it

A throwaway probe (`var/probe_complementarity.py` in ChemLab, with its recorded
runs) implements the request as written: a step is flagged when it has two or
more precursors and no assignment exists in which one molecule carries an
electrophilic site and a *different* molecule carries a nucleophilic one. Two
role tables were measured, because the whole design tension lies between them -
a strict table flags often and risks flagging real chemistry, a permissive one
is safe and may flag nothing worth catching.

| Set | Steps | Bimolecular | Strict flags | Permissive flags |
| --- | ---: | ---: | ---: | ---: |
| Lowe reported reactions, every 331st clean row, first 5,000 | 5,000 | 4,643 | 678 (14.6%) | 357 (7.7%) |
| This stack's published routes, `route_limit` 25, five supplied targets | 603 | 419 | 81 (19.3%) | 68 (16.2%) |
| The chemist's archive, 11 targets | 113 | 108 | 5 (4.6%) | 0 (0.0%) |

Four readings, worth having before any code rather than after:

**As a refutation it is dead on arrival.** 678 of 4,643 reported bimolecular
reactions carry no complementary pair under the strict table and 357 under the
permissive one. Put through `false_refutation_bound`, the numbers the promotion
gate would actually read are **0.14827** and **0.08363** against a ceiling of
0.004 - 37.1 and 20.9 times over. This is not a sample-size problem that a
larger reference set fixes. The rule contradicts reported chemistry far more
often than the engine permits a mandatory rule to, so `refutation` cannot enter
its `emits` on anything like this basis.

Reading the unpaired rows says why, and the reasons split cleanly in two. Half
are holes in the role table - thionyl chloride, phosphorus pentachloride,
isothiocyanate, and, least defensibly, **ammonia**, which a nucleophile pattern
written as `[NX3;H0,H1,H2]` excludes for having three hydrogens. The other half
cannot be fixed by any table: `[H][H]` hydrogenating a Cbz group with the
catalyst absent from the row, bare `Br`, `Cl`, `S` and `N` standing in for the
acid or base a patent did not bother to write down. The attacking species is
not unrecognised, it is not there.

**On the set the chemist rejected, the permissive table flags nothing.** Every
one of the 108 bimolecular steps in the archive offers a complementary pair. A
rule built on the chemist's literal words would have agreed with every route he
called wrong. The strict table flags 5, and 2 of those 5 - toluene plus
malononitrile, tetrahydrofuran plus malononitrile, both to
isopropylidenemalononitrile - are the steps `L1.balance.deficit` and the
unexplained-loss reading already refute. The check caught nothing conservation
does not already catch.

**The flags on this stack's own routes are mostly the table's fault.** 78 of the
81 strict flags fall on two of the five targets. Reading them, the recurring
cases are real named reactions the role table does not recognise:

| Flagged step | What it is | What the table missed |
| --- | --- | --- |
| `CC[O+](CC)CC` + lactam | Meerwein alkylation | oxonium as an electrophile |
| `O=P(Cl)(Cl)Cl` + lactam | amide chlorination | carbonyl oxygen as a nucleophile |
| `O=S(Cl)Cl` + carboxylic acid | acid chloride formation | thionyl halide as an electrophile |
| `COP(=O)(OC)OC` + phenol | phosphorylation | phosphate ester as an electrophile |
| `CCOC(OCC)(OCC)OCC` + cyanoacetate | orthoester condensation | orthoester carbon as an electrophile |

Five flags, five distinct holes, found by hand in one sitting. The permissive
table closes some of them and drops the count only from 81 to 68, which is the
shape of the problem: the residue is not one missing pattern but a long tail.

**A census of the pot cannot answer the question anyway.** Even with a perfect
role table, "this precursor set contains an electrophile and a nucleophile"
licenses nothing about the step that was claimed. It is satisfied by any pair of
sites anywhere in the two molecules, whether or not they are the sites the bond
was drawn between. That is the flaw the archive exposes from the other
direction: 108 of 108 pass, including the ones that are chemically absurd.

### The one positive result

Per target, the strict table's flag rate orders the five supplied inputs close
to the way the chemist did, which no other instrument here has managed:

| Target | Bimolecular steps | Strict flags | Permissive flags | What the chemist said |
| --- | ---: | ---: | ---: | --- |
| input 1 | 45 | 0 (0%) | 0 | "all are correct" |
| input 2 | 68 | 37 (54%) | 27 | the electrophile/nucleophile objection, in full |
| input 3 | 163 | 41 (25%) | 41 | the input structure is wrong - a different complaint |
| input 4 | 39 | 2 (5%) | 0 | complex; only two starting materials - a different complaint |
| input 5 | 104 | 1 (1%) | 0 | "looks better and logical" |

The target he passed scores zero, the target he liked scores one step in a
hundred, and the target he gave this exact reason for scores more than half its
steps. The two middle rows are complaints about something else. Five targets is
not a measurement and the step-level flags inside input 2 are still mostly the
table's gaps, but it is the only expert ordering available and the crude
instrument reproduces it.

It cannot be shipped as a per-target rate. That is an aggregation, and
aggregation into a plausibility score is excluded permanently by a standing
decision, not by this document. What a rule may do is emit one named open
question per step and let a reader count them.

## What the objection actually requires

"A molecule that can be attacked and another that can attack" is not a census of
the pot. It is a statement about the bond the step forms. The pot-level reading
is L3's, is already answered `unknown`, and should stay that way.

The sharp form is per bond: this step forms bond A-B, A came from precursor P
and B from precursor Q, and the question is whether A is an electrophilic site
and B a nucleophilic one under some assignment. That needs the atom map.
Valence already takes one: `L1.provenance.atom_map` reads a `mapped_reaction`
keyword and returns `unknown` when none is supplied, which is the convention to
follow. ChemLab can supply maps and its mapper fails on real inputs; the house
rules require that failure stay visible and be excluded from mapping-dependent
evidence, never converted to a pass.

## The deliverable, in three stages

**Stage 1 - role perception at L0.** A new `valence/l0_perception/roles.py`,
built like `groups.py`: named sites, each with a SMARTS, a parent where one
applies, a citation, and the atom indices it matches. It declares no rule and
emits no verdict; perception is not assessment. Its own measurement is coverage
on the 5,000-row corpus, and the metric is the residue: every bimolecular row
either pairs, or falls into a named unpaired family with a count beside it
(organometallic, radical, pericyclic, redox, reagent-omitted). "The residue is
small" is not the target. "The residue is accounted for" is. This stage is the
work; the two below are short once it lands.

**Stage 2 - an advisory rule at L2.** `L2.reactivity.polar_pair`, reaction
subject, emitting `("consistency", "unknown")` and nothing else. Given a map, it
names the bond formed and says whether the two atoms joined carry complementary
perceived roles. Without a map, or with a map the mapper could not produce, it
returns `unknown` with the reason. It never refutes, for the reason
`L3.mixture.reactive_pair` never refutes, which has not changed.

**Stage 3 - refutation, which this scope recommends against.** For the rule to
refute at all, `refutation` must enter its `emits`, and `MAX_FALSE_REFUTATION`
then applies. The measurement above is that gate's own instrument applied to
this rule in advance, and it fails it by 21 to 37 times. The expert set, at 406
rows against the 748 the gate needs, cannot license a promotion whatever the
rule does.

So the honest position is not "promotion waits for a larger reference set". It
is that complementarity is not a refuting property. If a refutation is ever
wanted here it has to be scoped to one family where the absence of a pair is
genuinely informative - a named subset, measured on its own, with the rest of
chemistry explicitly outside the claim - and not asserted for reactivity at
large.

## Non-goals, stated so they are not quietly acquired

- No search pruning and no ranking. Valence stays outside ChemLab's search loop.
- No aggregation of this into a plausibility score. Permanently.
- No condition or reagent model. design.md's "Reagent and condition reasoning"
  stays absent; this reasons about the represented species only.
- No feasibility probability and no chemical confidence tier.
- Nothing here reaches ChemLab's structural verification or its own set of
  mandatory checks.
- Not a replacement for atom conservation. It was measured against the one set
  with an expert opinion attached and caught nothing conservation does not.

## Where a false refutation would come from

Named now, because each is a family the role table cannot see and each is
ordinary chemistry:

- pericyclic reactions, where neither partner is polarised and the library holds
  one step;
- radical and single-electron transfer, absent by declaration;
- organometallic oxidative addition and transmetalation - the Suzuki, Buchwald
  and Heck bulk of the corpus - where the electrophile is a metal complex that
  is not a listed precursor;
- catalytic hydrogenation and hydride reduction, where the attacking species is
  a catalyst surface or a borohydride that the row omits;
- oxidation, photochemistry, enzymatic steps;
- concerted multicomponent reactions;
- rows that omit the base, the acid or the catalyst, which is most of them.

The precedent is on the record and is the reason this scope was measured rather
than assumed: `L2.structure.isolable` shipped refuting 50 of 5,000 reported
reactions, all the same mistake, and it took reading the examples to see it.
A check that refutes real chemistry is worse than no check, and a miss costs
less than a false refutation.

## Fixtures the work must ship with

Corruptions alone would let a rule that flags everything pass. Both directions,
named:

- must not flag: the five real reactions in the table above, plus thionyl
  chloride, phosphorus pentachloride, an isothiocyanate and ammonia, which are
  the probe's own misses; one pericyclic row, one Suzuki coupling, one catalytic
  hydrogenation;
- must flag: the two malononitrile steps, which is the floor - a reactivity rule
  that disagrees with conservation where conservation is certain is wrong;
- must return `unknown`: a step with no map supplied, and a step whose map the
  mapper failed to produce;
- must not change: the mixture entry point's verdicts, which this does not
  touch.

## What this costs, and the recommendation

Stage 1 is a corpus-scale loop plus a role table large enough that its residue
is explainable, and the probe says the table is the long pole: five gaps found
by hand in one sitting on this stack's own routes, four more in the corpus
residue. Stage 2 is short once stage 1 lands.

Build stages 1 and 2, ship the rule advisory, and do not attempt stage 3. The
part worth having either way is stage 1's residue census - a named, counted list
of the reaction families this engine cannot see. That is a statement about this
engine's coverage, it needs no promotion gate to be true, and it is useful
whether or not a rule is ever built on top of it.

One thing this scope does not settle. The chemist's objection, in the sharp
bond-level form, may well be right and this document does not show otherwise; it
shows only that the molecule-level reading of it is both unsafe and empty. Stage
2 is what would actually test the claim, and until it exists the correct answer
to "can these two react" remains the one `L3.mixture.reactive_pair` already
gives: unknown.

## What was built, 2026-12-16

Stages 1 and 2, as scoped. Stage 3 was measured and is not shipped.

**Stage 1.** `valence/l0_perception/roles.py`: 75 sites, 41 that can be attacked
and 34 that can attack, each with a citation, a parent where one applies, and
its reactive centre as the first atom of its pattern. It declares no rule and
emits no verdict, and `perceive_reactive_sites` is on the public surface. The
ten sites the earlier probe missed are regression fixtures; so are four more the
coverage census turned up, which were the interesting ones because nothing found
them by reading - a trialkyl phosphite is a P-nucleophile with three oxygens
where the phosphine pattern wanted three carbons, RDKit writes isatoic
anhydride's carbonyl aromatic so the aliphatic pattern missed it, a sulfonamide
nitrogen attacks, and an enol ether is attacked at the carbon bearing its
oxygen.

One gap is recorded rather than closed. An aryl ether leaves under SNAr when the
ring is activated, and ring activation is not assessed, so perceiving it would
pair anisole with anything. A miss costs less than a false pairing, and there is
a test asserting the miss.

**Stage 2.** `L2.reactivity.polar_pair`, reaction subject, advisory, emitting
`consistency` and `unknown`. It reads the atom map, takes the bonds the product
has between atoms that came from two different precursors, and asks whether
those two atoms carry complementary roles. It returns `unknown` with a reason
when no map is supplied, when the map is incomplete, when the map describes a
different product, and when the bond joins atoms it cannot explain. Butadiene
and ethene is a fixture: two bonds form, the table perceives no electrophile in
either partner, and both answers are `unknown`.

**Stage 3, measured and not shipped.** The narrowest candidate a scoped
refutation could rest on is `no_perceived_reactivity`: no component carries any
site of either role. On the 5,000-row reference set it would have fired on none
of the bimolecular rows, which clears `MAX_FALSE_REFUTATION`. It is still not
shipped as a refutation, and the reason is not caution but the soundness
contract: a refutation requires an exhaustive or exact search, and an empty
perception is an incomplete table failing to find a site. Clearing a statistical
ceiling does not convert a heuristic absence into a proof. The predicate exists,
carries that reasoning in its docstring, and is measured on every census run, so
promoting it later is a decision someone can take on evidence rather than on
feel. The recommendation remains not to.

The ruleset moves to 0.9.0. No rule became refuting, so no stored verdict can
flip to `refuted`.

## trans-Cycloalkenes: refused at admission, not refuted

This was first built as a fourth finding in `L2.structure.isolable` and then
moved, because the finding and the fix were the same check in the wrong place.

The fact it rests on: RDKit discards a ring double bond's configuration below an
eight-membered ring. `C1C/C=C/CCC1` and `C1C/C=C\CCC1` both become
`C1=CCCCCC1`, so trans- and cis-cycloheptene arrive as one molecule with one
identity, and `specified_stereo` reads false for an input that stated it. That
is precisely the range where trans is not isolable, so what canonicalisation
produces is not a different spelling of the proposed species - it is a different
substance, and an isolable one in place of one that is not.

As an L2 finding that could not be fixed. A rule reads a species the engine has
already admitted, and admission is where the configuration was lost: anything
that canonicalised first - which `reaction_input` in ChemLab does, through
`stable_identity` - handed the rule a molecule with nothing left to find. The
finding only fired for a caller passing raw SMILES to `assess_molecule`.

So `_mol`, the one admission gate, now refuses it, with reason
`unrepresentable_stereo`. There is no canonical form to give, and inventing one
means answering about a substance nobody proposed. Every entry point that needs
an identity inherits the refusal, and `IDENTITY_POLICY["refuses"]` names it.

What is not refused is the other half, and the asymmetry is the whole design. A
ring of seven atoms or fewer admits only the cis geometry, so dropping a cis
marker says the same thing a different way and loses nothing; refusing both
would reject the ordinary spelling of ordinary compounds. Only trans is refused,
and only where the ring cannot hold one. Above the threshold the toolkit keeps
the configuration and there is nothing to refuse.

The identity policy version does not move. `preserve` has always said stereo is
preserved; canonicalising a trans ring bond away broke that promise, and
refusing is how the stated contract is kept rather than a new contract. Every
input still admitted canonicalises to exactly the string it did before, so no
stored key is stale - the admitted set narrows to what `valence-identity-v1`
always claimed it was. The policy digest does move, which is the signal a
consumer binds to.

The ruleset moves to 0.11.0, and `L2.structure.isolable` is back to three
encoded findings. Admission runs on every species the engine sees, so the check
is guarded by a string scan for the two characters that can state a
configuration: 0.5 microseconds against identity's 876, and the parse behind it
only runs for the few percent of inputs that carry a marker.

## What else admission cannot represent, 2026-12-23

The trans-ring case was found by argument. These two were found by probing for
more of the same shape: pairs of SMILES that denote different substances, fed
through `identity` to see which pairs come back as one key, and single molecules
renumbered to see whether the key depends on the spelling. Both are recorded in
the engine's own vocabulary now, and both are refused, but they fail in
different ways and the distinction is worth keeping.

### Cumulene configuration: dropped, like a small ring

A cumulated run of double bonds loses its configuration at every length and from
every spelling. `C/C=C=C/CCO` and `C/C=C=C\CCO` both become `CC=C=CCCO`;
`FC(Cl)=[C@]=C(Cl)F` and its `@@` partner both become `FC(Cl)=C=C(F)Cl`; the
explicit `@AL1`/`@AL2` allene class goes the same way, and
`Chem.SetUseLegacyStereoPerception(False)` changes none of it. An even number of
double bonds twists the ends out of plane, so the configuration is axial and the
two readings are enantiomers; an odd number leaves them coplanar, so it is
cis/trans and they are diastereomers. Either way they are separate isolable
substances, which is the difference from a small ring: there is no strain
argument that excludes one reading, so a stated configuration is always refused
rather than only below a threshold.

It was worse than the ring case in one respect. `FindPotentialStereo` reports no
centre on a cumulene at all, so `specified_stereo` and `unspecified_stereo` both
read false and the engine positively asserted that an allene has no
stereochemistry. Refusing the stated spelling alone would have left that
standing, so `identity` now reports an unstated stereogenic cumulene as
unspecified. Stated is refused, unstated is admitted and flagged; nothing claims
there is nothing there.

Deciding which runs are stereogenic uses canonical rank, not element symbol: an
allene between a methyl and an ethyl is chiral and both ends are carbon.
Isocyanates, isothiocyanates, ketene, carbon dioxide and tetramethylallene are
all cumulated and none of them has a configuration to lose, so all are admitted -
the corpus holds 128,955 rows containing a cumulated run or a charged
double-bonded nitrogen and only 70 of them are stereogenic, and refusing the
class wholesale would have been a refusal of isocyanate chemistry.

### Metal coordination geometry: kept, but not a key

`@SP`, `@TB` and `@OH` survive the round trip, so nothing looks lost. What moves
is the permutation index, which follows the input's atom order rather than the
substance. Renumber the atoms of one parsed octahedral complex and the canonical
output takes any of twenty-one forms; trigonal bipyramidal gives eight, square
planar two, and tetrahedral carbon and sulfoxide sulfur give one, so this is not
a general failure of the writer.

Every one of the twenty-one is its own fixed point, which is why the existing
`not_a_fixed_point` guard sees nothing wrong with any of them: it compares one
spelling against its own round trip, never against the other spellings of the
same substance. An identity that is not a function of the substance is worse than
an absent one - stock matching, deduplication and route verification all compare
these strings and would silently miss rather than fail - so these are refused
with their own reason, `noncanonical_stereo`, kept distinct from
`unrepresentable_stereo` because a consumer reporting why an input was declined
cannot tell "no canonical form" from "too many" out of the message text.

The cost of refusing is real and is stated rather than hidden: cisplatin and
transplatin can no longer be distinguished by this engine. `N[Pt](N)(Cl)Cl` is
still admitted, because the element is not the problem, but it is one key for two
drugs. That is now recorded in `IDENTITY_POLICY["outside_scope"]` alongside
atropisomerism, planar chirality, spin state and explicitly unknown stereo - the
things SMILES cannot state, where absence is not a claim of absence. Writing a
canonicaliser for permutation indices would be the alternative and it is a larger
piece of work than this engine should carry; refusing is honest and reversible.

### Exposure, measured before and not after

Neither class is live in the pinned artifacts. The stock snapshot holds 255,958
rows with no `@SP`, `@TB` or `@OH` and exactly one stereogenic cumulene
(`CC=C=CCCO`, stored without its configuration, which is why the unspecified flag
matters more here than the refusal). The corpus holds 1,693,472 clean rows with
no geometry tags, 10 transition-metal rows in total, and 70 stereogenic
cumulenes, all of them already stripped of configuration by identity-v1 ingest. The
false-refutation measurement was repeated at ruleset 0.12.0 on the same 5,000
rows and came back unchanged - 0 deficit, 1 isolable, and **0 admission errors**,
which is the number that would have moved had these refusals been eating ordinary
corpus rows.

The ruleset moves to 0.12.0. The identity policy version still does not move, for
the reason it did not move before: `preserve` always said stereo is preserved,
every input still admitted canonicalises to the string it did before, and the
admitted set narrows to what `valence-identity-v1` already claimed it was. The
digest moves, which is the signal.

## Widening the cumulene end test past carbon, 2026-12-23

The cumulene refusal shipped reading carbon ends only, with a keteniminium
recorded as a residual gap: `CC/C(C)=C=[N+](/C)CC` and its partner both give
`CCC(C)=C=[N+](C)CC`, so a stated configuration was admitted and flattened. The
owner's decision was to close it.

### What decides whether an end holds a configuration

Not the element. Counting lone pairs, which is arithmetic from the periodic
table rather than a table of cases, separates the ends cleanly:

| end | substituents | lone pairs | holds a configuration |
| --- | --- | --- | --- |
| allene carbon | 2 | 0 | yes, if the two differ |
| keteniminium nitrogen | 2 | 0 | yes, if the two differ |
| ketenimine, carbodiimide nitrogen | 1 | 1 | excluded, see below |
| phosphaallene phosphorus | 1 | 1 | excluded, see below |
| ketene, isocyanate oxygen | 0 | 2 | no: two lone pairs fill the plane |
| carbene or radical carbon | fewer | - | no |

A keteniminium nitrogen is an allene end in every way that matters here, so the
test is now two substituents and no lone pair, whatever the atom is.

### Why a lone pair is excluded, and what that costs

A lone pair marks a position that inverts. A ketenimine or carbodiimide nitrogen
interconverts its two readings the way a tertiary amine does, which is why the
toolkit flattens that nitrogen and why this engine accepts it - the same
reasoning, applied to the same atom, in a different arrangement.

This is where the decision had to be deliberate rather than convenient.
Carbodiimides are not exotic: DCC and DIC are ordinary coupling reagents, 14 of
them sit in the stock snapshot, and **13,326 corpus rows carry one**. Reporting
every one of those as having an unspecified configuration would be a claim about
13,326 reactions, not a refinement of a check.

Phosphorus is the case the inversion argument does not cover. A phosphine is
configurationally stable at room temperature, which is why `C[P@](CC)CCC` is
preserved and admitted, so a phosphaallene's axis is real and this check does not
read it. The molecule is still reported as carrying an unspecified
configuration, but because the sanitiser perceives a potential centre at the
phosphorus itself, not because anything knows about the axis. Closing that
properly is outstanding and recorded rather than guessed at.

### Interior atoms stay carbon

The axis comes from two orthogonal pi systems on the interior atom. That is
certain for an sp carbon and not for a charged heteroatom: a 2-azaallenium
flanked by amino donors is delocalised and may well be planar. The stock snapshot
holds one, `CN(C)C=[N+]=CN(C)C`, so this is not hypothetical - widening ends
without restricting interiors reported it as having an unspecified axial
configuration, which is a geometry claim perception here cannot support. Interior
atoms are therefore carbon, and that limit is pinned by a test.

### A false refusal the sample missed

Widening the ends exposed a defect in how direction markers were attributed, and
the full corpus found it where the 5,000-row measurement did not:
`CC(=O)/C=C/C=C=C/C=C/C(=O)O` is a real corpus compound whose allene sits between
two stated alkenes. Both of the allene's ends carry a marker and neither marker
is the allene's - each belongs to the alkene across it - so the first reading
refused a molecule nobody had described a configuration for.

A directed single bond is a reference for whichever double bonds it touches, and
one bond can serve two. A marker now counts for a run only when the atom across
it carries no ordinary double bond of its own to explain it. That keeps every
stated spelling refused and admits the corpus compound, which is now a fixture.

Worth recording for its own sake: a measurement on 5,000 sampled rows reported 0
admission errors both before and after, and the one false refusal in the corpus
was never in the sample. The sampled bound is evidence about the rules, not a
guarantee about admission, and the two should not be read as the same thing.

### Exposure, re-measured

The stock snapshot holds the same single stereogenic cumulene it held before,
`CC=C=CCCO`: widening the end test adds nothing there. The corpus holds 70 rows
with a stereogenic cumulene out of 128,955 carrying a cumulated run or a charged
double-bonded nitrogen, and after the marker fix the gate refuses none of them.
The false-refutation measurement was repeated at ruleset 0.13.0 and is unchanged
at 0 deficit, 1 isolable, 0 errors. The ruleset moves to 0.13.0; the identity
policy version still does not, and the digest still does.
