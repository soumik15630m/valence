# Changelog

Two versions matter to a consumer and they move independently.
`BOUNDARY_VERSION` names the verdict envelope and is the only compatibility
obligation. `RULESET_VERSION` names the encoded rules: adding a refuting rule
can turn a previously consistent claim into a refuted one, so that is a
breaking change for anyone who stored a verdict.

## Unreleased

### Added

- **Reactive-site perception at L0**, `valence.l0_perception.roles`, and
  `perceive_reactive_sites` on the public surface. Named electrophilic and
  nucleophilic sites with a citation each, a parent where one applies, and the
  reactive centre as the first atom of every pattern, which is the convention
  the bond-level rule rests on. Perception only: it declares no rule and emits
  no verdict, and an unperceived site is not a claim that none exists.
- `L2.reactivity.polar_pair`, which asks whether the bond a step forms joins an
  atom that can be attacked to one that can attack. It needs an atom map, so it
  returns `unknown` when none is supplied, when the map is incomplete, and when
  the map describes a different product. It emits `consistency` and `unknown`
  and never `refutation`, for the reason `L3.mixture.reactive_pair` never
  refutes: the role table is incomplete, no conditions are supplied, and the map
  is an auxiliary input. Butadiene and ethene are the case that fixes this - the
  table perceives no electrophile in either, and the required answer for a bond
  that certainly forms is `unknown`.
- Nothing became refutable, so a stored verdict cannot flip to `refuted`. The
  ruleset version moves to 0.9.0 because the rule set and its digest changed.

- `assess_molecule`, which asks whether any encoded rule is inconsistent with
  one species existing as an isolable compound. It is not `assess_reaction`
  with an empty precursor list: every rule now declares a `subject`, and only
  species rules run.
- `assess_mixture`, which asks whether listed species are independent of each
  other, with no transformation claimed and no conditions supplied. Species
  rules run against each component and mixture rules against the set.
- The `mixture` rule subject, and `L3.mixture.reactive_pair`, which names pairs
  coupled by an encoded elementary step. It emits `unknown` and never
  `refutation`: no barrier is computed, so a pairing is an open question.
- Three elementary steps: `deprotonate_alpha_to_carbonyl` and
  `carbanion_addition_to_carbonyl`, which together make the aldol addition
  expressible, and `diels_alder`, the first pericyclic step. Mechanism search
  reaches more chemistry, and `L3.mixture.reactive_pair` can couple a diene to
  a dienophile. No refuting rule was added, so no claim becomes refuted that
  was not already.
- `describe_molecule`, which answers "what are this molecule's properties"
  without answering a question it cannot: every descriptor declares whether it
  is `exact` (fixed by the structure), `convention` (exact once a counting rule
  is chosen, and the rule is a choice) or `proxy` (exactly computed, standing in
  for a measurable it is not, which it names). It returns a report rather than
  an `Assessment` and emits no verdict, so no rule was added and the ruleset
  digest does not move. Nothing in it is a measured property, a stability or a
  feasibility claim. The toolkit version is part of the result, because two
  toolkits can disagree about the same named descriptor - this one's
  topological polar surface area omits sulfur and phosphorus by default.
- **L4, the physical layer**, which this project deliberately did without until
  a semiempirical method was pinned. GFN2-xTB through the `xtb` command line,
  version 6.7.1, verified at the boundary on every run. `compute_physical`
  returns a species' optimised energy and frontier orbital gap;
  `assess_reaction(..., layers=["L4"])` adds a reaction energy.

  Four constraints come with it, and they are the point rather than the
  caveats:

  - **No rule in L4 refutes anything**, and a test asserts it. A refutation
    from a computed geometry kills [1.1.1]propellane, a real compound.
  - **L4 does not run unless a caller names the layer.** `OPTIONAL_LAYERS` is
    the new concept, and every entry point selects through `Ruleset.selected`
    so none can forget it. Existing callers see no new cost and no new
    verdicts.
  - **A reaction energy is computed only where the equation balances exactly**,
    every atom including hydrogen plus the total charge, with integer
    coefficients. Most proposed steps omit a by-product, so most now report
    `unknown` with the surplus named rather than a number.
  - **Chemistry the method cannot do is declined.** Molecular oxygen by name
    and open-shell species by their unpaired-electron count: measured here,
    GFN2-xTB orders the O2 spin states backwards. Disconnected fragments too.

  The numbers are gas-phase electronic energies at zero kelvin with no
  solvation and no thermal correction, over four conformers at a pinned seed.
  They are not enthalpies, not free energies and not stabilities, and no error
  against experiment is attached because none is established here.
- `Ruleset.selected`, the single place that decides which rules an entry point
  runs, and `OPTIONAL_LAYERS`.
- `Ruleset.by_subject`, and `subject` in the rule manifest.
- `valence.promotions`, the recorded act of promoting a rule to mandatory, and
  `valence/evaluation/false-refutation-2026-12-09.json`, the measurement run it
  reads. The counts are read rather than transcribed and the bound is
  recomputed by the gate on every import, so a count the evidence does not
  support fails the import instead of producing a confident rule.
- `py.typed`, so the annotations reach consumers.
- An architecture test enforcing that a layer imports only from layers below
  it, that `valence.verdict` depends on nothing, and that the public surface is
  exactly what is declared.
- **Admission refuses a configuration the canonical form cannot carry.** RDKit
  discards a ring double bond's configuration below an eight-membered ring:
  `C1C/C=C/CCC1` and `C1C/C=C\CCC1` both became `C1=CCCCCC1`, so trans- and
  cis-cycloheptene arrived as one molecule and `specified_stereo` read false for
  an input that stated it. Where the input wrote trans, what survived was not a
  respelling but a different substance - an isolable one in place of one that is
  not. `_mol` now refuses it with reason `unrepresentable_stereo`, and every
  entry point needing an identity inherits that.

  Only trans, and only at or below a seven-membered ring. Such a ring admits
  only the cis geometry, so dropping a cis marker loses nothing and refusing it
  would reject the ordinary spelling of ordinary compounds; above the threshold
  the configuration survives and there is nothing to refuse. It rejects none of
  the 5,000 reported reactions in the reference set.

  The policy version does not move. `preserve` has always said stereo is
  preserved, so refusing is how that promise is kept rather than a new promise,
  and every input still admitted canonicalises to the string it did before - no
  stored key is stale. `IDENTITY_POLICY["refuses"]` names the new category, so
  the policy digest does move.

  This shipped first as a fourth finding in `L2.structure.isolable` and was
  moved, because a rule reads a species admission has already reshaped: the
  finding could never fire for a caller that canonicalised first, which is what
  ChemLab does. The rule is back to three encoded findings and the ruleset moves
  to **0.11.0**.
- **Two more such configurations, found by probing for the same shape.** Pairs of
  SMILES denoting different substances were fed through `identity` to see which
  came back as one key, and single molecules were renumbered to see whether the
  key follows the spelling. Both results are refused; they fail differently and
  the reasons are kept apart.

  A **cumulated run of double bonds** loses its configuration at every length and
  from every spelling - directional markers, `@`/`@@` on an interior atom, and
  the explicit `@AL` allene class alike, under legacy and non-legacy perception
  both. An even number of double bonds makes that configuration axial and the
  readings enantiomers, an odd number makes it cis/trans and they are
  diastereomers; either way both are isolable, so unlike a small ring there is no
  threshold below which one reading is excluded, and a stated configuration is
  always refused with reason `unrepresentable_stereo`.

  `FindPotentialStereo` reports no centre on a cumulene at all, so both stereo
  flags read false and the engine asserted that an allene has no stereochemistry.
  `identity` now reports an unstated stereogenic cumulene as
  `unspecified_stereo`, which is the half of the fix that makes the refusal
  coherent: stated is refused, unstated is admitted and flagged, and nothing
  claims there is nothing there. Which runs are stereogenic is decided by
  canonical rank rather than element symbol, since an allene between a methyl and
  an ethyl is chiral. Isocyanates, isothiocyanates, ketene, carbon dioxide and
  tetramethylallene have no configuration to lose and are all admitted.

  A written **square planar, trigonal bipyramidal or octahedral geometry** fails
  the other way: `@SP`, `@TB` and `@OH` survive the round trip, so nothing looks
  lost, but the permutation index follows the input's atom order. One parsed
  octahedral complex, renumbered, gives twenty-one canonical strings; trigonal
  bipyramidal gives eight and square planar two, while tetrahedral carbon and
  sulfoxide sulfur give one. Each of the twenty-one is its own fixed point, so
  `not_a_fixed_point` cannot catch it - that guard compares a spelling with its
  own round trip, never with the other spellings of the same substance. Refused
  with reason `noncanonical_stereo`, kept separate from `unrepresentable_stereo`
  because having no canonical form and having too many are different failures.

  The cost is stated rather than hidden: cisplatin and transplatin can no longer
  be told apart by this engine. `N[Pt](N)(Cl)Cl` is still admitted - the element
  is not the problem - but it is one key for two drugs. A new
  `IDENTITY_POLICY["outside_scope"]` records that alongside atropisomerism,
  planar chirality, spin state and explicitly unknown stereo: things SMILES
  cannot state, where absence is not a claim of absence.

  Neither class is live in the pinned artifacts. No `@SP`, `@TB` or `@OH` in the
  255,958-row stock snapshot or the 1,693,472 clean corpus rows; one stereogenic
  cumulene in stock and seventy in the corpus, all already stripped of
  configuration at ingest. The false-refutation measurement was repeated on the
  same 5,000 rows and is unchanged, with **0 admission errors**. The policy
  version still does not move, for the reason it did not move before. The ruleset
  moves to **0.12.0**.
- **The cumulene end test reads any end holding two substituents, not only
  carbon.** It shipped carbon-only with a keteniminium recorded as a residual
  gap; closing it turned on counting lone pairs instead of elements, which is
  arithmetic from the periodic table rather than a table of cases. A
  keteniminium nitrogen holds two substituents and no lone pair, so it is an
  allene end and a stated configuration on one is now refused.

  A lone pair at an end is excluded, and deliberately. The pair marks a position
  that inverts, so a ketenimine or carbodiimide nitrogen interconverts its two
  readings the way a tertiary amine does - which is why the toolkit flattens that
  nitrogen and why this engine accepts it. Carbodiimides are the reason this had
  to be decided rather than fallen into: DCC and DIC are ordinary coupling
  reagents, 14 sit in the stock snapshot and 13,326 corpus rows carry one, so
  flagging them would be a claim about 13,326 reactions. Phosphorus is the case
  the inversion argument does not cover - a phosphine is configurationally stable
  at room temperature - so a phosphaallene's axis is still not read here, which is
  recorded rather than guessed at.

  Interior atoms stay carbon. The axis needs two orthogonal pi systems on the
  interior atom, certain for an sp carbon and not for a charged heteroatom: a
  2-azaallenium flanked by amino donors is delocalised and may be planar. One
  sits in the stock snapshot, `CN(C)C=[N+]=CN(C)C`, and widening the ends without
  this restriction reported it as having an unspecified axial configuration.

  Widening the ends also exposed a defect in marker attribution, found by
  scanning the whole corpus rather than the 5,000-row sample:
  `CC(=O)/C=C/C=C=C/C=C/C(=O)O` is a real corpus compound whose allene sits
  between two stated alkenes, so both of the allene's ends are marked and neither
  marker is the allene's. A marker now counts for a run only when the atom across
  it carries no ordinary double bond to explain it. Every stated spelling is still
  refused; the corpus compound is admitted and is now a fixture. The sampled
  measurement reported 0 admission errors both before and after, so it was not
  what caught this - a bound on 5,000 rows is evidence about the rules, not a
  guarantee about admission.

  Stock exposure is unchanged at one stereogenic cumulene; the corpus holds 70,
  none of which the gate refuses. Re-measured at **0.13.0**: 0 deficit, 1
  isolable, 0 errors.
- **The names a consumer previously had to reach inside a layer module for**:
  `PROTECTING_GROUPS`, `XTB_PINNED_VERSION`, `MAX_FALSE_REFUTATION` and
  `digest`. Reaching past `__all__` bound a consumer to a layout that moves;
  these are the contract instead.
- `__version__`, and it is the single place the version is written: the
  distribution reads that attribute, so the install and the import cannot
  disagree.
- **A table in the README naming every exported name and what it answers**, and
  a test that it matches `__all__` exactly in both directions. A published
  surface a reader cannot find is not published, and a table nothing checks
  rots at the first export.
- **Tests that nothing here depends on a consumer of it**: no module imports
  `chemlab`, no module imports a third party the distribution does not declare,
  and every declared dependency is one some module actually imports. The
  direction of the dependency is now a check rather than a convention.
- `scripts/check_wheel_install.py` and a CI job that runs it: the wheel is
  built, installed into an environment holding nothing but its declared
  dependencies, and exercised from outside the checkout. The suite runs against
  the source tree, so a module or data file the wheel fails to carry passes
  every other check here.

### Fixed

- **The wheel could not be built.** The build requirement said
  `setuptools>=68`, but the PEP 639 licence declaration this project uses
  (`license` as an SPDX string, `license-files` under `[project]`) is rejected
  as invalid configuration by anything older than 77. Nothing had built the
  artifact, so the suite passing said nothing about whether the library
  installs.

- **`assess_reaction` returned `error` for every clean reaction.** It ran every
  rule in the ruleset, so from the moment `L3.mixture.reactive_pair` was
  registered it was calling a mixture rule by the reaction convention. The
  `TypeError` was caught and recorded as an `error` verdict, and `error`
  outranks `consistent`, so a balanced, sourced, unrefuted reaction adjudicated
  to `error` with no chemical finding behind it. Anyone who recorded a Valence
  outcome for a reaction between the mixture entry point landing and this fix
  should recheck it: refutations were unaffected, but `consistent` was
  unreachable.
- `assess_mixture` selected its own rules instead of going through
  `Ruleset.selected`, so it ran the optional L4 layer by default and started
  xTB on every component. It now selects like the others and L4 stays off
  unless asked for.
- `Ruleset.selected` no longer defaults to every subject: a caller must name the
  subjects it can call, since the convenient default was the defect above.
  `_run` and `_run_mixture` now raise on a subject they cannot call rather than
  recording it as an `error`, because a calling mistake in the engine is not
  evidence about chemistry.
- `L2.structure.isolable` no longer refutes fused and spiro alkenes as
  anti-Bredt. Its bridgehead test was "a carbon in two rings with three ring
  bonds", which is equally true of a ring-fusion carbon, so steroid enones and
  fused imides were refuted. A bridged pair must now share three or more atoms.
  Measured on 5,000 reported reactions, the rule's refutations fall from 50 to
  1, and the one that remains is a corpus row whose precursor is a norbornadiene
  with the double bonds drawn onto both bridgeheads.
- The same rule's ring-size guard read RDKit's *smallest* rings, so
  bicyclo[3.3.1]non-1-ene and bicyclo[4.3.1]dec-1-ene were refuted although
  both are isolable. It now reads Wiseman's largest cycle through the
  bridgehead, `r1 + r2 - 2b + 2` for a pair sharing `b` atoms. Polycyclic cages
  are excluded by scope: three rings meet at a cage bridgehead and the
  two-bridge formula overstates its cycle, so adamantene and cubene are
  declared misses rather than accidental catches.

  Both are narrowings. A claim this rule previously refuted may now come back
  consistent, so a stored `refuted` verdict from an earlier ruleset is not
  reproducible - recheck anything that relied on one.

### Changed

- **Two rules are now `mandatory`:** `L1.balance.deficit` and
  `L2.structure.isolable`, promoted on 5,000 reactions reported in patents,
  where they refute 0 and 1 for 95% upper bounds of 0.00060 and 0.00095 against
  a 0.004 ceiling. Each refutation they emit now carries that bound and names
  the reference set; an advisory rule's refutation carries neither.

  What this does not change: nothing inside the engine. Adjudication never reads
  the promotion state, a refutation was already a refutation, and
  `chemical_feasibility` is still permanently `unresolved`. It does not reach
  ChemLab's structural verification either, which has its own separate notion of
  a mandatory check. `mandatory` means a consumer *may* treat the refutation as
  decisive, on measured grounds, if it chooses to.

  The limitation travels with the claim: both promotions rest on reported
  chemistry, not on the expert-labelled plausibility the 0.004 ceiling was
  derived from, and that partition is too small - 406 rows against the 748 the
  gate needs - to license a promotion at all.
- `RULESET_VERSION` is `valence-ruleset-0.8.0`. The rule manifest gained a
  `subject` field and the mechanism scope text changed, so its digest moves.
  Two L4 rules were registered, so the manifest grew and its digest moves.
  Neither refutes, so nothing that was consistent becomes refuted and a stored
  verdict stays interpretable. A claim that
  previously had no expressible mechanism may now have one, which is a
  `consistency` and never a proof: any recorded mechanism-coverage count
  taken before this predates the larger library.
- Modules moved into packages named for the layer they implement. The import
  paths behind `valence.verdict` are not a compatibility surface, but they did
  move, so a consumer reaching past the public API must follow:

  | was | now |
  | --- | --- |
  | `valence.linalg` | `valence.numeric.linalg` |
  | `valence.species` | `valence.l0_perception.species` |
  | `valence.groups` | `valence.l0_perception.groups` |
  | `valence.conservation` | `valence.l1_conservation.balance` |
  | `valence.skeleton` | `valence.l1_conservation.skeleton` |
  | `valence.structure` | `valence.l2_reactivity.structure` |
  | `valence.reactivity` | `valence.l2_reactivity.transformation` |
  | `valence.mechanism` | `valence.l3_mechanism.search` |
  | `valence.conformal` | `valence.l5_learned.conformal` |

### Unchanged

- `BOUNDARY_VERSION` is still `valence-verdict-v1`. A promoted rule fills
  `error_rate` and `reference_set`, which were already in the verdict envelope
  and were previously always null.
- Every refuting rule other than those two remains advisory. Promotion is per
  rule and per measurement, never a sweep.
