# Changelog

Two versions matter to a consumer and they move independently.
`BOUNDARY_VERSION` names the verdict envelope and is the only compatibility
obligation. `RULESET_VERSION` names the encoded rules: adding a refuting rule
can turn a previously consistent claim into a refuted one, so that is a
breaking change for anyone who stored a verdict.

## Unreleased

### Added

- `assess_molecule`, which asks whether any encoded rule is inconsistent with
  one species existing as an isolable compound. It is not `assess_reaction`
  with an empty precursor list: every rule now declares a `subject`, and only
  species rules run.
- `Ruleset.by_subject`, and `subject` in the rule manifest.
- `py.typed`, so the annotations reach consumers.
- An architecture test enforcing that a layer imports only from layers below
  it, that `valence.verdict` depends on nothing, and that the public surface is
  exactly what is declared.

### Changed

- `RULESET_VERSION` is `valence-ruleset-0.4.0`. The rule manifest gained a
  `subject` field, so its digest moves. No refuting rule was added or removed
  and no verdict changes, so a stored verdict stays interpretable.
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

- `BOUNDARY_VERSION` is still `valence-verdict-v1`.
- No rule was promoted. Every refuting rule remains advisory.
