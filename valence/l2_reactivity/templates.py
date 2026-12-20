"""L2: retro templates derived from a mapped reaction, and applied back.

A template is a transformation written as SMARTS. Extracting one from a mapped
reaction, and applying it to a product, are chemical operations: the answer
depends only on the chemistry the SMARTS encodes, never on which model proposed
the template or what a consumer intends to prove by replaying it. Choosing
which template to try, binding it to a checkpoint and deciding what a successful
replay establishes all belong to the consumer and are deliberately absent here.

Nothing in this module refutes. A template that does not apply is a statement
about that template, not about the reaction somebody proposed.
"""

from __future__ import annotations

from typing import Any

from rdchiral.main import rdchiralRunText
from rdchiral.template_extractor import extract_from_reaction

from valence.l0_perception.species import ChemistryError, identity
from valence.l1_conservation.balance import map_validity
from valence.verdict import digest

#: Pinned application settings. Both are chemical positions, not conveniences.
#: Enantiomers are distinct substances under identity-v1, so a template that
#: produced one must not be reported as having produced the pair. Map numbers
#: are labelling, and what comes back is a set of substances.
TEMPLATE_SETTINGS: dict[str, Any] = {
    "version": "valence-retro-template-v1",
    "combine_enantiomers": False,
    "keep_mapnums": False,
}
TEMPLATE_SETTINGS_DIGEST = digest(TEMPLATE_SETTINGS)

#: The fields rdchiral derives that change what the template matches. Carried
#: together because applying the SMARTS without them is applying a wider rule
#: than the one that was extracted.
TEMPLATE_FIELDS = ("reaction_smarts", "intra_only", "dimer_only", "necessary_reagent")

_RUN = {k: v for k, v in TEMPLATE_SETTINGS.items() if k != "version"}


def _toolkit_failure(exc: Exception) -> str:
    """How a dependency failure is named so it cannot read as chemistry.

    rdchiral raises bare lookup errors whose message is a map number, so the
    type has to carry: a reason of "4" would be indistinguishable from an
    answer about the molecule.
    """
    return f"{type(exc).__name__}: {exc}".strip(": ")


def extract_template(mapped_reaction: str) -> dict[str, Any]:
    """The retro template a mapped reaction encodes, or why there is none.

    A map that is not self-consistent cannot yield a template that means
    anything, so validity is settled first and its own answer is returned
    rather than being reported as a missing template.
    """
    validity = map_validity(mapped_reaction)
    if validity["status"] != "valid":
        return validity
    left, right = mapped_reaction.split(">>")
    try:
        extracted = extract_from_reaction(
            {"_id": digest(mapped_reaction), "reactants": left, "products": right}
        )
    except Exception as exc:
        return {"status": "error", "reason": _toolkit_failure(exc)}
    if not extracted or not extracted.get("reaction_smarts"):
        return {"status": "absent", "reason": "no_extractable_template"}
    template = {field: extracted.get(field) for field in TEMPLATE_FIELDS}
    return {"status": "extracted", "template": template, "key": digest(template)}


def apply_template(reaction_smarts: str, product: str) -> dict[str, Any]:
    """Every precursor set the template proposes for this product.

    Each set is returned as identity-v1 strings, sorted, so a consumer compares
    substances rather than spellings. A template that matches nothing returns no
    sets and is not an error: most templates do not apply to most products.

    `proposals` keeps one entry per match in the order the toolkit produced it,
    so a set reached twice appears twice: how many ways the pattern matched is
    an observation about the template, and deduplicating is the consumer's
    choice to make. `precursor_sets` is the deduplicated view of the same thing.

    Every answer carries the same keys, errors included. A consumer that reads
    the sets without checking the status must see none proposed, not raise.
    """
    answer: dict[str, Any] = {
        "status": "error",
        "precursor_sets": [],
        "proposals": [],
        "unreadable_outcomes": [],
        "settings": TEMPLATE_SETTINGS,
    }
    try:
        target = identity(product).smiles
    except ChemistryError as exc:
        return {**answer, "reason": exc.reason}
    try:
        outcomes = rdchiralRunText(reaction_smarts, target, **_RUN)
    except Exception as exc:
        return {**answer, "reason": _toolkit_failure(exc)}
    proposals: list[tuple[str, ...]] = []
    rejected: list[dict[str, str]] = []
    for outcome in outcomes:
        try:
            proposals.append(tuple(sorted(identity(part).smiles for part in outcome.split("."))))
        except ChemistryError as exc:
            # A template can emit a string that is not a substance. Dropping it
            # silently would make an unusable outcome look like no outcome.
            rejected.append({"outcome": outcome, "reason": exc.reason})
    return {
        **answer,
        "status": "applied" if proposals else "no_outcome",
        "precursor_sets": sorted(set(proposals)),
        "proposals": proposals,
        "unreadable_outcomes": rejected,
    }
