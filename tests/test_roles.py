"""Which atoms can be attacked, and which can attack.

The expectations are chemical. Each site asserted below is a textbook role -
ammonia attacks, a carbonyl carbon is attacked, a lactam's oxygen is what a
phosphoryl halide reaches first - and each non-perception is a molecule with no
role to play under polar chemistry. Nothing here was derived by running the code
and recording what came out.

Ten of the cases are regressions. They are the sites the measurement in
`docs/reactivity-scope.md` found missing from a first table written by hand, so
a later simplification of the table fails here rather than in a corpus run.

The module perceives and does not judge. It declares no rule, and a test asserts
that, because a site table that acquired a verdict would be refuting chemistry
on substructure matching alone.
"""

from __future__ import annotations

import pytest

from valence.l0_perception.roles import (
    PI_SITES,
    ROLE_TABLE_DIGEST,
    ROLE_TABLE_VERSION,
    SITE_LIST,
    SITES,
    UNPAIRED_FAMILIES,
    ancestors,
    centres,
    classify_unpaired,
    complementary_pairs,
    no_perceived_reactivity,
    perceive,
    profile,
    roles,
    site_matches,
)
from valence.l0_perception.species import ChemistryError
from valence.ruleset import RULES

AMMONIA = "N"
WATER = "O"
ACETONE = "CC(=O)C"
MALONONITRILE = "N#CCC#N"
BROMOETHANE = "CCBr"
ETHOXIDE = "CC[O-]"
BUTANE = "CCCC"
PENTANE = "CCCCC"
BUTADIENE = "C=CC=C"
ETHENE = "C=C"
BROMOETHANOL = "OCCBr"
ETHYL_ACETATE = "CCOC(C)=O"
LACTAM = "O=C1NCCc2ccccc21"

# The sites a hand-written table missed, each with the reaction that needs it.
MEASURED_GAPS = {
    "ammonia attacks, and carries three hydrogens": (AMMONIA, "nucleophile", "amine_nitrogen"),
    "water attacks, and carries two": (WATER, "nucleophile", "hydroxyl_oxygen"),
    "an amide oxygen is what a phosphoryl halide reaches": (
        LACTAM,
        "nucleophile",
        "carbonyl_oxygen",
    ),
    "thionyl chloride is attacked at sulfur": (
        "O=S(Cl)Cl",
        "electrophile",
        "sulfinyl_halide_sulfur",
    ),
    "phosphorus pentachloride is attacked at phosphorus": (
        "ClP(Cl)(Cl)(Cl)Cl",
        "electrophile",
        "phosphorus_halide",
    ),
    "a phosphate ester phosphorylates": (
        "COP(=O)(OC)OC",
        "electrophile",
        "phosphoryl_ester_phosphorus",
    ),
    "a trialkyloxonium alkylates": ("CC[O+](CC)CC", "electrophile", "oxonium_carbon"),
    "an orthoester is attacked at its central carbon": (
        "CCOC(OCC)(OCC)OCC",
        "electrophile",
        "acetal_carbon",
    ),
    "an isothiocyanate is attacked at carbon": (
        "CN(C)CCN=C=S",
        "electrophile",
        "isothiocyanate_carbon",
    ),
    "carbon dioxide is attacked at carbon": ("O=C=O", "electrophile", "carbon_dioxide_carbon"),
}

# A second batch, found by the coverage census rather than by hand: each was an
# unclassified residue row whose chemistry is a named reaction.
CENSUS_GAPS = {
    "a trialkyl phosphite attacks an alkyl halide": (
        "CCOP(OCC)OCC",
        "nucleophile",
        "phosphite_phosphorus",
    ),
    "an aromatic carbonyl is still a carbonyl": (
        "O=c1[nH]c2ccccc2c(=O)o1",
        "electrophile",
        "aromatic_carbonyl_carbon",
    ),
    "a sulfonamide nitrogen attacks": ("CS(N)(=O)=O", "nucleophile", "sulfonamide_nitrogen"),
    "an enol ether is attacked at the carbon bearing the oxygen": (
        "C1=COCCC1",
        "electrophile",
        "enol_ether_alpha_carbon",
    ),
}

# Molecules with no polar role to play, so nothing is perceived at all.
INERT = {"butane": BUTANE, "pentane": PENTANE, "cyclohexane": "C1CCCCC1"}


def test_every_site_carries_a_citation_and_a_usable_pattern():
    """Registry hygiene, asserted rather than hoped for, as the ruleset does."""
    assert len(SITES) == len(SITE_LIST), "a duplicate site name would shadow one silently"
    for site in SITE_LIST:
        assert site.citation.strip(), site.name
        assert site_matches is not None
        assert site.role in ("electrophile", "nucleophile"), site.name
        if site.parent is not None:
            assert site.parent in SITES, f"{site.name} names a parent that is not in the table"


def test_a_site_with_no_citation_is_refused():
    from valence.l0_perception.roles import Site

    with pytest.raises(ValueError, match="citation"):
        Site("nameless", "electrophile", "[CX4]", None, "  ")
    with pytest.raises(ValueError, match="role"):
        Site("wrong_role", "catalyst", "[CX4]", None, "a citation")  # type: ignore[arg-type]


@pytest.mark.parametrize("name", sorted(MEASURED_GAPS))
def test_a_site_a_hand_written_table_missed_is_perceived(name):
    smiles, role, expected = MEASURED_GAPS[name]
    assert expected in roles(smiles)[role], name


@pytest.mark.parametrize("name", sorted(CENSUS_GAPS))
def test_a_site_the_coverage_census_found_missing_is_perceived(name):
    smiles, role, expected = CENSUS_GAPS[name]
    assert expected in roles(smiles)[role], name


def test_the_new_nitrogen_sites_do_not_swallow_an_ordinary_amide():
    """A sulfonamide nitrogen is its own site. Acetamide must not acquire it,
    or the exclusion in amine_nitrogen would be pointless."""
    present = roles("CC(N)=O")["nucleophile"]
    assert "amide_nitrogen" in present
    assert "sulfonamide_nitrogen" not in present
    assert "amine_nitrogen" not in present


def test_an_aryl_ether_is_not_treated_as_a_leaving_group():
    """Anisole's methoxy leaves only when the ring is activated, and ring
    activation is not assessed. Perceiving it would pair anisole with anything,
    so it is a recorded gap rather than a broad pattern."""
    assert complementary_pairs(["COc1ccccc1", BUTANE]) == []
    assert "aryl_halide_carbon" not in roles("COc1ccccc1")["electrophile"]


@pytest.mark.parametrize("name", sorted(INERT))
def test_a_saturated_hydrocarbon_carries_no_role(name):
    assert perceive(INERT[name]) == ()
    assert roles(INERT[name]) == {"electrophile": frozenset(), "nucleophile": frozenset()}


def test_the_centre_of_a_site_is_the_atom_that_forms_the_bond():
    """The convention the bond-level rule rests on: first SMARTS atom, which for
    a carbonyl electrophile is the carbon and for its nucleophilic partner the
    oxygen. Asserted on elements, not on indices, so the test says chemistry."""
    from rdkit import Chem

    mol = Chem.MolFromSmiles(ACETONE)
    [attacked] = site_matches(ACETONE, "carbonyl_carbon")
    assert mol.GetAtomWithIdx(attacked.centre).GetSymbol() == "C"
    [attacking] = site_matches(ACETONE, "carbonyl_oxygen")
    assert mol.GetAtomWithIdx(attacking.centre).GetSymbol() == "O"
    # Same atom pair, opposite roles, and the centres differ.
    assert attacked.centre != attacking.centre

    enolisable = site_matches(ACETONE, "enolisable_carbon")
    assert len(enolisable) == 2, "acetone offers two alpha carbons"
    for match in enolisable:
        atom = mol.GetAtomWithIdx(match.centre)
        assert atom.GetSymbol() == "C"
        assert atom.GetTotalNumHs() == 3, "the centre is the methyl, not the carbonyl"


def test_a_subtype_reports_its_parent():
    """Acrylonitrile is a conjugate acceptor whose acceptor is a nitrile, so the
    parent pattern does not match it and ancestry is the only way a consumer
    asking about conjugate addition finds it. An ester is the easier case, where
    the parent matches on its own."""
    assert ancestors("cyano_acceptor_carbon") == ("michael_acceptor_carbon",)
    acrylonitrile = roles("C=CC#N")["electrophile"]
    assert "cyano_acceptor_carbon" in acrylonitrile
    assert "michael_acceptor_carbon" in acrylonitrile
    matched = {m.name for m in perceive("C=CC#N") if m.role == "electrophile"}
    assert matched == {
        "cyano_acceptor_carbon",
        "nitrile_carbon",
    }, "the parent is reported through ancestry, not because its pattern matched"

    assert ancestors("ester_carbon") == ("carbonyl_carbon",)
    assert "carbonyl_carbon" in roles(ETHYL_ACETATE)["electrophile"]
    assert ancestors("carbonyl_carbon") == ()


def test_centres_are_reported_per_role():
    assert centres(BROMOETHANE, "electrophile")
    assert centres(ETHOXIDE, "nucleophile")
    assert centres(BROMOETHANE, "nucleophile") == frozenset()
    with pytest.raises(ValueError, match="role"):
        centres(BROMOETHANE, "oxidant")  # type: ignore[arg-type]


def test_a_pair_needs_two_different_molecules():
    """2-bromoethanol carries both halves of a substitution. One molecule is not
    a pair: that is an intramolecular question this function does not answer."""
    assert complementary_pairs([BROMOETHANOL]) == []
    assert roles(BROMOETHANOL)["electrophile"]
    assert roles(BROMOETHANOL)["nucleophile"]


def test_a_textbook_pair_is_found_in_both_directions_it_can_hold():
    """Acetone and malononitrile: the active methylene attacks the ketone, and
    the nitrile carbon is itself attackable by the enol. Both are real, so both
    are reported, and which one a step used is not decided here."""
    pairs = complementary_pairs([ACETONE, MALONONITRILE])
    assert len(pairs) == 2
    directions = {(p["electrophile_component"], p["nucleophile_component"]) for p in pairs}
    assert directions == {(0, 1), (1, 0)}
    knoevenagel = next(p for p in pairs if p["electrophile_component"] == 0)
    assert "carbonyl_carbon" in knoevenagel["electrophile_sites"]
    assert "cyano_stabilised_carbon" in knoevenagel["nucleophile_sites"]


def test_two_alkanes_offer_nothing_to_pair():
    assert complementary_pairs([BUTANE, PENTANE]) == []


def test_component_order_does_not_change_what_is_found():
    forward = complementary_pairs([ACETONE, MALONONITRILE])
    backward = complementary_pairs([MALONONITRILE, ACETONE])
    assert len(forward) == len(backward)
    assert {frozenset(p["electrophile_sites"]) for p in forward} == {
        frozenset(p["electrophile_sites"]) for p in backward
    }


def test_two_copies_of_one_reagent_are_two_components():
    """Distinctness is by position, not by identity: a reagent used twice is
    still two molecules in the flask, and a step may couple them."""
    assert complementary_pairs([BROMOETHANOL, BROMOETHANOL])


UNPAIRED_CASES = {
    "hydrogenation with the catalyst absent": (["[H][H]", BUTANE], "redox_reagent"),
    "a palladium species is present": ([BUTANE, "[Pd]"], "transition_metal"),
    "hydrogen chloride stands in for the acid": ([BUTANE, "Cl"], "inorganic_reagent"),
    "a diene and a dienophile": ([BUTADIENE, ETHENE], "pi_system_only"),
    "a diene and an alcohol, which is not that case": ([BUTADIENE, "CCO"], "unclassified"),
    "two alkanes, which nothing explains": ([BUTANE, PENTANE], "unclassified"),
}


@pytest.mark.parametrize("name", sorted(UNPAIRED_CASES))
def test_an_unpaired_set_is_classified_into_a_named_family(name):
    components, expected = UNPAIRED_CASES[name]
    assert complementary_pairs(components) == [], "the case only makes sense unpaired"
    found = classify_unpaired(components)
    assert found["family"] == expected, name
    assert found["family_reason"] == UNPAIRED_FAMILIES[expected]


def test_the_classifier_says_which_side_it_could_not_find():
    assert classify_unpaired([BUTADIENE, ETHENE])["missing"] == "electrophile"
    assert classify_unpaired([BUTANE, PENTANE])["missing"] == "both"
    # Both roles present, but both inside one molecule.
    assert classify_unpaired([BROMOETHANOL, BUTANE])["missing"] == "cross_molecule"


def test_the_pericyclic_family_is_pi_donors_and_nothing_else():
    """Stated as a set so that adding a pi site to the table without adding it
    here makes the classification wrong loudly."""
    assert PI_SITES == {"alkene_carbon", "alkyne_carbon", "arene_carbon"}
    assert all(SITES[name].role == "nucleophile" for name in PI_SITES)


def test_a_profile_records_the_table_it_was_perceived_against():
    report = profile(ACETONE)
    assert report["role_table"] == ROLE_TABLE_VERSION
    assert report["role_table_digest"] == ROLE_TABLE_DIGEST
    assert "not a claim that it reacts" in report["scope"]
    assert "carbonyl_carbon" in report["electrophile_sites"]


def test_the_narrowest_claim_the_table_can_make_is_not_a_refutation():
    """Two alkanes carry no site of either role, which is the strongest thing
    this perception can say and still not a proof. The predicate exists to be
    measured, and its docstring records why clearing a ceiling would not be
    enough on its own."""
    assert no_perceived_reactivity([BUTANE, PENTANE])
    assert not no_perceived_reactivity([BUTANE, BROMOETHANE])
    assert not no_perceived_reactivity([ACETONE])
    assert "exhaustive or exact" in no_perceived_reactivity.__doc__


def test_perception_declares_no_rule():
    """A site table that acquired a verdict would be refuting chemistry from a
    substructure match. The sites are not rule ids and must never become them."""
    for site in SITE_LIST:
        assert site.name not in RULES


def test_an_unperceivable_molecule_is_an_error_and_never_an_empty_perception():
    with pytest.raises(ChemistryError):
        perceive("not a molecule")
    with pytest.raises(ChemistryError):
        classify_unpaired(["not a molecule", BUTANE])
    with pytest.raises(KeyError):
        site_matches(ACETONE, "not a site")
