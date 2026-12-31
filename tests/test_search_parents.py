"""Parents, sugars, support by parent and the exact form a query returns (step 5
of the audit fixes: S-2 step 3, S-6, S-7 and S-11 of ``opus_audit.md``).

The first part runs on stub sources, the last on the installed databases.
"""

import pytest

from provesid import Search
from provesid.datasets import is_present
from provesid.search import OUTPUT_COLUMNS
from test_search_structure_lookup import (    # noqa: F401  (ask is a fixture)
    ask, chebi_row, comptox_row, key_of, pubchem_row,
)

CAS = "50-00-0"
SALT, ACID = "CC(C)Cc1ccc(C(C)C(=O)[O-])cc1.[Na+]", "CC(C)Cc1ccc(C(C)C(=O)O)cc1"
RING, CHAIN = "OCC1OC(O)C(O)C(O)C1O", "O=CC(O)C(O)C(O)C(O)CO"


def three(ask, chebi=None, comptox=None, pubchem=None, kind="cas", query=CAS, **options):
    """One row from sources that hold these structures under one CAS number."""
    return ask(
        kind, query,
        chebi=[chebi_row("chebi name", chebi, CAS)] if chebi else [],
        comptox=[comptox_row("comptox name", comptox, CAS)] if comptox else [],
        pubchem=[pubchem_row("pubchem name", pubchem, CAS)] if pubchem else [],
        **options,
    )


class TestParentColumns:
    def test_they_are_in_the_output(self):
        assert {"parent_status", "parent_fragments", "parent_support"} <= set(OUTPUT_COLUMNS)

    def test_a_salt(self, ask):
        row = three(ask, SALT, strip_salts=True)
        assert row["parent_status"] == "found"
        assert row["parent_inchikey"] == key_of(ACID) and row["InChIKey"] == key_of(SALT)
        assert row["parent_fragments"] is None

    def test_a_compound_that_is_its_own_parent(self, ask):
        row = three(ask, ACID, strip_salts=True)
        assert row["parent_status"] == "unchanged" and row["parent_smiles"] is None

    def test_an_ambiguous_parent_lists_the_candidates(self, ask):
        row = three(ask, "CCCCCCCCC=CCCCCCCCC(=O)O.NCCO", strip_salts=True)
        assert row["parent_status"] == "ambiguous" and row["parent_smiles"] is None
        assert sorted(row["parent_fragments"]) == ["CCCCCCCCC=CCCCCCCCC(=O)O", "NCCO"]

    def test_a_metal_compound_has_none(self, ask):
        row = three(ask, "[Cu+2].O=C([O-])C=CC(=O)[O-]", strip_salts=True)
        assert row["parent_status"] == "metal" and row["parent_smiles"] is None

    def test_off_by_default(self, ask):
        assert three(ask, SALT)["parent_status"] is None

    def test_salt_smarts_add_to_the_default_list(self, ask):
        row = three(ask, "CCCCCCN(C)C.OC(=O)C1CCC1.Cl", strip_salts=True,
                    salt_smarts=["OC(=O)C1CCC1"])
        assert row["parent_smiles"] == "CCCCCCN(C)C"

    def test_an_invalid_pattern_is_refused_at_once(self):
        with pytest.raises(ValueError, match="SMARTS"):
            Search("cas", salt_smarts=["CC(=O"])


class TestSupportByParent:
    def test_the_free_acid_is_counted_apart(self, ask):
        row = three(ask, SALT, SALT, ACID)
        assert row["InChIKey"] == key_of(SALT) and not row["conflict"]
        assert row["n_source_support"] == 2 and row["parent_support"] == 3

    def test_it_does_not_change_the_confidence(self, ask):
        assert three(ask, SALT, SALT, ACID)["confidence"] == three(ask, SALT, SALT)["confidence"]

    def test_another_compound_is_not_support(self, ask):
        row = three(ask, SALT, SALT, "CCO")
        assert row["conflict"] and row["n_source_support"] == row["parent_support"] == 2

    def test_a_shared_acid_is_no_common_parent(self, ask):
        picrate = ".O=[N+]([O-])c1cc([N+](=O)[O-])c(O)c([N+](=O)[O-])c1"
        row = three(ask, "CC1CCN(C)C1" + picrate, "CN(C)Cc1ccccc1" + picrate)
        assert row["conflict"] and row["parent_support"] == 1

    def test_without_a_match_it_is_zero(self, ask):
        assert three(ask)["parent_support"] == 0


class TestConflicts:
    def test_ring_and_chain_of_a_sugar_are_one_compound(self, ask):
        row = three(ask, CHAIN, CHAIN, RING, preset="strict")
        assert row["InChIKey"] == key_of(CHAIN) and not row["conflict"]
        assert row["parent_support"] == 3

    def test_glucose_and_fructose_are_not(self, ask):
        assert three(ask, RING, "O=C(CO)C(O)C(O)C(O)CO")["conflict"]

    def test_every_disputing_source_counts(self, ask):
        """Three sources with three answers leave a third each, not a half."""
        alone = three(ask, "CCO")["confidence"]
        split = three(ask, "CCO", "CCCO", "CCCCO")
        assert split["conflict"] and split["confidence"] == pytest.approx(alone / 3, abs=1e-4)

    def test_one_rival_still_halves(self, ask):
        alone = three(ask, "CCO")["confidence"]
        assert three(ask, "CCO", "CCCO")["confidence"] == pytest.approx(alone / 2, abs=1e-4)


class TestFormReturned:
    """Decision 2: which stereo form a query by number or name returns."""

    S_FORM, FLAT = "O[C@H](C(=O)O)c1ccccc1", "OC(C(=O)O)c1ccccc1"
    TRANS, CIS, OPEN = "C/C=C/C", "C/C=C\\C", "CC=CC"

    def test_one_enantiomer_does_not_outvote_the_racemate(self, ask):
        row = three(ask, self.S_FORM, self.FLAT, self.FLAT)
        assert row["InChIKey"] == key_of(self.FLAT) and row["stereo_agreement"] == "incomplete"
        assert row["stereo_alternatives"] == {key_of(self.S_FORM): ["ChEBI"]}

    def test_name_and_identifiers_come_from_a_source_with_that_form(self, ask):
        row = three(ask, self.S_FORM, self.FLAT, self.FLAT)
        assert row["name"] == "comptox name" and row["source"] == "CompTox"

    def test_the_majority_can_be_the_specific_form(self, ask):
        assert three(ask, self.FLAT, self.S_FORM, self.S_FORM)["InChIKey"] == key_of(self.S_FORM)

    def test_between_two_the_first_source_decides(self, ask):
        assert three(ask, self.S_FORM, self.FLAT)["InChIKey"] == key_of(self.S_FORM)
        assert three(ask, self.FLAT, self.S_FORM)["InChIKey"] == key_of(self.FLAT)

    @pytest.mark.parametrize("sources", [(TRANS, OPEN, OPEN), (OPEN, OPEN, TRANS), (OPEN, TRANS, None)])
    def test_known_double_bonds_are_kept(self, ask, sources):
        row = three(ask, *sources)
        assert row["InChIKey"] == key_of(self.TRANS) and row["stereo_agreement"] == "incomplete"
        assert key_of(self.OPEN) in row["stereo_alternatives"]

    def test_double_bonds_of_a_salt(self, ask):
        salt = "[Na+].[O-]C(=O){}"
        row = three(ask, *(salt.format(bond) for bond in ("C=CC", "/C=C/C", "C=CC")))
        assert row["InChIKey"] == key_of(salt.format("/C=C/C"))

    def test_cis_beside_trans_adds_nothing(self, ask):
        """Neither is right when the sources that say more contradict each other."""
        search = [chebi_row("2-butene", self.OPEN, CAS)]
        row = ask("cas", CAS, chebi=search, comptox=[comptox_row("cis", self.CIS, CAS)],
                  pubchem=[pubchem_row("trans", self.TRANS, CAS)])
        assert row["InChIKey"] == key_of(self.OPEN) and row["stereo_agreement"] == "contradictory"

    def test_a_flat_first_entry_gives_way_to_one_with_double_bonds(self, ask):
        row = ask("cas", CAS,
                  chebi=[chebi_row("2-butene", self.OPEN, CAS), chebi_row("trans", self.TRANS, CAS)],
                  comptox=[comptox_row("2-Butene", self.OPEN, CAS)])
        assert row["InChIKey"] == key_of(self.TRANS)

    def test_a_form_without_a_structure_cannot_be_returned(self, ask):
        keyed = {**comptox_row("Mandelic acid", self.FLAT, CAS), "SMILES": None}
        row = ask("cas", CAS, chebi=[chebi_row("(S)-mandelic acid", self.S_FORM, CAS)],
                  comptox=[keyed], pubchem=[{**pubchem_row("x", self.FLAT, CAS), "smiles": None}])
        assert row["InChIKey"] == key_of(self.S_FORM) and row["SMILES"] is not None

    @pytest.mark.parametrize("kind", ["smiles", "inchikey"])
    def test_a_structure_query_gets_the_form_it_asked_for(self, ask, kind):
        query = self.S_FORM if kind == "smiles" else key_of(self.S_FORM)
        flat_with_s_key = {"inchikey": key_of(self.S_FORM)}
        row = ask(kind, query,
                  chebi=[chebi_row("(S)-mandelic acid", self.S_FORM, CAS)],
                  comptox=[comptox_row("a", self.FLAT, CAS, **flat_with_s_key)],
                  pubchem=[pubchem_row("b", self.FLAT, CAS, **flat_with_s_key)])
        assert row["InChIKey"] == key_of(self.S_FORM)


class TestContradictoryStereochemistry:
    """Decision 3: it is a conflict, and ``strict`` wants two sources for one form."""

    S_FORM, R_FORM = "O[C@H](C(=O)O)c1ccccc1", "O[C@@H](C(=O)O)c1ccccc1"
    FLAT = "OC(C(=O)O)c1ccccc1"

    def test_it_is_a_conflict_with_the_confidence_unchanged(self, ask):
        """It is that of a structure query, for which the same rows are no conflict."""
        rows = dict(chebi=[chebi_row("a", self.S_FORM, CAS)],
                    comptox=[comptox_row("b", self.R_FORM, CAS, inchikey=key_of(self.S_FORM))])
        by_cas, by_key = ask("cas", CAS, **rows), ask("inchikey", key_of(self.S_FORM), **rows)
        assert by_cas["stereo_agreement"] == by_key["stereo_agreement"] == "contradictory"
        assert by_cas["conflict"] and not by_key["conflict"]
        assert by_cas["InChIKey"] == key_of(self.S_FORM)
        assert by_cas["confidence"] == pytest.approx(by_key["confidence"], rel=0.2)    # not halved

    def test_the_rival_is_among_the_forms_not_a_runner_up(self, ask):
        row = three(ask, self.S_FORM, self.R_FORM)
        assert row["stereo_alternatives"] == {key_of(self.R_FORM): ["CompTox"]}
        assert row["n_clusters"] == 1 and row["runner_up_inchikey"] is None

    def test_less_detail_is_none(self, ask):
        assert not three(ask, self.S_FORM, self.FLAT)["conflict"]
        assert three(ask, self.S_FORM, self.FLAT, preset="strict")["InChIKey"] == key_of(self.S_FORM)

    @pytest.mark.parametrize("third", [None, FLAT])
    def test_strict_refuses_one_against_one(self, ask, third, caplog):
        with caplog.at_level("INFO", logger="provesid"):
            row = three(ask, self.S_FORM, self.R_FORM, third, preset="strict")
        assert row["SMILES"] is None and row["conflict"]
        assert "stereochemistry" in caplog.text

    def test_strict_returns_the_form_two_sources_give(self, ask):
        row = three(ask, self.S_FORM, self.R_FORM, self.R_FORM, preset="strict")
        assert row["InChIKey"] == key_of(self.R_FORM) and row["conflict"]

    def test_two_sources_for_a_form_do_not_excuse_another_compound(self, ask):
        """The compound itself is disputed, so ``strict`` still refuses."""
        row = ask("cas", CAS, preset="strict",
                  chebi=[chebi_row("a", self.S_FORM, CAS)], comptox=[comptox_row("b", self.S_FORM, CAS)],
                  pubchem=[pubchem_row("c", "CCO", CAS)])
        assert row["SMILES"] is None and row["conflict"]

    @pytest.mark.parametrize("kind", ["smiles", "inchikey"])
    def test_a_structure_query_says_which_form_it_means(self, ask, kind):
        """A source whose structure is not that of its own key disputes nothing."""
        query = self.S_FORM if kind == "smiles" else key_of(self.S_FORM)
        for preset in ("balanced", "strict"):
            row = ask(kind, query, preset=preset,
                      chebi=[chebi_row("(S)-mandelic acid", self.S_FORM, CAS)],
                      comptox=[comptox_row("a", self.R_FORM, CAS, inchikey=key_of(self.S_FORM))])
            assert row["InChIKey"] == key_of(self.S_FORM) and not row["conflict"]
            assert row["stereo_agreement"] == "contradictory"

    def test_a_fuzzy_match_disputes_nothing(self, ask):
        """The names of enantiomers are alike: such hits are alternatives by design."""
        options = dict(fuzzy=True, chebi=[chebi_row("(S)-mandelic acid", self.S_FORM, CAS)])
        other = [comptox_row("(R)-mandelic acid", self.R_FORM, "611-71-2")]
        row = ask("name", "(S)-mandelic acid", comptox=other, **options)
        assert row["InChIKey"] == key_of(self.S_FORM) and not row["conflict"]
        same_name = [comptox_row("(S)-mandelic acid", self.R_FORM, "611-71-2")]
        assert ask("name", "(S)-mandelic acid", comptox=same_name, **options)["conflict"]


# ── Installed databases ──────────────────────────────────────────────────────


@pytest.fixture(scope="module")
def by_cas():
    missing = [name for name in ("chebi", "comptox", "pubchem") if not is_present(name)]
    if missing:
        pytest.skip(f"offline datasets not installed: {missing}")
    with Search("cas", strip_salts=True, show_progress=False) as search:
        yield lambda cas: search.search(cas).iloc[0]


@pytest.mark.parametrize("cas, name", [
    ("50-99-7", "glucose"), ("57-48-7", "fructose"), ("59-23-4", "galactose"),
    ("58-86-6", "xylose"), ("69-79-4", "maltose"), ("142-47-2", "monosodium glutamate"),
])
def test_ring_and_chain_forms_support_each_other(by_cas, cas, name):
    """How many databases draw the same form depends on the ChEBI release."""
    row = by_cas(cas)
    assert not row["conflict"], name
    assert row["parent_support"] >= max(2, row["n_source_support"])


def test_racemic_mandelic_acid_and_the_enantiomer(by_cas):
    assert by_cas("90-64-2")["InChIKey"] == key_of("OC(C(=O)O)c1ccccc1")
    assert by_cas("17199-29-0")["InChIKey"] == key_of("O[C@H](C(=O)O)c1ccccc1")


@pytest.mark.parametrize("cas", ["501-36-0", "554-57-4", "633-96-5"])
def test_known_double_bonds_are_returned(by_cas, cas):
    """trans-Resveratrol, (Z)-methazolamide and Acid Orange 7."""
    assert "/" in by_cas(cas)["canonical_smiles"]


def test_a_single_enantiomer_is_listed_beside_the_majority_form(by_cas):
    row = by_cas("119738-06-6")    # quizalofop-tefuryl; ChEBI has quizalofop-P-tefuryl
    assert "@" not in row["canonical_smiles"] and row["stereo_agreement"] == "incomplete"
    assert list(row["stereo_alternatives"].values()) == [["ChEBI"]]


def test_a_contradiction_between_databases_is_a_conflict(by_cas):
    row = by_cas("137862-53-4")    # valsartan; PubChem's record is the (R) form
    assert row["conflict"] and row["stereo_agreement"] == "contradictory"
    with Search("cas", preset="strict", show_progress=False) as strict:
        kept, refused = (strict.search(cas).iloc[0] for cas in ("137862-53-4", "76738-62-0"))
    assert kept["InChIKey"] == row["InChIKey"]    # ChEBI and CompTox agree
    assert refused["SMILES"] is None and refused["conflict"]    # paclobutrazol: one each


def test_the_parent_of_a_pamoate_is_the_drug(by_cas):
    row = by_cas("10075-24-8")    # imipramine pamoate
    assert row["parent_inchikey"] == "BCGWQEUPMDMJNV-UHFFFAOYSA-N"
