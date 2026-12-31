"""Structure queries find the compound however it is written (step 1 of the
audit fixes: D-1, S-1, S-2 steps 1 and 2, S-4 and S-12 of ``opus_audit.md``).

The first half runs on stub sources.  The second half needs the installed
databases: it queries random compounds from each database, common solvents and
the amino acids, and asks for the compound back.
"""

import logging
import random

import pytest
from rdkit import Chem

from provesid import Search
from provesid.datasets import is_present
from provesid.search import OUTPUT_COLUMNS
from provesid.tools import (
    adds_only_double_bonds,
    compare_stereo,
    exact_form,
    identity_consistent,
    make_candidate,
)

ETHANOL_KEY = "LFQSCWFLJHTTHZ-UHFFFAOYSA-N"
POLYMER_MOLFILE = "\n\n\n  0  0  0  0  0  0            999 V2000\nM  STY  1   1 SRU\nM  END\n"


def key_of(smiles):
    """The standard InChIKey of a SMILES, or None when it does not parse."""
    mol = Chem.MolFromSmiles(smiles)
    return Chem.MolToInchiKey(mol) if mol is not None else None


# ── Stub sources: rows found by InChIKey, by exact SMILES text or by CAS ─────


class Chebi:
    def __init__(self, *rows):
        self.rows = rows
        self.asked = []

    def search_by_inchikey(self, inchikey, charged_atoms=0):
        self.asked.append((inchikey, charged_atoms))
        return next((r for r in self.rows if r["INCHIKEY"] == inchikey), None)

    def search_by_cas(self, cas):
        return [r for r in self.rows if cas in r.get("CAS Registry Numbers", "").split(";")]

    def search_by_name(self, name, exact=True):
        return [r for r in self.rows if name == r["ChEBI NAME"] or not exact and name in r["ChEBI NAME"]]

    def search_by_synonym(self, name, exact=True):
        return []


class CompTox:
    def __init__(self, *rows):
        self.rows = rows

    def _first(self, field, value):
        return next((r for r in self.rows if r.get(field) == value), None)

    def get_by_inchikey(self, inchikey):
        return self._first("INCHIKEY", inchikey)

    def get_by_smiles(self, smiles):
        return self._first("SMILES", smiles)

    def get_by_casrn(self, cas):
        return self._first("CASRN", cas)

    def get_by_alternate_casrn(self, cas):
        return None

    def get_by_dtxsid(self, dtxsid):
        return self._first("DTXSID", dtxsid)

    def search_by_name(self, name, exact=True, limit=None):
        names = [(r["PREFERRED_NAME"], r) for r in self.rows]
        return [r for known, r in names if name == known or not exact and name in known]


class PubChem:
    def __init__(self, *rows):
        self.rows = rows

    def _first(self, field, value):
        return next((r for r in self.rows if r.get(field) == value), None)

    def get_by_inchikey(self, inchikey):
        return self._first("inchikey", inchikey)

    def get_by_smiles(self, smiles):
        return self._first("smiles", smiles)

    def get_by_cas(self, cas):
        return next((r for r in self.rows if cas in r["cas_numbers"]), None)

    def search_by_name(self, name, exact=True, limit=None):
        return []


def chebi_row(name, smiles, cas="", molfile="", inchikey=None):
    return {"ChEBI NAME": name, "SMILES": smiles, "INCHIKEY": inchikey or key_of(smiles),
            "CAS Registry Numbers": cas, "molfile": molfile}


def comptox_row(name, smiles, cas, dtxsid="DTXSID1", inchikey=None):
    return {"PREFERRED_NAME": name, "SMILES": smiles, "INCHIKEY": inchikey or key_of(smiles),
            "CASRN": cas, "DTXSID": dtxsid}


def pubchem_row(name, smiles, *cas, inchikey=None):
    return {"cmpdname": name, "smiles": smiles, "inchikey": inchikey or key_of(smiles),
            "cas_numbers": list(cas)}


@pytest.fixture
def ask(no_installed_datasets):
    """Query stub sources and return the one row."""
    def run(kind, query, chebi=(), comptox=(), pubchem=(), **options):
        search = Search(kind, sources=["chebi", "comptox", "pubchem"], show_progress=False, **options)
        search._clients.update(
            chebi=Chebi(*chebi), comptox=CompTox(*comptox), pubchem=PubChem(*pubchem))
        return search.search(query).iloc[0]
    return run


class TestSmilesQueries:
    def test_the_spelling_does_not_matter(self, ask):
        row = ask("smiles", "c1ccccc1O",
                  comptox=[comptox_row("Phenol", "OC1=CC=CC=C1", "108-95-2", "DTXSID5021124")],
                  pubchem=[pubchem_row("Phenol", "C1=CC=C(C=C1)O", "108-95-2")])
        assert row["DTXSID"] == "DTXSID5021124" and row["n_source_support"] == 2

    def test_the_query_smiles_is_kept(self, ask):
        row = ask("smiles", "OCC", pubchem=[pubchem_row("ethanol", "CCO", "64-17-5")])
        assert row["SMILES"] == "OCC" and row["name"] == "ethanol"

    def test_a_smiles_without_an_inchikey_is_compared_as_text(self, ask):
        unreadable = "O=c1ncc(F)c(=O)n1"
        row = ask("smiles", unreadable, comptox=[
            comptox_row("fluorouracil", unreadable, "51-21-8", inchikey="GHASVSINZRGABV-UHFFFAOYSA-N")])
        assert row["name"] == "fluorouracil"

    def test_chebi_is_told_how_many_atoms_are_charged(self):
        search = Search("smiles", sources=["chebi"], show_progress=False)
        search._clients["chebi"] = chebi = Chebi()
        search._resolve_smiles("C[C@H]([NH3+])C(=O)[O-]")
        search._resolve_smiles("C[C@H](N)C(=O)O")
        assert chebi.asked == [("QNAYBMKLOCPYGJ-REOHCLBHSA-N", 2), ("QNAYBMKLOCPYGJ-REOHCLBHSA-N", 0)]


class TestCandidatesWithoutAnInchikey:
    def test_the_key_is_computed_from_the_structure(self):
        assert make_candidate("CACTUS", smiles="OCC")["InChIKey"] == ETHANOL_KEY

    def test_the_key_is_computed_from_the_inchi(self):
        inchi = "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3"
        assert make_candidate("ZeroPM", inchi=inchi)["InChIKey"] == ETHANOL_KEY

    def test_a_stated_key_is_kept(self):
        cand = make_candidate("CompTox", smiles="CC=CC", inchikey="IAQRGUVFOMOMEM-ONEGZZNKSA-N")
        assert cand["InChIKey"] == "IAQRGUVFOMOMEM-ONEGZZNKSA-N"
        assert cand["structure_inchikey"] == "IAQRGUVFOMOMEM-UHFFFAOYSA-N"

    def test_two_spellings_support_one_compound(self, ask):
        keyless = {**comptox_row("Ethanol", "OCC", "64-17-5"), "INCHIKEY": None}
        row = ask("cas", "64-17-5", comptox=[keyless], pubchem=[pubchem_row("ethanol", "CCO", "64-17-5")])
        assert row["n_clusters"] == 1 and row["n_source_support"] == 2


class TestPolymersSharingAnInchikey:
    MONOMER = "COCCOC(=O)C(C)=C"
    POLYMER = chebi_row("PEG methyl ether methacrylate", MONOMER, "26915-72-0", POLYMER_MOLFILE)

    @pytest.mark.parametrize("kind", ["inchikey", "smiles"])
    def test_the_polymer_does_not_name_the_molecule(self, ask, kind):
        query = self.MONOMER if kind == "smiles" else key_of(self.MONOMER)
        monomer = pubchem_row("2-Methoxyethyl methacrylate", self.MONOMER, "6976-93-8")
        monomer["synonyms"] = ["PEG methyl ether methacrylate copolymer", "PEG-MEM"]
        row = ask(kind, query, chebi=[self.POLYMER], pubchem=[monomer])
        assert (row["name"], row["CASRN"]) == ("2-Methoxyethyl methacrylate", "6976-93-8")
        assert row["n_source_support"] == 1

    @pytest.mark.parametrize("other", [
        pubchem_row("something else", MONOMER, "26915-72-0"),
        pubchem_row("PEG Methyl Ether Methacrylate", MONOMER, "1-1-1"),
    ], ids=["same CAS number", "same name"])
    def test_a_polymer_the_others_agree_with_is_kept(self, ask, other):
        row = ask("inchikey", key_of(self.MONOMER), chebi=[self.POLYMER], pubchem=[other])
        assert row["name"] == "PEG methyl ether methacrylate" and row["n_source_support"] == 2

    def test_a_polymer_alone_is_returned(self, ask):
        row = ask("inchikey", key_of(self.MONOMER), chebi=[self.POLYMER])
        assert row["CASRN"] == "26915-72-0"

    def test_a_polymer_found_by_its_cas_number_is_returned(self, ask):
        row = ask("cas", "26915-72-0", chebi=[self.POLYMER])
        assert row["name"] == "PEG methyl ether methacrylate"


class TestCompareStereo:
    @pytest.mark.parametrize("left, right, expected", [
        ("C[C@H](O)CC", "C[C@H](O)CC", "agree"),
        ("C[C@H](N)C(=O)O", "C[C@H]([NH3+])C(=O)[O-]", "agree"),
        ("C[C@H](N)C(=O)O", "C[C@H](N)C(=O)[O-]", "agree"),
        ("C[C@H](O)CC", "CC(O)CC", "incomplete"),
        ("C/C=C/C", "CC=CC", "incomplete"),
        ("C[C@H](O)[C@H](O)CC", "C[C@H](O)C(O)CC", "incomplete"),
        ("C[C@H](O)CC", "C[C@@H](O)CC", "contradictory"),
        ("C/C=C/C", "C/C=C\\C", "contradictory"),
        # Each states a centre the other leaves out, and neither contains the other.
        ("C[C@H](O)C(O)CC", "CC(O)[C@H](O)CC", "contradictory"),
        ("CCO", "[13CH3]CO", "contradictory"),
        # Alloxydim sodium: the two drawings are read back as different tautomers.
        (r"[Na+].CCC\C(=N/OCC=C)[C-]1C(=O)CC(C)(C)C(C(=O)OC)C1=O",
         "CCCC(=NOCC=C)[C-]1C(=O)CC(C(C1=O)C(=O)OC)(C)C.[Na+]", "incomplete"),
    ])
    def test_pairs(self, left, right, expected):
        forms = [exact_form(make_candidate("x", smiles=s)) for s in (left, right)]
        assert compare_stereo(*forms) == compare_stereo(*reversed(forms)) == expected

    @pytest.mark.parametrize("right, expected", [
        ("IAQRGUVFOMOMEM-UHFFFAOYSA-N", "incomplete"),
        ("IAQRGUVFOMOMEM-ARJAWSKDSA-N", "contradictory"),
    ])
    def test_keys_alone(self, right, expected):
        assert compare_stereo(("IAQRGUVFOMOMEM-ONEGZZNKSA-N", None), (right, None)) == expected

    @pytest.mark.parametrize("specific, general, expected", [
        ("C/C=C/C", "CC=CC", True),
        ("C/C=C/C/C=C/C", "C/C=C/CC=CC", True),
        ("[Na+].[O-]C(=O)/C=C/C", "[Na+].[O-]C(=O)C=CC", True),    # the layer ends in ";"
        ("CC=CC", "C/C=C/C", False),
        ("C/C=C/C", "C/C=C\\C", False),
        ("C[C@H](O)/C=C/C", "CC(O)C=CC", False),
        ("C[C@H](O)CC", "CC(O)CC", False),
    ])
    def test_only_double_bonds(self, specific, general, expected):
        forms = [exact_form(make_candidate("x", smiles=s)) for s in (specific, general)]
        assert adds_only_double_bonds(*forms) is expected


class TestStereoColumns:
    CAS = "79-33-4"
    LEFT, RIGHT, FLAT = "C[C@H](O)C(=O)O", "C[C@@H](O)C(=O)O", "CC(O)C(=O)O"

    def lactic(self, ask, chebi, comptox):
        return ask("cas", self.CAS, chebi=[chebi_row("lactic acid", chebi, self.CAS)],
                   comptox=[comptox_row("Lactic acid", comptox, self.CAS)])

    def test_columns_are_in_the_output(self):
        assert {"stereo_agreement", "stereo_alternatives"} <= set(OUTPUT_COLUMNS)

    def test_agree(self, ask):
        row = self.lactic(ask, self.LEFT, self.LEFT)
        assert row["stereo_agreement"] == "agree" and row["stereo_alternatives"] is None

    @pytest.mark.parametrize("other, expected", [(FLAT, "incomplete"), (RIGHT, "contradictory")])
    def test_the_other_form_and_its_source_are_listed(self, ask, other, expected):
        row = self.lactic(ask, self.LEFT, other)
        assert row["stereo_agreement"] == expected
        assert row["stereo_alternatives"] == {key_of(other): ["CompTox"]}
        assert row["InChIKey"] == key_of(self.LEFT)
        assert row["conflict"] == (expected == "contradictory")

    def test_one_source_has_nothing_to_agree_with(self, ask):
        row = ask("cas", self.CAS, chebi=[chebi_row("lactic acid", self.LEFT, self.CAS)])
        assert row["stereo_agreement"] is None


class TestSeveralEntriesForOneCasNumber:
    S_FORM, FLAT = "O[C@H](C(=O)O)c1ccccc1", "OC(C(=O)O)c1ccccc1"

    def test_the_entry_the_other_sources_give_is_used(self, ask):
        row = ask("cas", "90-64-2",
                  chebi=[chebi_row("(S)-mandelic acid", self.S_FORM, "17199-29-0;90-64-2"),
                         chebi_row("mandelic acid", self.FLAT, "90-64-2")],
                  comptox=[comptox_row("Mandelic acid", self.FLAT, "90-64-2")])
        assert row["name"] == "mandelic acid" and row["stereo_agreement"] == "agree"

    def test_the_first_entry_is_used_when_no_source_has_any_of_them(self, ask):
        row = ask("cas", "90-64-2",
                  chebi=[chebi_row("(S)-mandelic acid", self.S_FORM, "90-64-2"),
                         chebi_row("mandelic acid", self.FLAT, "90-64-2")])
        assert row["name"] == "(S)-mandelic acid"

    def test_known_double_bonds_are_not_given_up(self, ask):
        row = ask("cas", "107-01-7",
                  chebi=[chebi_row("trans-2-butene", "C/C=C/C", "107-01-7"),
                         chebi_row("2-butene", "CC=CC", "107-01-7")],
                  comptox=[comptox_row("2-Butene", "CC=CC", "107-01-7")])
        assert row["name"] == "trans-2-butene" and row["stereo_agreement"] == "incomplete"

    def test_a_dtxsid_query_chooses_the_same_entry(self, ask):
        row = ask("dtxsid", "DTXSID9",
                  chebi=[chebi_row("(S)-mandelic acid", self.S_FORM, "90-64-2"),
                         chebi_row("mandelic acid", self.FLAT, "90-64-2")],
                  comptox=[comptox_row("Mandelic acid", self.FLAT, "90-64-2", "DTXSID9")])
        assert row["name"] == "mandelic acid" and row["stereo_agreement"] == "agree"


class TestStructureAgainstItsOwnKey:
    TRANS_KEY = "IAQRGUVFOMOMEM-ONEGZZNKSA-N"

    @pytest.mark.parametrize("smiles, inchikey, expected", [
        ("C/C=C/C", TRANS_KEY, True),
        ("CC=CC", TRANS_KEY, False),
        ("C/C=C\\C", TRANS_KEY, False),
        ("C/C=C/C", "IAQRGUVFOMOMEM-UHFFFAOYSA-N", True),
    ])
    def test_stereo_is_compared(self, smiles, inchikey, expected):
        assert identity_consistent(smiles, inchikey) is expected

    def test_a_source_with_the_right_structure_is_preferred(self, ask):
        row = ask("inchikey", self.TRANS_KEY,
                  comptox=[comptox_row("2-Butene", "CC=CC", "624-64-6", inchikey=self.TRANS_KEY)],
                  pubchem=[pubchem_row("trans-2-Butene", "C/C=C/C", "624-64-6")])
        assert row["InChIKey"] == self.TRANS_KEY and row["source"] == "PubChemID"
        assert row["identity_consistent"] and row["DTXSID"] == "DTXSID1"

    def test_a_wrong_structure_is_reported_when_there_is_no_other(self, ask):
        row = ask("inchikey", self.TRANS_KEY,
                  comptox=[comptox_row("2-Butene", "CC=CC", "624-64-6", inchikey=self.TRANS_KEY)])
        assert not row["identity_consistent"] and row["source_inchikey"] == self.TRANS_KEY


# ── The installed databases ──────────────────────────────────────────────────

SOURCES = ["chebi", "comptox", "pubchem"]
needs_databases = pytest.mark.skipif(
    not all(map(is_present, SOURCES)), reason="needs the ChEBI, CompTox and PubChemID datasets")

SOLVENTS_AND_MONOMERS = """
67-56-1 64-17-5 71-23-8 67-63-0 71-36-3 78-83-1 78-92-2 75-65-0 107-21-1 57-55-6
56-81-5 109-86-4 110-80-5 111-46-6 67-64-1 78-93-3 108-10-1 108-94-1 75-07-0 50-00-0
64-19-7 141-78-6 123-86-4 60-29-7 109-99-9 123-91-1 1634-04-4 75-05-8 68-12-2 127-19-5
67-68-5 872-50-4 110-86-1 110-54-3 142-82-5 110-82-7 71-43-2 108-88-3 100-41-4 95-47-6
108-90-7 75-09-2 67-66-3 56-23-5 107-06-2 79-01-6 127-18-4 100-42-5 75-01-4 79-06-1
107-13-1 80-62-6 108-05-4 75-21-8 107-51-7 57-13-6
""".split()

AMINO_ACIDS = """
56-41-7 74-79-3 70-47-3 56-84-8 52-90-4 56-85-9 56-86-0 56-40-6 71-00-1 73-32-5
61-90-5 56-87-1 63-68-3 63-91-2 147-85-3 56-45-1 72-19-5 73-22-3 60-18-4 72-18-4
""".split()


@pytest.fixture(scope="module")
def search():
    """``search(kind)``: one Search per identifier type, sharing the clients."""
    logging.getLogger("provesid").setLevel(logging.ERROR)    # one warning per mismatch
    first = Search("cas", sources=SOURCES, show_progress=False)
    first._ensure_clients()
    searches = {"cas": first}

    def get(kind):
        if kind not in searches:
            searches[kind] = Search(kind, sources=SOURCES, show_progress=False)
            searches[kind]._clients.update({key: first._clients[key] for key in SOURCES})
        return searches[kind]

    yield get
    logging.getLogger("provesid").setLevel(logging.NOTSET)
    first.close()


def sample(search, source, n=500):
    """``n`` random compounds of one database as (InChIKey, SMILES, CAS number).

    Only records whose SMILES gives the InChIKey they state: a round trip
    cannot be asked of the others.
    """
    rng = random.Random(20261231)
    client = search("cas")._clients[source]
    if source == "chebi":
        keys = list(client.index["inchikey_to_ids"])
        rng.shuffle(keys)
        rows = (client.search_by_inchikey(key) for key in keys)
        rows = ((r["INCHIKEY"], r.get("SMILES"), r.get("CAS Registry Numbers", "").split(";")[0])
                for r in rows)
    else:
        table, columns = {
            "comptox": ("chemicals", "INCHIKEY, SMILES, CASRN"),
            "pubchem": ("compounds", "inchikey, smiles, NULL"),
        }[source]
        ids = [row[0] for row in client.conn.execute(f"SELECT rowid FROM {table}")]
        rows = (
            tuple(client.conn.execute(
                f"SELECT {columns} FROM {table} WHERE rowid = ?", (rowid,)).fetchone())
            for rowid in rng.sample(ids, 4 * n)
        )
    found = []
    for key, smiles, cas in rows:
        if key and smiles and "*" not in smiles and key_of(smiles) == key:
            found.append((key, smiles, cas))
            if len(found) == n:
                break
    assert len(found) == n
    return found


@needs_databases
@pytest.mark.parametrize("source, display", [
    ("chebi", "ChEBI"), ("comptox", "CompTox"), ("pubchem", "PubChemID")])
def test_round_trip(search, source, display):
    """A compound is found again in its own database, whichever way it is asked for."""
    compounds = sample(search, source)
    keys = [key for key, _, _ in compounds]
    mols = [Chem.MolFromSmiles(smiles) for _, smiles, _ in compounds]
    queries = {
        "inchikey": keys,
        "smiles": [Chem.MolToSmiles(mol) for mol in mols],
        "inchi": [Chem.MolToInchi(mol) for mol in mols],
    }
    for kind, values in queries.items():
        found = search(kind).search(values)
        lost = [
            value for value, key, row_key, details in
            zip(values, keys, found["InChIKey"], found["source_details"])
            if row_key != key or not details[display]["found"]
        ]
        # ChEBI's polymers are left out where another source has the molecule.
        assert len(lost) <= 3, f"{kind}: {len(lost)} of {len(values)} lost, e.g. {lost[:3]}"


@needs_databases
@pytest.mark.parametrize("numbers", [SOLVENTS_AND_MONOMERS, AMINO_ACIDS],
                         ids=["solvents and monomers", "amino acids"])
def test_common_compounds_are_the_same_by_every_identifier(search, numbers):
    by_cas = search("cas").search(numbers)
    assert by_cas["CASRN"].tolist() == numbers
    for kind, values in {
        "inchikey": by_cas["InChIKey"].tolist(),
        "smiles": by_cas["canonical_smiles"].tolist(),
    }.items():
        found = search(kind).search(values)
        assert found["CASRN"].tolist() == numbers, kind
        assert found["name"].tolist() == by_cas["name"].tolist(), kind


@needs_databases
@pytest.mark.parametrize("smiles, cas", [
    ("O[C@H](C(=O)O)c1ccccc1", "17199-29-0"),          # (S)-mandelic acid
    ("O[C@@H](C(=O)O)c1ccccc1", "611-71-2"),           # (R)-mandelic acid
    ("OC(C(=O)O)c1ccccc1", "90-64-2"),                 # the racemate
    ("Oc1ccc(/C=C/c2cc(O)cc(O)c2)cc1", "501-36-0"),    # trans-resveratrol
])
def test_a_structure_query_returns_that_exact_form(search, smiles, cas):
    key = key_of(smiles)
    for kind, query in (("smiles", smiles), ("inchikey", key)):
        row = search(kind).search(query).iloc[0]
        assert (row["InChIKey"], row["CASRN"]) == (key, cas), kind


@needs_databases
@pytest.mark.parametrize("cas, smiles", [
    ("90-64-2", "OC(C(=O)O)c1ccccc1"),
    ("501-36-0", "Oc1ccc(/C=C/c2cc(O)cc(O)c2)cc1"),
])
def test_the_chebi_entry_the_other_sources_agree_with_is_used(search, cas, smiles):
    if len(search("cas")._clients["chebi"].search_by_cas(cas)) < 2:
        pytest.skip("this ChEBI release has one entry for the number")
    row = search("cas").search(cas).iloc[0]
    assert row["InChIKey"] == key_of(smiles) and row["stereo_agreement"] == "agree"
