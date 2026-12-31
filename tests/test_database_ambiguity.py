"""One identifier, several substances: nothing is dropped or hidden.

On small databases with the real schemas. Z-1, Z-2 and D-2 refer to
``opus_audit.md``.
"""

import sqlite3

import numpy as np
import pytest

from provesid.pubchem_id import PubChemID
from provesid.zeropm import ZeroPM

pytestmark = pytest.mark.unit

ETHANOL = (30, "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3", "LFQSCWFLJHTTHZ-UHFFFAOYSA-N")
METHANOL = (20, "InChI=1S/CH4O/c1-2/h2H,1H3", "OKKJLVBELUTLKV-UHFFFAOYSA-N")
WATER = (10, "InChI=1S/H2O/h1H2", "XLYOFNOQVPJJNP-UHFFFAOYSA-N")


@pytest.fixture
def zeropm(tmp_path):
    """
    Queries 1 and 2 are two CAS numbers of ethanol. Three services rank ethanol
    first for query 1, and one ranks water first. Query 3 is a tie of one
    service each, query 4 finds methanol only.
    """
    path = tmp_path / "zeropm.sqlite"
    conn = sqlite3.connect(path)
    conn.executescript("""
        CREATE TABLE api_ready_query (query_id INTEGER PRIMARY KEY, query TEXT, type TEXT);
        CREATE TABLE substances (inchi_id INTEGER PRIMARY KEY, inchi TEXT, inchikey TEXT);
        CREATE TABLE api_results (query_id INTEGER, api_id INTEGER, inchi_id INTEGER, rank INTEGER);
        CREATE TABLE zeropm_chemicals (zeropm_id INTEGER PRIMARY KEY, inchi_id INTEGER);
        CREATE TABLE inventories (inventory_id INTEGER PRIMARY KEY, identifier TEXT, source_id INTEGER);
        CREATE TABLE inventory_summary (inventory_id INTEGER, query_id INTEGER);
        CREATE TABLE sources (source_id INTEGER PRIMARY KEY, source_name TEXT);
        CREATE TABLE pm_probabilities (
            inchi_id INTEGER, probability_of_not_p REAL, probability_of_p_or_vp REAL,
            probability_of_p REAL, probability_of_vp REAL, probability_of_not_m REAL,
            probability_of_m_or_vm REAL, probability_of_m REAL, probability_of_vm REAL, n INTEGER);
        INSERT INTO api_ready_query VALUES
            (1, '64-17-5', 'CAS Registry Number'), (2, '8000-16-6', 'CAS Registry Number'),
            (3, '1-11-1', 'CAS Registry Number'), (4, '67-56-1', 'CAS Registry Number'),
            (5, 'spirit', 'chemical name'), (6, '2-22-2', 'CAS Registry Number');
        INSERT INTO api_results VALUES
            (1, 4, 10, 1), (1, 1, 30, 1), (1, 2, 30, 1), (1, 3, 30, 1), (1, 1, 20, 2),
            (2, 1, 30, 1), (3, 1, 30, 1), (3, 2, 10, 1), (4, 1, 20, 1),
            (5, 4, 10, 1), (5, 1, 30, 1), (5, 2, 30, 1),
            (6, 1, 30, 1), (6, 2, 10, 1), (6, 3, 30, 2);
        INSERT INTO zeropm_chemicals VALUES (7, 20);   -- assessed, nothing published
        INSERT INTO pm_probabilities VALUES            -- published, no zeropm_id
            (30, 0.7, 0.3, 0.2, 0.1, 0.1, 0.2, 0.7, 0.9, 5),
            (NULL, 0.5, 0.5, 0.5, 0, 0, 0, 1, 1, 1);
    """)
    conn.executemany("INSERT INTO substances VALUES (?, ?, ?)", [ETHANOL, METHANOL, WATER])
    conn.commit()
    conn.close()
    with ZeroPM(db_path=str(path)) as database:
        yield database


# --- Z-1 -------------------------------------------------------------------

def test_a_batch_has_the_substances_the_single_lookup_has(zeropm):
    """Ethanol has probabilities but no zeropm_id, and had no row."""
    table = zeropm.batch_get_pm_probabilities(inchi_id_list=[30, 20, 10])
    assert table["inchi_id"].tolist() == [30, 20]
    assert table.loc[0, "probability_of_vm"] == zeropm.get_pm_probabilities(inchi_id=30)["probability_of_vm"] == 0.7
    assert np.isnan(table.loc[1, "probability_of_p"])


def test_two_cas_numbers_of_one_substance_have_a_row_each(zeropm):
    """Only the last one was left."""
    table = zeropm.batch_get_pm_probabilities(
        cas_list=["67-56-1", "8000-16-6", "64-17-5", "0-00-0", "64-17-5"])
    assert table["cas"].tolist() == ["67-56-1", "8000-16-6", "64-17-5"]
    assert table["inchi_id"].tolist() == [20, 30, 30]
    assert table["n_top_matches"].tolist() == [1, 1, 2]


def test_a_batch_takes_numpy_ids_and_more_than_one_statement_holds(zeropm):
    ids = np.arange(30, 1500)
    assert zeropm.batch_get_pm_probabilities(inchi_id_list=ids[::-1])["inchi_id"].tolist() == [30]
    assert zeropm.batch_get_pm_probabilities(cas_list=[]).empty


# --- Z-2 -------------------------------------------------------------------

def test_the_substance_most_services_gave_comes_first(zeropm):
    """Water has the lower inchi_id and is stored first."""
    assert zeropm.get_inchi_id(1) == ([30, 10, 20], [1, 1, 2])
    assert zeropm.get_smiles_from_cas("64-17-5") == "CCO"


def test_a_tie_can_be_seen(zeropm):
    assert [(m["inchikey"], m["n_services"]) for m in zeropm.get_top_matches(cas="64-17-5")] == [
        (ETHANOL[2], 3), (WATER[2], 1)]
    assert [m["inchi_id"] for m in zeropm.get_top_matches(name="spirit")] == [30, 10]
    # One service each: the lower inchi_id, whatever the order of the file.
    assert [m["inchi_id"] for m in zeropm.get_top_matches(cas="1-11-1")] == [10, 30]
    # The same, but a third service gave the other one at rank 2.
    assert [m["inchi_id"] for m in zeropm.get_top_matches(cas="2-22-2")] == [30, 10]
    assert len(zeropm.get_top_matches(cas="67-56-1")) == 1
    assert zeropm.get_top_matches(cas="0-00-0") == []
    with pytest.raises(ValueError):
        zeropm.get_top_matches()


def test_the_tables_count_services_and_ties(zeropm):
    by_cas = zeropm.get_id_table_from_cas("64-17-5")
    assert by_cas[["inchi_id", "rank", "n_services", "n_at_rank"]].values.tolist() == [
        [30, 1, 3, 2], [10, 1, 1, 2], [20, 2, 1, 1]]
    by_name = zeropm.get_id_table_from_name("spirit").drop_duplicates("inchi_id")
    assert by_name[["inchi_id", "n_services", "n_at_rank"]].values.tolist() == [[30, 2, 2], [10, 1, 2]]
    empty = zeropm.batch_get_id_table_from_cas(["0-00-0"])
    assert list(empty.columns) == list(by_cas.columns)
    assert list(zeropm.batch_get_id_table_from_name(["none"]).columns) == list(by_name.columns)


# --- D-2 -------------------------------------------------------------------

def test_every_compound_of_a_cas_number(tmp_path):
    path = tmp_path / "pubchem_id.db"
    conn = sqlite3.connect(path)
    conn.executescript("""
        CREATE TABLE compounds (
            cid INTEGER PRIMARY KEY, cmpdname TEXT, mf TEXT, inchi TEXT,
            smiles TEXT, inchikey TEXT, iupacname TEXT, mw REAL,
            exactmass REAL, cidcdate TEXT);
        CREATE TABLE cas_numbers (id INTEGER PRIMARY KEY, cid INTEGER, cas TEXT);
        CREATE TABLE synonyms (id INTEGER PRIMARY KEY, cid INTEGER, synonym TEXT);
        INSERT INTO compounds (cid, cmpdname) VALUES (9, 'racemate'), (5, 'enantiomer');
        INSERT INTO cas_numbers (cid, cas) VALUES
            (9, '90-64-2'), (5, '90-64-2'), (9, '90-64-2'), (404, '90-64-2');
    """)
    conn.commit()
    conn.close()
    with PubChemID(db_path=str(path), auto_download=False) as db:
        assert [r["cmpdname"] for r in db.get_all_by_cas("90-64-2")] == ["racemate", "enantiomer"]
        assert db.get_by_cas("90-64-2") == db.get_all_by_cas("90-64-2")[0]
        assert db.get_all_by_cas("0-00-0") == []
        assert db.get_by_cas("0-00-0") is None
