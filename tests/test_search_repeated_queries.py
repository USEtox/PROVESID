"""A value that occurs several times in one ``search`` call is looked up once.

The rows must come out as if each had been searched on its own: ranking fills
its candidates in, ``validate`` checks each row against its own reference
values, and the input's extra columns belong to their own rows. Offline, on a
stub of PubChemID.
"""

import numpy as np
import pandas as pd
import pytest

from provesid.search import Search

pytestmark = pytest.mark.unit

_ROWS = {
    "50-78-2": {"cid": 2244, "smiles": "CC(=O)OC1=CC=CC=C1C(=O)O", "cmpdname": "aspirin",
                "mw": 180.16, "mf": "C9H8O4", "cas_numbers": ["50-78-2"]},
    "64-17-5": {"cid": 702, "smiles": "CCO", "cmpdname": "ethanol",
                "mw": 46.07, "mf": "C2H6O", "cas_numbers": ["64-17-5"]},
}


class _Counting:
    """A PubChemID that knows two compounds by CAS number and counts the asking."""

    def __init__(self):
        self.asked = []

    def get_by_cas(self, cas):
        self.asked.append(cas)
        return dict(_ROWS[cas]) if cas in _ROWS else None

    def __getattr__(self, method):
        return lambda *args, **kwargs: None


@pytest.fixture
def make_search(no_installed_datasets):
    def make(**kwargs):
        stub = _Counting()
        return Search("cas", show_progress=False, sources="pubchem", pubchem=stub, **kwargs), stub
    return make


QUERIES = ["50-78-2", "64-17-5", "50-78-2", "0-00-0", "50-78-2", "0-00-0"]


def test_each_distinct_value_is_looked_up_once(make_search):
    search, stub = make_search()
    result = search.search(QUERIES)
    assert stub.asked == ["50-78-2", "64-17-5", "0-00-0"]
    assert result["query"].tolist() == QUERIES
    assert result["name"].fillna("").tolist() == [
        "aspirin", "ethanol", "aspirin", "", "aspirin", ""]


@pytest.mark.parametrize("options", [{}, {"n_hits": "all"}, {"return_alternatives": True}])
def test_the_rows_equal_those_of_separate_searches(make_search, options):
    together = make_search(**options)[0].search(QUERIES)
    apart = pd.concat([make_search(**options)[0].search(q) for q in QUERIES], ignore_index=True)
    assert together.astype(str).equals(apart.astype(str))


def test_rows_do_not_share_their_details(make_search):
    result = make_search()[0].search(["50-78-2", "50-78-2"])
    result.loc[0, "source_details"]["edited"] = True
    assert "edited" not in result.loc[1, "source_details"]


def test_each_row_is_validated_against_its_own_reference(make_search):
    """The same number twice, once with a molecular weight that rules it out."""
    table = pd.DataFrame({"CAS": ["50-78-2"] * 3, "MW": [180.2, 500.0, 180.1],
                          "batch": ["a", "b", "c"]})
    search, stub = make_search(validate={"mw": "MW"})
    result = search.search(table, column="CAS")
    assert stub.asked == ["50-78-2"]
    assert result["name"].fillna("").tolist() == ["aspirin", "", "aspirin"]
    assert result["batch"].tolist() == ["a", "b", "c"]


def test_nothing_is_kept_between_calls(make_search):
    search, stub = make_search()
    search.search(["50-78-2", "50-78-2"])
    search.search("50-78-2")
    assert stub.asked == ["50-78-2", "50-78-2"]


# --- S-9: empty cells -------------------------------------------------------

EMPTY = [None, float("nan"), "", "  ", pd.NA, "nan"]


def test_an_empty_value_has_a_row_and_is_not_searched(make_search):
    """None and NaN were searched as the words "None" and "nan"."""
    search, stub = make_search()
    result = search.search(["50-78-2", *EMPTY])
    assert stub.asked == ["50-78-2"]
    assert len(result) == 1 + len(EMPTY)
    assert result["query"].isna().tolist() == [False] + [True] * len(EMPTY)
    assert result["InChIKey"].notna().tolist() == [True] + [False] * len(EMPTY)
    assert set(result["foundby"]) == {"CASRN"}


def test_an_empty_value_is_not_asked_online(no_installed_datasets, monkeypatch):
    search = Search("cas", show_progress=False, sources="pubchem", pubchem=_Counting(),
                    online_fallback=True)
    monkeypatch.setattr(search, "_online_pool", lambda *a: pytest.fail("asked online"))
    assert search.search([None])["InChIKey"].isna().all()


def test_empty_cells_of_a_table_keep_their_rows(make_search, tmp_path):
    table = pd.DataFrame({"CAS": ["50-78-2", None, float("nan")], "batch": ["a", "b", "c"]})
    path = tmp_path / "table.csv"
    table.to_csv(path, index=False)
    for source in (table, path):
        search, stub = make_search()
        result = search.search(source, column="CAS")
        assert stub.asked == ["50-78-2"]
        assert result["batch"].tolist() == ["a", "b", "c"]


@pytest.mark.parametrize("container", [tuple, pd.Series, pd.Index, np.array])
def test_any_sequence_is_a_list_of_queries(make_search, container):
    """A Series was searched as one query: its printed form."""
    result = make_search()[0].search(container(["50-78-2", "64-17-5"]))
    assert result["query"].tolist() == ["50-78-2", "64-17-5"]
