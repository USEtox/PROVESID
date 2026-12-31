"""Unit tests for provesid.search — Search class and related utilities.

Follows the mock-based pattern from test_tools.py: offline source classes are
replaced with lightweight stubs so tests run without real database files.

Run with::

    uv run pytest tests/test_search.py -v
"""

from __future__ import annotations

import pandas as pd
import pytest

import provesid.search as search_module
from provesid.search import (
    OUTPUT_COLUMNS,
    Search,
    _any_candidate,
    normalize_structure,
    strip_salts,
)


# ─────────────────────────────────────────────────────────────────────────────
# Stub source classes (no real database access)
# ─────────────────────────────────────────────────────────────────────────────

class _ChebiStub:
    """Minimal ChebiSDF stub.  Returns canned data or empty results."""

    def __init__(self, row=None, rows=None):
        self._row = row
        self._rows = rows or ([] if row is None else [row])

    def search_by_cas(self, cas):
        return self._rows

    def search_by_name(self, name, exact=True):
        return self._rows

    def search_by_synonym(self, name, exact=True):
        return self._rows

    def search_by_inchikey(self, inchikey, charged_atoms=0):
        return self._row

    def search_by_inchi(self, inchi):
        return self._row

    def search_by_formula(self, formula):
        return self._rows


class _CompToxStub:
    """Minimal CompToxID stub."""

    def __init__(self, row=None, rows=None):
        self._row = row
        self._rows = rows or ([] if row is None else [row])

    def get_by_casrn(self, cas):
        return self._row

    def get_by_alternate_casrn(self, cas):
        return None

    def get_by_inchikey(self, ik):
        return self._row

    def get_by_smiles(self, smiles):
        return self._row

    def get_by_name(self, name):
        return self._row

    def search_by_name(self, name, exact=False, limit=10):
        return self._rows

    def get_by_dtxsid(self, dtxsid):
        return self._row

    def search_by_formula(self, formula, limit=100):
        return self._rows


class _PubChemStub:
    """Minimal PubChemID stub."""

    def __init__(self, row=None, rows=None):
        self._row = row
        self._rows = rows or ([] if row is None else [row])

    def get_by_cas(self, cas):
        return self._row

    def get_by_inchikey(self, ik):
        return self._row

    def get_by_smiles(self, smiles):
        return self._row

    def get_by_inchi(self, inchi):
        return self._row

    def search_by_name(self, name, exact=False, limit=10):
        return self._rows

    def search_by_formula(self, formula, limit=100):
        return self._rows


class _ZeroPMStub:
    """Minimal ZeroPM stub."""

    def __init__(self, table=None, cas_list=None):
        self._table = table if table is not None else pd.DataFrame()
        self._cas_list = cas_list or []

    def get_id_table_from_cas(self, cas):
        return self._table

    def get_id_table_from_name(self, name):
        return self._table

    def get_id_table_from_inchikey(self, ik):
        return self._table

    def get_id_table_from_inchi(self, inchi):
        return self._table

    def get_cas_from_smiles(self, smiles):
        return self._cas_list

    def get_cas_from_formula(self, formula):
        return self._cas_list

    def query_similar_name(self, name, number_of_results=5, score_cutoff=80):
        return self._table

    def match_similar_name(self, name, number_of_results=5, score_cutoff=80, scorer=None):
        return []

    def get_id_table_from_similar_name(self, name, number_of_results=5, score_cutoff=80):
        """Mimic the real method, which annotates the table with what matched."""
        if self._table.empty:
            return None
        table = self._table.copy()
        table["matched_name"] = name
        table["match_score"] = 100.0
        return table


class _ChEMBLStub:
    """Minimal CheMBL stub."""

    def __init__(self, compound=None, props=None):
        self._compound = compound
        self._props = props or {}

    def search_by_smiles(self, smiles):
        return self._compound

    def search_by_name(self, name, limit=100, exact=False):
        return [self._compound] if self._compound else []

    def search_by_inchikey(self, ik):
        return self._compound

    def get_properties(self, molregno):
        return self._props


# ─────────────────────────────────────────────────────────────────────────────
# Canned compound records
# ─────────────────────────────────────────────────────────────────────────────

_ASPIRIN_CHEBI = {
    "ChEBI NAME": "aspirin",
    "FORMULA": "C9H8O4",
    "SMILES": "CC(=O)Oc1ccccc1C(=O)O",
    "INCHI": "InChI=1S/C9H8O4/c1-6(10)13-8-5-3-2-4-7(8)9(11)12/h2-5H,1H3,(H,11,12)",
    "INCHIKEY": "BSYNRYMUTXBXSQ-UHFFFAOYSA-N",
    "SYNONYM": ["Acetylsalicylic acid", "2-acetoxybenzoic acid"],
}

_ASPIRIN_COMPTOX = {
    "PREFERRED_NAME": "Aspirin",
    "IUPAC_NAME": "2-(acetyloxy)benzoic acid",
    "MOLECULAR_FORMULA": "C9H8O4",
    "SMILES": "CC(=O)Oc1ccccc1C(=O)O",
    "INCHI": "InChI=1S/C9H8O4/c1-6(10)13-8-5-3-2-4-7(8)9(11)12/h2-5H,1H3,(H,11,12)",
    "INCHIKEY": "BSYNRYMUTXBXSQ-UHFFFAOYSA-N",
    "DTXSID": "DTXSID2021735",
    "CASRN": "50-78-2",
    "identifiers": "50-78-2; Acetylsalicylic acid",
    "AVERAGE_MASS": 180.16,
}

_ASPIRIN_PUBCHEM = {
    "cmpdname": "Aspirin",
    "iupacname": "2-(acetyloxy)benzoic acid",
    "mf": "C9H8O4",
    "smiles": "CC(=O)Oc1ccccc1C(=O)O",
    "inchi": "InChI=1S/C9H8O4/c1-6(10)13-8-5-3-2-4-7(8)9(11)12/h2-5H,1H3,(H,11,12)",
    "inchikey": "BSYNRYMUTXBXSQ-UHFFFAOYSA-N",
    "synonyms": ["Aspirin", "Acetylsalicylic acid"],
    "cas_numbers": ["50-78-2"],
    "mw": 180.16,
}

_ASPIRIN_ZEROPM = pd.DataFrame(
    {
        "cas": ["50-78-2"],
        "inchi": ["InChI=1S/C9H8O4/c1-6(10)13-8-5-3-2-4-7(8)9(11)12/h2-5H,1H3,(H,11,12)"],
        "inchikey": ["BSYNRYMUTXBXSQ-UHFFFAOYSA-N"],
        "rank": [1],
        "name": ["aspirin"],
    }
)

_ASPIRIN_CHEMBL = {
    "molregno": 1,
    "pref_name": "ASPIRIN",
    "canonical_smiles": "CC(=O)Oc1ccccc1C(=O)O",
    "standard_inchi": "InChI=1S/C9H8O4",
    "standard_inchi_key": "BSYNRYMUTXBXSQ-UHFFFAOYSA-N",
    "synonyms": [],
}


def _make_search(**clients) -> Search:
    """Build a Search("cas") instance injecting the given stub clients.

    ZeroPM is not one of the sources Search targets by default, so it is wired
    in (and opted into) only when a ``zeropm`` stub is passed explicitly.
    """
    zeropm = clients.get("zeropm")
    return Search(
        "cas",
        show_progress=False,
        sources="all" if zeropm is not None else None,
        chebi=clients.get("chebi", _ChebiStub()),
        comptox=clients.get("comptox", _CompToxStub()),
        pubchem=clients.get("pubchem", _PubChemStub()),
        zeropm=zeropm,
        chembl=clients.get("chembl", _ChEMBLStub()),
    )


# ─────────────────────────────────────────────────────────────────────────────
# normalize_structure
# ─────────────────────────────────────────────────────────────────────────────

class TestNormalizeStructure:
    def test_canonical_smiles_produced(self):
        rec = normalize_structure("c1ccccc1")
        assert rec["canonical_smiles"] is not None
        assert "c" in rec["canonical_smiles"] or "C" in rec["canonical_smiles"]

    def test_kekulized_smiles_produced(self):
        rec = normalize_structure("c1ccccc1")
        assert rec["kekulized_smiles"] is not None
        # Kekulized benzene uses uppercase C=C
        assert "C" in rec["kekulized_smiles"]

    def test_inchikey_produced(self):
        rec = normalize_structure("CC(=O)Oc1ccccc1C(=O)O")
        assert rec["inchikey"] == "BSYNRYMUTXBXSQ-UHFFFAOYSA-N"

    def test_inchi_produced(self):
        rec = normalize_structure("CC(=O)Oc1ccccc1C(=O)O")
        assert rec["inchi"] is not None
        assert rec["inchi"].startswith("InChI=")

    def test_mol_weight_produced(self):
        rec = normalize_structure("CC(=O)Oc1ccccc1C(=O)O")
        assert rec["mol_weight"] is not None
        assert 179 < rec["mol_weight"] < 182

    def test_invalid_smiles_returns_none_fields(self):
        rec = normalize_structure("this-is-not-a-smiles!!!")
        assert rec["canonical_smiles"] is None
        assert rec["inchikey"] is None

    def test_none_input_returns_empty(self):
        rec = normalize_structure(None)
        assert rec["canonical_smiles"] is None

    def test_empty_string_returns_empty(self):
        rec = normalize_structure("")
        assert rec["canonical_smiles"] is None


# ─────────────────────────────────────────────────────────────────────────────
# strip_salts
# ─────────────────────────────────────────────────────────────────────────────

class TestStripSalts:
    def test_nacl_salt_removed(self):
        result = strip_salts("[Na+].[Cl-].CC(=O)O")
        # Parent should be acetic acid
        assert result is not None
        norm = normalize_structure(result)
        # Acetic acid canonical SMILES
        assert norm["inchikey"] is not None

    def test_largest_fragment_selected(self):
        # Two fragments: ethanol (larger) and water (smaller)
        result = strip_salts("CCO.O")
        assert result is not None
        norm = normalize_structure(result)
        assert norm["mol_weight"] is not None
        # Should keep ethanol (~46 Da), not water (~18 Da)
        assert norm["mol_weight"] > 30

    def test_single_fragment_unchanged(self):
        smiles = "CC(=O)Oc1ccccc1C(=O)O"
        result = strip_salts(smiles)
        assert result is not None

    def test_none_input_returns_none(self):
        result = strip_salts(None)
        assert result is None

    def test_extra_smarts_applied(self):
        # Extra SMARTS "[Na]" should strip sodium
        result = strip_salts("[Na]CC(=O)O", extra_smarts=["[Na]"])
        assert result is not None


# ─────────────────────────────────────────────────────────────────────────────
# Search initialisation
# ─────────────────────────────────────────────────────────────────────────────

class TestSearchInit:
    def test_default_identifier_type(self):
        s = Search(show_progress=False)
        assert s.identifier_type == "cas"

    def test_custom_identifier_type(self):
        s = Search("smiles", show_progress=False)
        assert s.identifier_type == "smiles"

    def test_invalid_identifier_type_raises(self):
        with pytest.raises(ValueError, match="identifier_type must be one of"):
            Search("invalid_type")

    def test_one_injected_client_leaves_the_others_to_be_built(self, monkeypatch):
        # Passing one client used to mark all five as initialised, so the
        # other four were never built and the search ran on one source.
        built = []

        class _Built:
            def __init__(self, **kwargs):
                built.append(type(self).__name__)

            def close(self):
                pass

        for name in ("ChebiSDF", "CompToxID", "PubChemID", "CheMBL", "ZeroPM"):
            monkeypatch.setattr(search_module, name, type(name, (_Built,), {}))
        chembl = _ChEMBLStub()
        s = Search("cas", chembl=chembl, show_progress=False)
        s._ensure_clients()
        assert s._clients["chembl"] is chembl
        assert sorted(built) == ["ChebiSDF", "CompToxID", "PubChemID"]
        assert s.sources_available == ["chebi", "comptox", "pubchem", "chembl"]
        assert s.sources_unavailable == []
        assert "chembl" not in s._owned_clients        # the caller's, not closed
        s._ensure_clients()
        assert len(built) == 3                          # built once

    def test_sources_limits_what_is_built_and_queried(self, monkeypatch):
        built = []

        class _Built:
            def __init__(self, **kwargs):
                built.append(type(self).__name__)

            def close(self):
                pass

        for name in ("ChebiSDF", "CompToxID", "PubChemID", "CheMBL", "ZeroPM"):
            monkeypatch.setattr(search_module, name, type(name, (_Built,), {}))
        s = Search("cas", sources=["chembl", "comptox"], show_progress=False)
        s._ensure_clients()
        assert s.sources == ("comptox", "chembl")         # SOURCE_KEYS order
        assert sorted(built) == ["CheMBL", "CompToxID"]
        assert s.sources_available == ["comptox", "chembl"]
        assert s.settings["sources"] == ("comptox", "chembl")

    def test_sources_with_only_passed_clients_opens_nothing(self):
        s = Search("cas", sources=["chebi", "comptox"], show_progress=False,
                   chebi=_ChebiStub(_ASPIRIN_CHEBI), comptox=_CompToxStub(_ASPIRIN_COMPTOX))
        row = s.search("50-78-2").iloc[0]
        assert s._owned_clients == []
        assert s.sources_available == ["chebi", "comptox"]
        assert set(row["source_details"]) == {"ChEBI", "CompTox"}

    @pytest.mark.parametrize("given,expected", [
        ("pubchem", ("pubchem",)),
        ("all", ("chebi", "comptox", "pubchem", "zeropm", "chembl")),
        (("chembl", "chebi", "chembl"), ("chebi", "chembl")),
    ])
    def test_sources_accepts_a_key_all_or_a_sequence(self, given, expected):
        assert Search("cas", sources=given, show_progress=False).sources == expected

    @pytest.mark.parametrize("given,match", [
        (["chebi", "pubchem_online"], "pubchem_online"),
        ("cheBI", "cheBI"),
        ([], "at least one"),
    ])
    def test_sources_rejects_unknown_or_no_names(self, given, match):
        with pytest.raises(ValueError, match=match):
            Search("cas", sources=given)

    def test_a_client_passed_for_a_source_left_out_is_ignored(self, caplog):
        with caplog.at_level("WARNING", logger="provesid.search"):
            s = Search("cas", sources="chebi", chembl=_ChEMBLStub(), show_progress=False)
        assert s._clients["chembl"] is None
        assert any("'chembl' is not in sources" in r.getMessage() for r in caplog.records)

    def test_sources_overrides_the_preset(self):
        assert Search("name", preset="recall").sources == (
            "chebi", "comptox", "pubchem", "zeropm", "chembl")
        assert Search("name", preset="recall", sources="chebi").sources == ("chebi",)

    def test_one_injected_client_with_the_others_absent(self, tmp_path, caplog):
        # datasets="present" and an empty data directory: the other sources
        # are reported missing, not built, and the passed one still answers.
        chebi = _ChebiStub()
        s = Search("cas", chebi=chebi, data_dir=tmp_path, show_progress=False)
        with caplog.at_level("WARNING", logger="provesid.search"):
            s._ensure_clients()
        assert s._clients["chebi"] is chebi
        assert s.sources_available == ["chebi"]
        assert s.sources_unavailable == ["comptox", "pubchem", "chembl"]
        assert any("running with 1 of 4 sources" in r.message for r in caplog.records)

    def test_strip_salts_default_false(self):
        s = Search(show_progress=False)
        assert s.strip_salts is False

    def test_fuzzy_default_false(self):
        s = Search(show_progress=False)
        assert s.fuzzy is False

    def test_similarity_threshold_default_zero(self):
        s = Search(show_progress=False)
        assert s.similarity_threshold == 0.0

    def test_inchikey_skeleton_default_false(self):
        s = Search(show_progress=False)
        assert s.inchikey_skeleton is False


# ─────────────────────────────────────────────────────────────────────────────
# Output schema
# ─────────────────────────────────────────────────────────────────────────────

class TestOutputSchema:
    def test_all_output_columns_present(self):
        s = _make_search()
        df = s.search("50-78-2")
        for col in OUTPUT_COLUMNS:
            assert col in df.columns, f"Missing column: {col}"

    def test_single_row_for_single_query(self):
        s = _make_search()
        df = s.search("50-78-2")
        assert len(df) == 1

    def test_one_row_per_query_in_list(self):
        s = _make_search()
        df = s.search(["50-78-2", "64-17-5"])
        assert len(df) == 2

    def test_query_column_preserves_input(self):
        s = _make_search()
        df = s.search("50-78-2")
        assert df.iloc[0]["query"] == "50-78-2"

    def test_dataframe_input_with_column(self):
        s = _make_search()
        input_df = pd.DataFrame({"cas": ["50-78-2"], "extra": ["foo"]})
        df = s.search(input_df, column="cas")
        assert len(df) == 1
        assert "query" in df.columns

    def test_dataframe_input_without_column_raises(self):
        s = _make_search()
        with pytest.raises(ValueError, match="column="):
            s.search(pd.DataFrame({"cas": ["50-78-2"]}))

    def test_csv_file_input(self, tmp_path):
        csv_path = tmp_path / "compounds.csv"
        pd.DataFrame({"CAS": ["50-78-2", "64-17-5"]}).to_csv(csv_path, index=False)
        s = _make_search()
        df = s.search(csv_path, column="CAS")
        assert len(df) == 2

    def test_csv_file_input_without_column_raises(self, tmp_path):
        csv_path = tmp_path / "compounds.csv"
        pd.DataFrame({"CAS": ["50-78-2"]}).to_csv(csv_path, index=False)
        s = _make_search()
        with pytest.raises(ValueError, match="column="):
            s.search(csv_path)


# ─────────────────────────────────────────────────────────────────────────────
# CAS resolver
# ─────────────────────────────────────────────────────────────────────────────

class TestResolveCas:
    def test_chebi_hit_populates_fields(self):
        s = _make_search(chebi=_ChebiStub(_ASPIRIN_CHEBI))
        df = s.search("50-78-2")
        row = df.iloc[0]
        assert row["name"] == "aspirin"
        assert row["molecular_formula"] == "C9H8O4"
        assert row["InChIKey"] == "BSYNRYMUTXBXSQ-UHFFFAOYSA-N"

    def test_source_set_to_chebi(self):
        s = _make_search(chebi=_ChebiStub(_ASPIRIN_CHEBI))
        df = s.search("50-78-2")
        assert df.iloc[0]["source"] == "ChEBI"

    def test_comptox_fallback_when_chebi_empty(self):
        s = _make_search(
            chebi=_ChebiStub(),
            comptox=_CompToxStub(_ASPIRIN_COMPTOX),
        )
        df = s.search("50-78-2")
        row = df.iloc[0]
        assert row["DTXSID"] == "DTXSID2021735"
        assert row["source"] == "CompTox"

    def test_pubchem_fallback(self):
        s = _make_search(
            chebi=_ChebiStub(),
            comptox=_CompToxStub(),
            pubchem=_PubChemStub(_ASPIRIN_PUBCHEM),
        )
        df = s.search("50-78-2")
        row = df.iloc[0]
        assert row["name"] == "Aspirin"
        assert row["source"] == "PubChemID"

    def test_inchikey_always_derived_from_smiles(self):
        """InChIKey should be populated from RDKit even if source omits it."""
        rec = dict(_ASPIRIN_CHEBI)
        rec.pop("INCHIKEY", None)
        s = _make_search(chebi=_ChebiStub(rec))
        df = s.search("50-78-2")
        assert df.iloc[0]["InChIKey"] == "BSYNRYMUTXBXSQ-UHFFFAOYSA-N"

    def test_kekulized_smiles_populated(self):
        s = _make_search(chebi=_ChebiStub(_ASPIRIN_CHEBI))
        df = s.search("50-78-2")
        assert df.iloc[0]["kekulized_smiles"] is not None

    def test_canonical_smiles_populated(self):
        s = _make_search(chebi=_ChebiStub(_ASPIRIN_CHEBI))
        df = s.search("50-78-2")
        assert df.iloc[0]["canonical_smiles"] is not None

    def test_confidence_positive(self):
        s = _make_search(chebi=_ChebiStub(_ASPIRIN_CHEBI))
        df = s.search("50-78-2")
        assert df.iloc[0]["confidence"] > 0

    def test_match_method_exact_cas(self):
        s = _make_search()
        df = s.search("50-78-2")
        assert df.iloc[0]["match_method"] == "exact_cas"

    def test_source_details_present(self):
        s = _make_search(chebi=_ChebiStub(_ASPIRIN_CHEBI))
        df = s.search("50-78-2")
        sd = df.iloc[0]["source_details"]
        assert "ChEBI" in sd
        assert sd["ChEBI"]["found"] is True

    def test_source_details_no_match_sources_found_false(self):
        s = _make_search()
        df = s.search("50-78-2")
        sd = df.iloc[0]["source_details"]
        for src_info in sd.values():
            assert src_info["found"] is False

    def test_foundby_casrn(self):
        s = _make_search()
        df = s.search("50-78-2")
        assert df.iloc[0]["foundby"] == "CASRN"


# ─────────────────────────────────────────────────────────────────────────────
# Name resolver
# ─────────────────────────────────────────────────────────────────────────────

class TestResolveName:
    def test_exact_name_hit(self):
        s = Search(
            "name",
            show_progress=False,
            chebi=_ChebiStub(_ASPIRIN_CHEBI),
            comptox=_CompToxStub(),
            pubchem=_PubChemStub(),
            sources="all",
            zeropm=_ZeroPMStub(),
            chembl=_ChEMBLStub(),
        )
        df = s.search("aspirin")
        row = df.iloc[0]
        assert row["name"] == "aspirin"
        assert row["match_method"] == "exact_name"

    def test_foundby_name(self):
        s = Search(
            "name",
            show_progress=False,
            chebi=_ChebiStub(_ASPIRIN_CHEBI),
            comptox=_CompToxStub(),
            pubchem=_PubChemStub(),
            sources="all",
            zeropm=_ZeroPMStub(),
            chembl=_ChEMBLStub(),
        )
        df = s.search("aspirin")
        assert df.iloc[0]["foundby"] == "name"

    def test_fuzzy_not_triggered_when_exact_match_found(self):
        s = Search(
            "name",
            fuzzy=True,
            show_progress=False,
            chebi=_ChebiStub(_ASPIRIN_CHEBI),
            comptox=_CompToxStub(),
            pubchem=_PubChemStub(),
            sources="all",
            zeropm=_ZeroPMStub(),
            chembl=_ChEMBLStub(),
        )
        df = s.search("aspirin")
        assert df.iloc[0]["match_method"] == "exact_name"


# ─────────────────────────────────────────────────────────────────────────────
# SMILES resolver
# ─────────────────────────────────────────────────────────────────────────────

class TestResolveSmiles:
    def test_foundby_smiles(self):
        s = Search(
            "smiles",
            show_progress=False,
            chebi=_ChebiStub(_ASPIRIN_CHEBI),
            comptox=_CompToxStub(),
            pubchem=_PubChemStub(),
            sources="all",
            zeropm=_ZeroPMStub(),
            chembl=_ChEMBLStub(),
        )
        df = s.search("CC(=O)Oc1ccccc1C(=O)O")
        assert df.iloc[0]["foundby"] == "SMILES"

    def test_match_method_exact_smiles(self):
        s = Search(
            "smiles",
            show_progress=False,
            chebi=_ChebiStub(_ASPIRIN_CHEBI),
            comptox=_CompToxStub(),
            pubchem=_PubChemStub(),
            sources="all",
            zeropm=_ZeroPMStub(),
            chembl=_ChEMBLStub(),
        )
        df = s.search("CC(=O)Oc1ccccc1C(=O)O")
        assert df.iloc[0]["match_method"] == "exact_smiles"

    def test_salt_stripping_populates_parent_fields(self):
        s = Search(
            "smiles",
            strip_salts=True,
            show_progress=False,
            chebi=_ChebiStub(),
            comptox=_CompToxStub(),
            pubchem=_PubChemStub(),
            sources="all",
            zeropm=_ZeroPMStub(),
            chembl=_ChEMBLStub(),
        )
        # NaCl salt + acetic acid
        df = s.search("[Na+].[Cl-].CC(=O)O")
        row = df.iloc[0]
        # parent_smiles should be acetic acid
        assert row["parent_smiles"] is not None
        assert row["parent_inchikey"] is not None

    def test_strip_salts_off_by_default(self):
        s = Search(
            "smiles",
            show_progress=False,
            chebi=_ChebiStub(),
            comptox=_CompToxStub(),
            pubchem=_PubChemStub(),
            sources="all",
            zeropm=_ZeroPMStub(),
            chembl=_ChEMBLStub(),
        )
        df = s.search("[Na+].[Cl-].CC(=O)O")
        row = df.iloc[0]
        assert row["parent_smiles"] is None


# ─────────────────────────────────────────────────────────────────────────────
# InChI resolver
# ─────────────────────────────────────────────────────────────────────────────

class TestResolveInchi:
    _ASPIRIN_INCHI = (
        "InChI=1S/C9H8O4/c1-6(10)13-8-5-3-2-4-7(8)9(11)12/h2-5H,1H3,(H,11,12)"
    )

    def test_foundby_inchi(self):
        s = Search(
            "inchi",
            show_progress=False,
            chebi=_ChebiStub(_ASPIRIN_CHEBI),
            comptox=_CompToxStub(),
            pubchem=_PubChemStub(_ASPIRIN_PUBCHEM),
            sources="all",
            zeropm=_ZeroPMStub(),
            chembl=_ChEMBLStub(),
        )
        df = s.search(self._ASPIRIN_INCHI)
        assert df.iloc[0]["foundby"] == "InChI"

    def test_match_method_inchi(self):
        s = Search(
            "inchi",
            show_progress=False,
            chebi=_ChebiStub(_ASPIRIN_CHEBI),
            comptox=_CompToxStub(),
            pubchem=_PubChemStub(),
            sources="all",
            zeropm=_ZeroPMStub(),
            chembl=_ChEMBLStub(),
        )
        df = s.search(self._ASPIRIN_INCHI)
        assert df.iloc[0]["match_method"] == "inchi"

    def test_inchikey_derived(self):
        s = Search(
            "inchi",
            show_progress=False,
            chebi=_ChebiStub(),
            comptox=_CompToxStub(),
            pubchem=_PubChemStub(),
            sources="all",
            zeropm=_ZeroPMStub(),
            chembl=_ChEMBLStub(),
        )
        df = s.search(self._ASPIRIN_INCHI)
        # Even with no source match, InChIKey should be derived from InChI
        assert df.iloc[0]["InChIKey"] == "BSYNRYMUTXBXSQ-UHFFFAOYSA-N"


# ─────────────────────────────────────────────────────────────────────────────
# InChIKey resolver
# ─────────────────────────────────────────────────────────────────────────────

class TestResolveInchikey:
    _ASPIRIN_IK = "BSYNRYMUTXBXSQ-UHFFFAOYSA-N"

    def test_foundby_inchikey(self):
        s = Search(
            "inchikey",
            show_progress=False,
            chebi=_ChebiStub(_ASPIRIN_CHEBI),
            comptox=_CompToxStub(),
            pubchem=_PubChemStub(),
            sources="all",
            zeropm=_ZeroPMStub(),
            chembl=_ChEMBLStub(),
        )
        df = s.search(self._ASPIRIN_IK)
        assert df.iloc[0]["foundby"] == "InChIKey"

    def test_match_method_exact_inchikey(self):
        s = Search(
            "inchikey",
            show_progress=False,
            chebi=_ChebiStub(_ASPIRIN_CHEBI),
            comptox=_CompToxStub(),
            pubchem=_PubChemStub(),
            sources="all",
            zeropm=_ZeroPMStub(),
            chembl=_ChEMBLStub(),
        )
        df = s.search(self._ASPIRIN_IK)
        assert df.iloc[0]["match_method"] == "exact_inchikey"

    def test_confidence_near_1_for_inchikey_hit(self):
        s = Search(
            "inchikey",
            show_progress=False,
            chebi=_ChebiStub(_ASPIRIN_CHEBI),
            comptox=_CompToxStub(),
            pubchem=_PubChemStub(),
            sources="all",
            zeropm=_ZeroPMStub(),
            chembl=_ChEMBLStub(),
        )
        df = s.search(self._ASPIRIN_IK)
        # Base = 1.0, modulated by consensus but should be high
        assert df.iloc[0]["confidence"] >= 0.5

    def test_inchikey_skeleton_fallback(self):
        """When exact match fails and inchikey_skeleton=True, skeleton is tried."""
        s = Search(
            "inchikey",
            inchikey_skeleton=True,
            show_progress=False,
            chebi=_ChebiStub(),  # no exact match
            comptox=_CompToxStub(),
            pubchem=_PubChemStub(),
            sources="all",
            zeropm=_ZeroPMStub(),
            chembl=_ChEMBLStub(),
        )
        df = s.search(self._ASPIRIN_IK)
        # With no match even via skeleton (all stubs empty), match_method still
        # starts as "exact_inchikey" then stays (no skeleton match found either)
        assert df.iloc[0]["match_method"] in ("exact_inchikey", "inchikey_skeleton")

    def test_no_match_confidence_zero(self):
        s = Search(
            "inchikey",
            show_progress=False,
            chebi=_ChebiStub(),
            comptox=_CompToxStub(),
            pubchem=_PubChemStub(),
            sources="all",
            zeropm=_ZeroPMStub(),
            chembl=_ChEMBLStub(),
        )
        df = s.search(self._ASPIRIN_IK)
        # No sources matched; confidence should be at the floor
        assert df.iloc[0]["confidence"] <= 0.5


# ─────────────────────────────────────────────────────────────────────────────
# DTXSID resolver
# ─────────────────────────────────────────────────────────────────────────────

class TestResolveDtxsid:
    def test_foundby_dtxsid(self):
        s = Search(
            "dtxsid",
            show_progress=False,
            chebi=_ChebiStub(_ASPIRIN_CHEBI),
            comptox=_CompToxStub(_ASPIRIN_COMPTOX),
            pubchem=_PubChemStub(_ASPIRIN_PUBCHEM),
            sources="all",
            zeropm=_ZeroPMStub(),
            chembl=_ChEMBLStub(),
        )
        df = s.search("DTXSID2021735")
        assert df.iloc[0]["foundby"] == "DTXSID"

    def test_dtxsid_preserved_in_result(self):
        s = Search(
            "dtxsid",
            show_progress=False,
            chebi=_ChebiStub(),
            comptox=_CompToxStub(_ASPIRIN_COMPTOX),
            pubchem=_PubChemStub(),
            sources="all",
            zeropm=_ZeroPMStub(),
            chembl=_ChEMBLStub(),
        )
        df = s.search("DTXSID2021735")
        assert df.iloc[0]["DTXSID"] == "DTXSID2021735"

    def test_match_method_dtxsid(self):
        s = Search(
            "dtxsid",
            show_progress=False,
            chebi=_ChebiStub(),
            comptox=_CompToxStub(_ASPIRIN_COMPTOX),
            pubchem=_PubChemStub(),
            sources="all",
            zeropm=_ZeroPMStub(),
            chembl=_ChEMBLStub(),
        )
        df = s.search("DTXSID2021735")
        assert df.iloc[0]["match_method"] == "dtxsid"


# ─────────────────────────────────────────────────────────────────────────────
# Formula resolver
# ─────────────────────────────────────────────────────────────────────────────

class TestResolveFormula:
    def test_foundby_formula(self):
        s = Search(
            "formula",
            show_progress=False,
            chebi=_ChebiStub(_ASPIRIN_CHEBI),
            comptox=_CompToxStub(_ASPIRIN_COMPTOX),
            pubchem=_PubChemStub(),
            sources="all",
            zeropm=_ZeroPMStub(),
            chembl=_ChEMBLStub(),
        )
        df = s.search("C9H8O4")
        assert df.iloc[0]["foundby"] == "formula"

    def test_confidence_capped_at_formula_base(self):
        """Formula matches should have low base confidence (0.30)."""
        s = Search(
            "formula",
            show_progress=False,
            chebi=_ChebiStub(_ASPIRIN_CHEBI),
            comptox=_CompToxStub(_ASPIRIN_COMPTOX),
            pubchem=_PubChemStub(),
            sources="all",
            zeropm=_ZeroPMStub(),
            chembl=_ChEMBLStub(),
        )
        df = s.search("C9H8O4")
        # Even with high cross-source agreement, base is 0.30
        assert df.iloc[0]["confidence"] <= 0.30 * 1.0 + 0.001  # slight float tolerance

    def test_match_method_formula(self):
        s = Search(
            "formula",
            show_progress=False,
            chebi=_ChebiStub(_ASPIRIN_CHEBI),
            comptox=_CompToxStub(),
            pubchem=_PubChemStub(),
            sources="all",
            zeropm=_ZeroPMStub(),
            chembl=_ChEMBLStub(),
        )
        df = s.search("C9H8O4")
        assert df.iloc[0]["match_method"] == "formula"


# ─────────────────────────────────────────────────────────────────────────────
# Confidence scoring
# ─────────────────────────────────────────────────────────────────────────────

class TestConfidenceScoring:
    def _search_with_method(self, method, consensus=1.0, fuzzy_score=None, tanimoto=None):
        s = Search(show_progress=False)
        return s._compute_confidence(
            method, consensus, fuzzy_score=fuzzy_score, tanimoto=tanimoto
        )

    def test_exact_inchikey_high_confidence(self):
        c = self._search_with_method("exact_inchikey", consensus=1.0)
        assert c == 1.0

    def test_zero_consensus_gives_zero_confidence(self):
        """Zero consensus means no source matched at all, so confidence is 0.

        ``_compute_consensus`` only returns 0.0 when there are no candidates —
        a single source scores 1.0 and even two fully disagreeing sources score
        0.5 — so this is the no-match case and must not be reported as a
        half-confident hit. (This test previously expected 0.5, the value the
        confidence formula gives if the no-candidates case is not special-cased.)
        """
        for method in ("exact_inchikey", "exact_cas", "exact_name", "formula"):
            assert self._search_with_method(method, consensus=0.0) == 0.0

    def test_low_but_nonzero_consensus_reduces_confidence(self):
        """Partial cross-source agreement scales the confidence down, not to 0."""
        c_full = self._search_with_method("exact_inchikey", consensus=1.0)
        c_half = self._search_with_method("exact_inchikey", consensus=0.5)

        assert c_full == pytest.approx(1.0)
        assert c_half == pytest.approx(0.75)   # 1.0 * (0.5 + 0.5 * 0.5)
        assert 0.0 < c_half < c_full

    def test_exact_cas_confidence(self):
        c = self._search_with_method("exact_cas", consensus=1.0)
        assert c == pytest.approx(0.9)

    def test_formula_confidence_capped(self):
        c = self._search_with_method("formula", consensus=1.0)
        assert c == pytest.approx(0.3)

    def test_fuzzy_name_uses_fuzzy_score(self):
        # The fuzzy similarity is scaled by the exact_name base (0.80), so a
        # fuzzy match can never outrank an exact one.
        c = self._search_with_method("fuzzy_name", consensus=1.0, fuzzy_score=0.8)
        assert c == pytest.approx(0.8 * 0.8)

    def test_fuzzy_name_low_score(self):
        c = self._search_with_method("fuzzy_name", consensus=1.0, fuzzy_score=0.2)
        assert c == pytest.approx(0.2 * 0.8)

    def test_perfect_fuzzy_never_beats_exact_name(self):
        """A fuzzy name match is capped at the value of an exact name match.

        Regression: a typo used to score *higher* than the correct spelling,
        because the raw rapidfuzz similarity (up to 1.0) was used as the base
        while an exact name match was pinned at 0.80.
        """
        exact = self._search_with_method("exact_name", consensus=1.0)
        perfect_fuzzy = self._search_with_method(
            "fuzzy_name", consensus=1.0, fuzzy_score=1.0
        )
        assert perfect_fuzzy == pytest.approx(exact)
        for score in (0.99, 0.9, 0.85, 0.8):
            assert self._search_with_method(
                "fuzzy_name", consensus=1.0, fuzzy_score=score
            ) < exact

    def test_tanimoto_scaled(self):
        c = self._search_with_method("tanimoto", consensus=1.0, tanimoto=1.0)
        assert c == pytest.approx(0.85)

    def test_consensus_modulation(self):
        """Same match method with different consensus yields different confidence."""
        c_high = self._search_with_method("exact_name", consensus=1.0)
        c_low = self._search_with_method("exact_name", consensus=0.0)
        assert c_high > c_low

    def test_confidence_clamped_to_0_1(self):
        s = Search(show_progress=False)
        assert s._compute_confidence("unknown", 99.0) <= 1.0
        assert s._compute_confidence("unknown", -5.0) >= 0.0


# ─────────────────────────────────────────────────────────────────────────────
# Name normalisation
# ─────────────────────────────────────────────────────────────────────────────

class TestNormalizeName:
    def _norm(self, name):
        return Search(show_progress=False)._normalize_name(name)

    def test_lowercase(self):
        assert self._norm("ASPIRIN") == "aspirin"

    def test_strip_whitespace(self):
        assert self._norm("  aspirin  ") == "aspirin"

    def test_remove_d_prefix(self):
        assert self._norm("D-Aspirin") == "aspirin"

    def test_remove_l_prefix(self):
        assert self._norm("L-alanine") == "alanine"

    def test_remove_rac_prefix(self):
        assert self._norm("rac-ibuprofen") == "ibuprofen"

    def test_abbreviation_expansion(self):
        assert self._norm("MEK") == "methyl ethyl ketone"

    def test_collapse_multiple_spaces(self):
        assert self._norm("methyl  ethyl  ketone") == "methyl ethyl ketone"


# ─────────────────────────────────────────────────────────────────────────────
# Source details
# ─────────────────────────────────────────────────────────────────────────────

class TestSourceDetails:
    def test_found_true_for_matched_source(self):
        s = _make_search(chebi=_ChebiStub(_ASPIRIN_CHEBI))
        df = s.search("50-78-2")
        sd = df.iloc[0]["source_details"]
        assert sd["ChEBI"]["found"] is True

    def test_found_false_for_unmatched_sources(self):
        s = _make_search(
            chebi=_ChebiStub(_ASPIRIN_CHEBI),
            comptox=_CompToxStub(),
            pubchem=_PubChemStub(),
        )
        df = s.search("50-78-2")
        sd = df.iloc[0]["source_details"]
        assert sd["CompTox"]["found"] is False
        assert sd["PubChemID"]["found"] is False

    def test_fields_list_non_empty_for_matched_source(self):
        s = _make_search(chebi=_ChebiStub(_ASPIRIN_CHEBI))
        df = s.search("50-78-2")
        sd = df.iloc[0]["source_details"]
        assert len(sd["ChEBI"]["fields"]) > 0

    def test_all_default_sources_present_in_source_details(self):
        s = _make_search()
        df = s.search("50-78-2")
        sd = df.iloc[0]["source_details"]
        for src in ["ChEBI", "CompTox", "PubChemID", "ChEMBL"]:
            assert src in sd

    def test_zeropm_absent_from_source_details_by_default(self):
        s = _make_search()
        df = s.search("50-78-2")
        assert "ZeroPM" not in df.iloc[0]["source_details"]

    def test_zeropm_present_in_source_details_when_opted_in(self):
        s = _make_search(zeropm=_ZeroPMStub())
        df = s.search("50-78-2")
        assert "ZeroPM" in df.iloc[0]["source_details"]

    def test_smiles_field_recorded(self):
        s = _make_search(chebi=_ChebiStub(_ASPIRIN_CHEBI))
        df = s.search("50-78-2")
        sd = df.iloc[0]["source_details"]
        assert "SMILES" in sd["ChEBI"]["fields"]


# ─────────────────────────────────────────────────────────────────────────────
# Salt stripping integration
# ─────────────────────────────────────────────────────────────────────────────

class TestSaltStrippingIntegration:
    def test_parent_smiles_present_when_strip_salts_true(self):
        s = Search(
            "smiles",
            strip_salts=True,
            show_progress=False,
            chebi=_ChebiStub(),
            comptox=_CompToxStub(),
            pubchem=_PubChemStub(),
            sources="all",
            zeropm=_ZeroPMStub(),
            chembl=_ChEMBLStub(),
        )
        df = s.search("[Na+].[Cl-].CC(=O)O")
        assert df.iloc[0]["parent_smiles"] is not None

    def test_parent_inchikey_present_when_strip_salts_true(self):
        s = Search(
            "smiles",
            strip_salts=True,
            show_progress=False,
            chebi=_ChebiStub(),
            comptox=_CompToxStub(),
            pubchem=_PubChemStub(),
            sources="all",
            zeropm=_ZeroPMStub(),
            chembl=_ChEMBLStub(),
        )
        df = s.search("[Na+].[Cl-].CC(=O)O")
        assert df.iloc[0]["parent_inchikey"] is not None

    def test_no_parent_for_single_component_smiles(self):
        s = Search(
            "smiles",
            strip_salts=True,
            show_progress=False,
            chebi=_ChebiStub(),
            comptox=_CompToxStub(),
            pubchem=_PubChemStub(),
            sources="all",
            zeropm=_ZeroPMStub(),
            chembl=_ChEMBLStub(),
        )
        df = s.search("CC(=O)Oc1ccccc1C(=O)O")
        # No salt to strip → parent_smiles should be None (same as canonical)
        assert df.iloc[0]["parent_smiles"] is None


# ─────────────────────────────────────────────────────────────────────────────
# Helper function unit tests
# ─────────────────────────────────────────────────────────────────────────────

class TestHelpers:
    def test_any_candidate_true(self):
        assert _any_candidate({"a": [{"x": 1}], "b": []}) is True

    def test_any_candidate_false(self):
        assert _any_candidate({"a": [], "b": []}) is False

    def test_any_candidate_empty(self):
        assert _any_candidate({}) is False


# ─────────────────────────────────────────────────────────────────────────────
# Multi-source consensus
# ─────────────────────────────────────────────────────────────────────────────

class TestMultiSourceConsensus:
    def test_two_agreeing_sources_boost_confidence(self):
        """Two sources with matching SMILES → higher confidence than one source."""
        s_single = _make_search(chebi=_ChebiStub(_ASPIRIN_CHEBI))
        df_single = s_single.search("50-78-2")
        conf_single = df_single.iloc[0]["confidence"]

        s_two = _make_search(
            chebi=_ChebiStub(_ASPIRIN_CHEBI),
            comptox=_CompToxStub(_ASPIRIN_COMPTOX),
        )
        df_two = s_two.search("50-78-2")
        conf_two = df_two.iloc[0]["confidence"]

        assert conf_two >= conf_single

    def test_match_score_positive_with_two_sources(self):
        s = _make_search(
            chebi=_ChebiStub(_ASPIRIN_CHEBI),
            comptox=_CompToxStub(_ASPIRIN_COMPTOX),
        )
        df = s.search("50-78-2")
        assert df.iloc[0]["match_score"] > 0

    def test_source_match_scores_dict_present(self):
        s = _make_search(chebi=_ChebiStub(_ASPIRIN_CHEBI))
        df = s.search("50-78-2")
        assert isinstance(df.iloc[0]["source_match_scores"], dict)


# ─────────────────────────────────────────────────────────────────────────────
# Source availability
# ─────────────────────────────────────────────────────────────────────────────

@pytest.mark.usefixtures("no_installed_datasets")
class TestSourceAvailability:
    """A source that fails to initialise must not vanish silently.

    Since 0.6.0 corroboration drives confidence, so a run missing one of the
    targeted databases scores every hit lower than a full-source run and is harder to pass
    through ``min_source_support``.  A degraded run therefore has to stay
    identifiable after the fact — this went unnoticed when EBI's moving
    ``latest/`` directory made the pinned ChEMBL archive 404 (2026-08-04).
    """

    def test_all_sources_reported_available(self):
        s = _make_search()
        s.search("50-78-2")
        assert s.sources_available == list(Search.PRESETS["balanced"]["sources"])
        assert s.sources_unavailable == []

    def test_missing_source_is_recorded(self):
        s = Search(
            "cas",
            show_progress=False,
            chebi=_ChebiStub(_ASPIRIN_CHEBI),
            comptox=_CompToxStub(_ASPIRIN_COMPTOX),
            pubchem=_PubChemStub(),
            sources="all",
            zeropm=_ZeroPMStub(),
            # chembl left out — as when its database cannot be initialised
        )
        s.search("50-78-2")
        assert s.sources_unavailable == ["chembl"]
        assert "chembl" not in s.sources_available

    def test_availability_is_attached_to_the_result_frame(self):
        s = _make_search()
        df = s.search("50-78-2")
        assert df.attrs["sources_available"] == list(Search.PRESETS["balanced"]["sources"])
        assert df.attrs["sources_unavailable"] == []

    def test_availability_survives_enrich(self):
        """merge() drops DataFrame.attrs, so enrich must re-attach the provenance."""
        s = Search("cas", show_progress=False, chebi=_ChebiStub(_ASPIRIN_CHEBI))
        out = s.enrich(pd.DataFrame({"CAS": ["50-78-2"]}), "CAS")
        assert out.attrs["sources_available"] == ["chebi"]
        assert "chembl" in out.attrs["sources_unavailable"]

    def test_missing_source_is_warned_about_once(self, caplog):
        s = Search("cas", show_progress=False, chebi=_ChebiStub(_ASPIRIN_CHEBI))
        with caplog.at_level("WARNING", logger="provesid.search"):
            s.search("50-78-2")
            s.search("50-78-2")
        degraded = [r for r in caplog.records if "of 4 sources" in r.getMessage()]
        assert len(degraded) == 1
        assert "ChEMBL" in degraded[0].getMessage()


# ─────────────────────────────────────────────────────────────────────────────
# ZeroPM opt-in
# ─────────────────────────────────────────────────────────────────────────────

class TestZeroPMOptIn:
    """ZeroPM must stay off the target list unless explicitly asked for.

    ZeroPM aggregates regulatory inventories rather than curating compounds, so
    its name→structure rows are noisier than the other four sources while
    counting as a full independent vote in the corroboration ranking.  It is
    excluded by default; ``sources="all"`` restores it.
    """

    def test_zeropm_not_targeted_by_default(self):
        s = Search("cas", show_progress=False)
        assert "zeropm" not in s._SOURCE_KEYS
        assert s.sources == ("chebi", "comptox", "pubchem", "chembl")

    def test_zeropm_targeted_when_opted_in(self):
        s = Search("cas", show_progress=False, sources="all")
        assert "zeropm" in s._SOURCE_KEYS
        assert s.sources == ("chebi", "comptox", "pubchem", "zeropm", "chembl")

    def test_zeropm_client_ignored_when_not_opted_in(self, caplog):
        with caplog.at_level("WARNING", logger="provesid.search"):
            s = Search("cas", show_progress=False, zeropm=_ZeroPMStub())
        assert s._clients["zeropm"] is None
        assert any("'zeropm' is not in sources" in r.getMessage() for r in caplog.records)

    def test_zeropm_client_kept_when_opted_in(self):
        stub = _ZeroPMStub()
        s = Search("cas", show_progress=False, sources="all", zeropm=stub)
        assert s._clients["zeropm"] is stub

    def test_zeropm_absent_from_reported_availability(self):
        s = _make_search()
        s.search("50-78-2")
        assert "zeropm" not in s.sources_available
        assert "zeropm" not in s.sources_unavailable

    def test_zeropm_contributes_only_when_opted_in(self):
        """The same ZeroPM row reaches the result only when ``sources`` names it."""
        without = _make_search().search("50-78-2").iloc[0]["source_details"]
        with_zpm = _make_search(
            zeropm=_ZeroPMStub(_ASPIRIN_ZEROPM)
        ).search("50-78-2").iloc[0]["source_details"]
        assert "ZeroPM" not in without
        assert with_zpm["ZeroPM"]["found"] is True


@pytest.mark.integration
def test_every_offline_source_initialises():
    """Every source Search resolves against must come up on a provisioned machine.

    Checks the shared per-user dataset directory that PROVESID downloads into
    (not the repository data dir the test suite points ``PROVESID_DATA_DIR`` at),
    and uses ``auto_download=False`` so a missing database fails the test rather
    than pulling gigabytes.  Skips only when that directory holds none of the
    five databases — a machine where there is nothing to check.

    A source silently failing to initialise is what made ``Search`` drop ChEMBL
    for weeks: it lowers every confidence score and tightens
    ``min_source_support`` without any visible error.
    """
    from platformdirs import user_data_dir

    from provesid.chebi_sdf import ChebiSDF
    from provesid.chembl import CheMBL
    from provesid.comptox import CompToxID
    from provesid.pubchem_id import PubChemID
    from provesid.zeropm import ZeroPM

    data_dir = user_data_dir(appname="provesid", appauthor="USEtox")

    results = {}
    for key, factory in [
        ("chebi", ChebiSDF),
        ("comptox", CompToxID),
        ("pubchem", PubChemID),
        ("zeropm", ZeroPM),
        ("chembl", CheMBL),
    ]:
        try:
            factory(auto_download=False, data_dir=data_dir)
            results[key] = None
        except Exception as exc:  # noqa: BLE001 - any failure means unavailable
            results[key] = str(exc)

    if all(err is not None for err in results.values()):  # pragma: no cover
        pytest.skip(f"no offline datasets provisioned in {data_dir}")

    missing = {key: err for key, err in results.items() if err is not None}
    assert not missing, f"offline sources unavailable: {missing}"
