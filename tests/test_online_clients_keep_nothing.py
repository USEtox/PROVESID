"""The online clients ask their service every time, and once per distinct value.

They used to share a disk cache. It served one compound's answer for another
(every NumPy integer had the same key), handed out objects a caller could
change for everybody, and kept old answers for good. Now nothing is kept
between calls, so a batch has to collapse its own duplicates.

Offline: each client's transport is stubbed, and the requests are counted.
"""

import re

import numpy as np
import pytest

import provesid.opsin
from provesid.chebi import ChEBI
from provesid.opsin import OPSIN
from provesid.pubchem import PubChemAPI
from provesid.pubchemview import PubChemView
from provesid.resolver import NCIChemicalIdentifierResolver

pytestmark = pytest.mark.unit


class _Json:
    """A response whose body is the given JSON."""

    status_code = 200

    def __init__(self, payload):
        self._payload = payload

    def json(self):
        return self._payload


@pytest.fixture
def pubchem(monkeypatch):
    """A PubChemAPI answering any property request with the CID asked for."""
    api = PubChemAPI()
    api.urls = []

    def respond(url, **kwargs):
        api.urls.append(url)
        cid = int(re.search(r"/cid/(\d+)/", url).group(1))
        if url.endswith("/synonyms/JSON"):
            return _Json({"InformationList": {"Information": [{"Synonym": [f"name of {cid}"]}]}})
        return _Json({"PropertyTable": {"Properties": [{"CID": cid, "Title": f"compound {cid}"}]}})

    monkeypatch.setattr(api, "_make_request", respond)
    return api


def test_numpy_cids_get_their_own_compounds(pubchem):
    """C-1: every np.int64 used to share one key, so 702 was answered with 2244."""
    cids = np.array([2244, 702, 962])
    assert [pubchem.get_compound_synonyms(cid) for cid in cids] == [
        ["name of 2244"], ["name of 702"], ["name of 962"]]
    titles = [pubchem.get_compound_properties(cid, ["Title"], include_synonyms=False)["Title"]
              for cid in cids]
    assert titles == ["compound 2244", "compound 702", "compound 962"]


def test_editing_an_answer_does_not_change_the_next_one(pubchem):
    """C-2: the returned dict was the cached object itself."""
    first = pubchem.get_compound_properties(2244, ["Title"])
    first["Title"] = "edited"
    first["synonyms"].clear()
    second = pubchem.get_compound_properties(2244, ["Title"])
    assert second["Title"] == "compound 2244"
    assert second["synonyms"] == ["name of 2244"]


def test_every_call_contacts_the_service(pubchem):
    pubchem.get_compound_synonyms(2244)
    pubchem.get_compound_synonyms(2244)
    assert len(pubchem.urls) == 2


@pytest.mark.parametrize("client", [
    PubChemAPI, PubChemView, OPSIN, NCIChemicalIdentifierResolver])
def test_the_cache_controls_are_gone(client):
    with pytest.raises(TypeError):
        client(use_cache=False)
    for name in ("use_cache", "clear_cache", "get_cache_info", "CACHE_SCHEMA_VERSION"):
        assert not hasattr(client(), name)


def test_a_search_passes_its_options_and_threshold(monkeypatch):
    """The four searches went through ``_cached_*`` twins; the URLs stay as they were."""
    api, urls = PubChemAPI(), []
    monkeypatch.setattr(api, "_make_request", lambda url, **kw: urls.append(url) or _Json({}))
    api.substructure_search("CCO", MaxRecords=5)
    api.superstructure_search("CCO", MaxRecords=5)
    api.similarity_search("CCO", threshold=95, MaxRecords=5)
    api.identity_search("CCO", identity_type="same_stereo", MaxRecords=5)
    base = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound"
    assert urls == [
        f"{base}/fastsubstructure/smiles/CCO/cids/JSON?MaxRecords=5",
        f"{base}/fastsuperstructure/smiles/CCO/cids/JSON?MaxRecords=5",
        f"{base}/fastsimilarity_2d/smiles/CCO/cids/JSON?Threshold=95&MaxRecords=5",
        f"{base}/fastidentity/smiles/CCO/cids/JSON?identity_type=same_stereo&MaxRecords=5",
    ]


# --------------------------------------------------------------------------
# Duplicates inside one batch
# --------------------------------------------------------------------------

def test_opsin_list_asks_each_name_once(monkeypatch):
    opsin, asked, slept = OPSIN(), [], []
    monkeypatch.setattr(provesid.opsin.time, "sleep", slept.append)

    def get_json(url, timeout=None):
        asked.append(url)
        if "nonsense" in url:
            return {"status": "FAILURE", "message": "uninterpretable"}
        return {"status": "SUCCESS", "smiles": "C(C)O", "stdinchi": "s", "stdinchikey": "k",
                "inchi": "i"}

    monkeypatch.setattr(opsin._http, "get_json", get_json)
    names = ["ethanol", "nonsense", "ethanol", "ethanol", "nonsense"]
    rows = opsin.get_id_from_list(names)
    assert len(asked) == 2 and len(slept) == 2
    assert [row["iupac_name"] for row in rows] == names
    assert [row["status"] for row in rows] == ["SUCCESS", "FAILURE", "SUCCESS", "SUCCESS", "FAILURE"]
    rows[0]["smiles"] = "edited"
    assert rows[2]["smiles"] == "C(C)O", "two rows share one dict"


def test_cactus_batches_ask_each_value_once(monkeypatch):
    resolver, asked = NCIChemicalIdentifierResolver(), []
    monkeypatch.setattr(resolver, "_make_request", lambda url: asked.append(url) or "C2H6O")
    assert resolver.batch_resolve(["ethanol", "ethanol"], "formula") == {"ethanol": "C2H6O"}
    assert resolver.resolve_multiple("ethanol", ["formula", "formula"]) == {"formula": "C2H6O"}
    assert len(asked) == 2


def test_pugview_batch_asks_each_heading_once(monkeypatch):
    view, asked = PubChemView(), []
    monkeypatch.setattr(view, "_make_request", lambda url: asked.append(url) or {})
    found = view.batch_extract_properties(2244, ["LogP", "Density", "LogP"])
    assert list(found) == ["LogP", "Density"]
    assert len(asked) == 2


def test_chebi_batch_asks_each_id_once_whatever_its_spelling(monkeypatch):
    chebi, asked = ChEBI(), []
    monkeypatch.setattr(chebi, "get_compound", lambda i: asked.append(i) or {"id": i})
    found = chebi.batch_get_compounds([15377, "15377", "CHEBI:15377", 15365], pause_time=0)
    assert list(found) == ["CHEBI:15377", "CHEBI:15365"]
    assert len(asked) == 2
