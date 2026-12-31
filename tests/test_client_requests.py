"""What the online clients send, and that every part of the answer comes back.

Offline: each client's transport is stubbed and the requests are recorded.
O-1 to O-4 refer to ``opus_audit.md``.
"""

import pytest

import provesid.opsin
from provesid.opsin import OPSIN, OPSINError, PYOPSIN
from provesid.pubchem import PubChemAPI
from provesid.pubchemview import PubChemView

pytestmark = pytest.mark.unit

BUTENE = "C/C=C/C"


class _Json:
    """A response whose body is the given JSON."""

    status_code = 200

    def __init__(self, payload):
        self._payload = payload

    def json(self):
        return self._payload


# --- O-1: structures go in a POST body ------------------------------------

@pytest.fixture
def pubchem(monkeypatch):
    """A PubChemAPI that records ``(method, url, data)`` and answers CID 62695."""
    api = PubChemAPI()
    api.sent = []

    def respond(url, method="GET", data=None, **kwargs):
        api.sent.append((method, url.removeprefix(api.base_url), data))
        return _Json({"IdentifierList": {"CID": [62695]}})

    monkeypatch.setattr(api, "_make_request", respond)
    return api


def test_a_smiles_is_posted(pubchem):
    """PubChem reads %2F in a path as a separator, so C/C=C/C arrived cut off."""
    assert pubchem.get_cids_by_smiles(BUTENE) == [62695]
    pubchem.get_compounds_by_smiles(BUTENE)
    assert pubchem.sent == [
        ("POST", "/compound/smiles/cids/JSON", {"smiles": BUTENE}),
        ("POST", "/compound/smiles/record/JSON", {"smiles": BUTENE}),
    ]


@pytest.mark.parametrize("method, search", [
    ("substructure_search", "fastsubstructure"),
    ("superstructure_search", "fastsuperstructure"),
    ("similarity_search", "fastsimilarity_2d"),
    ("identity_search", "fastidentity"),
])
def test_structure_searches_post_structures_and_get_cids(pubchem, method, search):
    getattr(pubchem, method)(BUTENE, MaxRecords=3)
    getattr(pubchem, method)("2244", query_type="cid", MaxRecords=3)
    (post, post_url, data), (get, get_url, no_data) = pubchem.sent
    assert (post, data) == ("POST", {"smiles": BUTENE})
    assert post_url.startswith(f"/compound/{search}/smiles/cids/JSON?")
    assert "MaxRecords=3" in post_url
    assert (get, no_data) == ("GET", None)
    assert get_url.startswith(f"/compound/{search}/cid/2244/cids/JSON?")
    # The options are the same whichever way the query travels.
    assert post_url.split("?")[1] == get_url.split("?")[1]


def test_an_sdf_query_is_posted_whole(pubchem):
    sdf = "ethanol\n\n\n  0  0\nM  END\n$$$$\n"
    pubchem.identity_search(sdf, query_type="sdf")
    assert pubchem.sent[0][0] == "POST"
    assert pubchem.sent[0][2] == {"sdf": sdf}


# --- O-2: names in OPSIN's URL --------------------------------------------

@pytest.fixture
def opsin(monkeypatch):
    """An OPSIN client that records its URLs and answers every one alike."""
    client = OPSIN()
    client.urls = []

    def respond(url, timeout=None):
        client.urls.append(url.removeprefix(client.base_url))
        return {"status": "SUCCESS", "smiles": "C", "inchi": "i",
                "stdinchi": "s", "stdinchikey": "k"}

    monkeypatch.setattr(client._http, "get_json", respond)
    return client


@pytest.mark.parametrize("name, sent", [
    ("butan-2-one#x", "butan-2-one%23x.json"),      # was read as butan-2-one
    ("ethanol?x", "ethanol%3Fx.json"),
    ("100%", "100%25.json"),
    ("ethyl\n acetate", "ethyl%20acetate.json"),
])
def test_an_opsin_name_is_encoded(opsin, name, sent):
    record = opsin.get_id(name)
    assert opsin.urls == [sent]
    assert record["iupac_name"] == name


@pytest.mark.parametrize("name", ["benzene/toluene", "benzene\\toluene"])
def test_a_name_the_opsin_service_cannot_take_is_a_failure(opsin, name):
    """benzene/toluene used to come back as toluene, with status SUCCESS."""
    record = opsin.get_id(name)
    assert opsin.urls == []
    assert (record["status"], record["smiles"]) == ("FAILURE", "")
    assert "PYOPSIN" in record["message"]


# --- O-3: one name per line in the local parser ----------------------------

@pytest.fixture
def parser(monkeypatch):
    """py2opsin as it behaves: one result per line of the file it writes."""
    files = []

    def fake(names, output_format, jar_fpath, tmp_fpath):
        files.append(tmp_fpath)
        lines = names if isinstance(names, str) else "\n".join(names)
        results = [f"<{line}>" for line in lines.split("\n")]
        return "".join(results) if isinstance(names, str) else results

    monkeypatch.setattr(provesid.opsin, "py2opsin", fake)
    return files


@pytest.mark.parametrize("line_break", ["\n", "\r\n", "\r", " \n "])
def test_a_line_break_in_a_name_shifts_no_result(parser, line_break):
    """methane used to be given benzene's structure."""
    names = [f"ethyl{line_break}acetate", "methane", "propane"]
    assert PYOPSIN().get_smiles(names) == ["<ethyl acetate>", "<methane>", "<propane>"]
    assert PYOPSIN().get_smiles(names[0]) == "<ethyl acetate>"


def test_a_wrong_number_of_results_is_an_error(monkeypatch):
    monkeypatch.setattr(provesid.opsin, "py2opsin", lambda names, **kwargs: ["C"])
    with pytest.raises(OPSINError, match="1 results for 2 names"):
        PYOPSIN().get_smiles(["methane", "ethane"])


def test_each_local_run_has_its_own_input_file(parser):
    """py2opsin's default is one file in the working directory, for every process."""
    for _ in range(2):
        PYOPSIN().get_smiles("methane")
    assert len(set(parser)) == 2


def test_an_empty_list_of_names_has_no_results(parser):
    assert PYOPSIN().get_smiles([]) == []
    assert parser == []


# --- O-4: every value and reference in a PUG-View record -------------------

RECORD = {"Record": {"Section": [{"TOCHeading": "Experimental Properties", "Section": [
    {"TOCHeading": "Odor Threshold", "Information": [
        {"ReferenceNumber": 7, "Reference": ["Paper A", "Paper B"],
         "Value": {"StringWithMarkup": [{"String": "Odor Threshold Low: 49.0 [ppm]"},
                                        {"String": ""},
                                        {"String": "Odor Threshold High: 716.0 [ppm]"}]}}]},
    {"TOCHeading": "Kovats Retention Index", "Information": [
        {"ReferenceNumber": 8, "Name": "Standard polar", "Value": {"Number": [932, 945.5]}},
        {"ReferenceNumber": 8, "Value": {"ExternalTableName": "elsewhere"}}]},
]}], "Reference": [{"ReferenceNumber": 7, "SourceName": "HSDB"}]}}


@pytest.fixture
def view(monkeypatch):
    """A PubChemView whose every request is answered with ``RECORD``."""
    client = PubChemView()
    client.urls = []
    monkeypatch.setattr(client, "_make_request",
                        lambda url: client.urls.append(url) or RECORD)
    return client


def test_every_value_of_a_record_is_kept(view):
    """Only the first string or number of a record used to come back."""
    found = view.extract_all_experimental_properties(702)
    assert [d.value for d in found["Odor Threshold"]] == [
        "Odor Threshold Low: 49.0 [ppm]", "Odor Threshold High: 716.0 [ppm]"]
    assert [(d.name, d.parsed.value) for d in found["Kovats Retention Index"]] == [
        ("Standard polar", 932.0), ("Standard polar", 945.5)]


def test_every_reference_of_a_value_is_kept(view):
    table = view.get_property_table(702, "Odor Threshold")
    assert table["Reference"].tolist()[:2] == ["Paper A|Paper B"] * 2
    assert table["FullReference"].tolist()[:2] == ["HSDB"] * 2
    assert table["Name"].tolist()[2:] == ["Standard polar"] * 2


def test_annotations_give_a_row_per_number():
    """The numbers were joined into one string, of which the first was read."""
    page = {"Annotations": {"Annotation": [{"ANID": 1, "LinkedRecords": {"CID": [7474]}, "Data": [
        {"TOCHeading": {"#TOCHeading": "Kovats Retention Index"}, "Name": "Standard polar",
         "Value": {"Number": [1887, 1902]}}]}]}}
    table = PubChemView.annotations_to_table([page])
    assert table["ExperimentalValue"].tolist() == [1887.0, 1902.0]
    assert table["Name"].tolist() == ["Standard polar"] * 2


@pytest.mark.parametrize("heading, sent", [
    ("Restriction Limits in the Finished Product (%)",
     "Restriction+Limits+in+the+Finished+Product+%28%25%29"),
    ("A & B #1", "A+%26+B+%231"),
    ("GHS+Classification", "GHS+Classification"),
    ("Melting Point", "Melting+Point"),
])
def test_a_heading_is_encoded(view, heading, sent):
    view.get_property(702, heading)
    assert view.urls[0].endswith(f"JSON?heading={sent}")
