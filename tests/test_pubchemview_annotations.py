"""
Offline tests for PUG-View's annotations service: one heading across every
compound (``PubChemView.get_heading_annotations``). The pages are stubbed with
records of the shape PubChem returns, so nothing touches the network.
"""

import pytest

from provesid.pubchemview import PubChemView


def _record(anid, cids, strings, heading="Boiling Point", reference=None,
            source="Hazardous Substances Data Bank (HSDB)"):
    data = {"TOCHeading": {"type": "Compound", "#TOCHeading": heading},
            "Description": "PEER REVIEWED",
            "Value": {"StringWithMarkup": [{"String": s} for s in strings]}}
    if reference:
        data["Reference"] = [reference]
    record = {"SourceName": source, "SourceID": str(anid), "Name": f"REC{anid}",
              "URL": f"https://pubchem.ncbi.nlm.nih.gov/source/hsdb/{anid}",
              "Data": [data], "ANID": anid}
    if cids is not None:
        record["LinkedRecords"] = {"CID": cids}
    return record


@pytest.fixture
def view(monkeypatch):
    pages = {
        1: {"Annotations": {"Page": 1, "TotalPages": 2, "Annotation": [
            _record(1, [241], ["80.1 °C"], reference="Lide DR; CRC Handbook (2005)"),
            _record(2, [7237, 7809, 7929], ["138.5 °C"]),
        ]}},
        2: {"Annotations": {"Page": 2, "TotalPages": 2, "Annotation": [
            _record(3, None, ["Decomposes"]),
            _record(4, [702], ["78 °C @760 [mm Hg]", ""]),
        ]}},
    }
    calls = []

    def fake_page(self, heading, page=1, heading_type="Compound"):
        calls.append((heading, page, heading_type))
        return pages[page]

    monkeypatch.setattr(PubChemView, "get_annotation_page", fake_page)
    v = PubChemView()
    v.calls = calls
    return v


@pytest.mark.unit
def test_every_page_is_read(view):
    table = view.get_heading_annotations("Boiling Point")

    assert [c[1] for c in view.calls] == [1, 2]
    assert table["ANID"].tolist() == [1, 2, 3, 4]
    assert list(table.columns) == PubChemView.ANNOTATION_TABLE_COLUMNS


@pytest.mark.unit
def test_cid_only_for_a_record_linked_to_one_compound(view):
    """HSDB's XYLENE is linked to three isomers; its value is none of them alone."""
    table = view.get_heading_annotations("Boiling Point").set_index("ANID")

    assert table.loc[1, "CID"] == 241
    assert table["CID"].isna().tolist() == [False, True, True, False]
    assert table.loc[2, "CIDs"] == "7237|7809|7929"
    assert table.loc[3, "CIDs"] == ""


@pytest.mark.unit
def test_values_are_parsed_with_their_pressure(view):
    table = view.get_heading_annotations("Boiling Point").set_index("ANID")

    assert table.loc[1, "ValueSI"] == pytest.approx(353.25)
    assert table.loc[4, "PressurePa"] == pytest.approx(101325.0, rel=1e-6)
    assert table.loc[1, "Reference"] == "Lide DR; CRC Handbook (2005)"
    assert table.loc[3, "Qualitative"] == "decomposes"


@pytest.mark.unit
def test_decomposition_temperature_has_its_own_columns():
    page = {"Annotations": {"Annotation": [_record(1, [241], ["Decomposes at 261 °F (NTP, 1992)"])]}}
    row = PubChemView.annotations_to_table([page]).iloc[0]

    assert row["Process"] == "decomposition"
    assert row["ProcessMinC"] == row["ProcessMaxC"] == pytest.approx(127.2222)
    assert row[["ExperimentalValue", "ValueSI", "Temperature"]].isna().all()


@pytest.mark.unit
def test_an_empty_string_is_not_a_row(view):
    table = view.get_heading_annotations("Boiling Point")

    assert (table["StringWithMarkup"] != "").all()
    assert len(table) == 4


@pytest.mark.unit
def test_henry_constant_is_read_as_one():
    rows = PubChemView._annotation_rows(_record(
        9, [6344], ["Henry's Law constant = 3.25X10-3 atm-cu m/mol at 25 °C"],
        heading="Henry's Law Constant"))

    assert rows[0]["Unit"] == "atm·m³/mol"
    assert rows[0]["UnitSI"] == "Pa·m³/mol"
    assert rows[0]["ValueSI"] == pytest.approx(3.25e-3 * 101325)
    assert rows[0]["Temperature"] == 25.0


@pytest.mark.unit
def test_stored_pages_rebuild_the_same_table(view):
    pages = view.get_annotation_pages("Boiling Point")
    rebuilt = PubChemView.annotations_to_table(pages)

    assert rebuilt.equals(view.get_heading_annotations("Boiling Point"))
