"""One InChIKey, several ChEBI entries (audit finding D-1).

ChEBI gives a polymer the InChIKey of its repeating unit, and a zwitterion has
the key of the neutral molecule.  The index kept one entry per key, the last in
the file, so ethanol's key returned poly(vinyl alcohol).

The files here are written by the tests; the last class checks the same on the
installed release and is skipped without it.
"""

import pickle

import pytest

from provesid.chebi_sdf import ChebiSDF, is_polymer_molfile
from provesid.datasets import is_present
from provesid.sources import chebi_skeleton_search

ETHANOL_KEY = "LFQSCWFLJHTTHZ-UHFFFAOYSA-N"
ETHANOL_INCHI = "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3"
ALANINE_KEY = "QNAYBMKLOCPYGJ-REOHCLBHSA-N"


def record(chebi_id, name, key, *, inchi=None, star=3, cas=None, sgroup=None, charges=()):
    """One SDF record; only the lines the index reads are realistic."""
    lines = ["", "  Marvin", "", "  0  0  0  0  0  0            999 V2000"]
    if charges:
        lines.append(f"M  CHG{len(charges):3d}" + "".join(
            f"{atom:4d}{charge:4d}" for atom, charge in enumerate(charges, start=1)))
    if sgroup:
        lines.append(f"M  STY  1   1 {sgroup}")
    lines.append("M  END")
    fields = {"ChEBI ID": chebi_id, "ChEBI NAME": name, "STAR": str(star), "INCHIKEY": key,
              "INCHI": inchi, "CAS Registry Numbers": cas}
    for field, value in fields.items():
        if value is not None:
            lines += [f"> <{field}>", value, ""]
    return "\n".join(lines + ["$$$$", ""])


@pytest.fixture
def sdf(tmp_path):
    """Build a ChebiSDF from records, in the order given."""
    def build(*records):
        path = tmp_path / "chebi.sdf"
        path.write_text("".join(records), encoding="utf-8")
        return ChebiSDF(sdf_path=str(path), auto_download=False, rebuild_index=True)
    return build


ETHANOL = record("CHEBI:1", "ethanol", ETHANOL_KEY, inchi=ETHANOL_INCHI, cas="64-17-5")
PVA = record("CHEBI:2", "poly(vinyl alcohol) macromolecule", ETHANOL_KEY,
             inchi=ETHANOL_INCHI, cas="9002-89-5", sgroup="SRU")
ALANINE = record("CHEBI:3", "L-alanine", ALANINE_KEY, cas="56-41-7")
ALANINE_ZWITTERION = record("CHEBI:4", "L-alanine zwitterion", ALANINE_KEY, charges=(1, -1))


class TestRanking:
    @pytest.mark.parametrize("records", [(ETHANOL, PVA), (PVA, ETHANOL)])
    def test_the_molecule_comes_before_the_polymer(self, sdf, records):
        chebi = sdf(*records)
        assert chebi.search_by_inchikey(ETHANOL_KEY)["ChEBI NAME"] == "ethanol"
        assert chebi.search_by_inchi(ETHANOL_INCHI)["ChEBI NAME"] == "ethanol"

    def test_every_entry_can_be_reached(self, sdf):
        chebi = sdf(PVA, ETHANOL)
        assert chebi.get_ids_by_inchikey(ETHANOL_KEY) == ["CHEBI:1", "CHEBI:2"]
        assert chebi.get_ids_by_inchi(ETHANOL_INCHI) == ["CHEBI:1", "CHEBI:2"]
        assert chebi.get_ids_by_inchikey("NOTAKEYNOTAKEY-UHFFFAOYSA-N") == []

    @pytest.mark.parametrize("records", [(ALANINE, ALANINE_ZWITTERION), (ALANINE_ZWITTERION, ALANINE)])
    def test_the_neutral_entry_comes_before_the_zwitterion(self, sdf, records):
        assert sdf(*records).search_by_inchikey(ALANINE_KEY)["CAS Registry Numbers"] == "56-41-7"

    def test_a_charged_query_finds_the_zwitterion(self, sdf):
        chebi = sdf(ALANINE, ALANINE_ZWITTERION)
        assert chebi.search_by_inchikey(ALANINE_KEY, charged_atoms=2)["ChEBI NAME"] == "L-alanine zwitterion"

    def test_a_charged_query_does_not_prefer_a_polymer(self, sdf):
        ionomer = record("CHEBI:5", "ionomer", ETHANOL_KEY, sgroup="SRU", charges=(1, -1))
        assert sdf(ETHANOL, ionomer).get_ids_by_inchikey(ETHANOL_KEY, charged_atoms=2)[0] == "CHEBI:1"

    def test_star_rating_then_cas_number_then_file_order(self, sdf):
        two_star = record("CHEBI:10", "two stars", ETHANOL_KEY, star=2, cas="64-17-5")
        no_cas = record("CHEBI:11", "no number", ETHANOL_KEY)
        no_cas_later = record("CHEBI:12", "no number, later", ETHANOL_KEY)
        with_cas = record("CHEBI:13", "number", ETHANOL_KEY, cas="64-17-5")
        chebi = sdf(two_star, no_cas, no_cas_later, with_cas)
        assert chebi.get_ids_by_inchikey(ETHANOL_KEY) == ["CHEBI:13", "CHEBI:11", "CHEBI:12", "CHEBI:10"]


class TestPolymerMark:
    @pytest.mark.parametrize("sgroup", ["SRU", "COP", "MON", "MOD", "CRO", "GRA", "MER", "ANY"])
    def test_polymer_groups(self, sgroup):
        assert is_polymer_molfile(f"M  STY  2   1 DAT   2 {sgroup}\nM  END\n")

    @pytest.mark.parametrize("sgroup", ["MUL", "DAT", "SUP", "GEN"])
    def test_other_groups(self, sgroup):
        assert not is_polymer_molfile(f"M  STY  1   1 {sgroup}\nM  END\n")

    def test_the_mark_does_not_leak_into_the_next_record(self, sdf):
        chebi = sdf(PVA, ETHANOL)
        assert chebi.is_polymer("CHEBI:2") and chebi.is_polymer("2")
        assert not chebi.is_polymer("CHEBI:1")


class TestIndexFile:
    def test_an_index_with_one_id_per_key_is_rebuilt(self, sdf):
        chebi = sdf(ETHANOL, PVA)
        old = {"id_to_offset": {}, "inchikey_to_id": {ETHANOL_KEY: "CHEBI:2"},
               "_meta": {**chebi.index["_meta"], "format_version": 2}}
        with open(chebi.index_path, "wb") as f:
            pickle.dump(old, f)
        reopened = ChebiSDF(sdf_path=chebi.sdf_path, auto_download=False)
        assert reopened.search_by_inchikey(ETHANOL_KEY)["ChEBI NAME"] == "ethanol"


class TestSkeletonSearch:
    def test_a_polymer_is_the_last_match(self, sdf):
        polymer_only = record("CHEBI:20", "polymer", "LFQSCWFLJHTTHZ-AAAAAAAASA-N", sgroup="SRU")
        rows = chebi_skeleton_search(sdf(polymer_only, PVA, ETHANOL), ETHANOL_KEY[:14])
        assert [row["ChEBI NAME"] for row in rows] == ["ethanol", "polymer"]


@pytest.mark.skipif(not is_present("chebi"), reason="ChEBI SDF not installed")
class TestInstalledRelease:
    @pytest.fixture(scope="class")
    def chebi(self):
        return ChebiSDF(auto_download=False)

    def test_no_molecule_is_hidden_by_a_polymer(self, chebi):
        hidden = [key for key, ids in chebi.index["inchikey_to_ids"].items()
                  if chebi.is_polymer(ids[0]) and not all(map(chebi.is_polymer, ids))]
        assert hidden == []

    def test_every_entry_with_a_key_is_listed(self, chebi):
        listed = [i for ids in chebi.index["inchikey_to_ids"].values() for i in ids]
        assert len(listed) == len(set(listed)) > len(chebi.index["inchikey_to_ids"])
