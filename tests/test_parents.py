"""Parent compounds (S-11 and S-6 of ``opus_audit.md``)."""

import pytest
from rdkit import Chem

from provesid.parents import (
    PARENT_STATUSES,
    compile_salt_patterns,
    parent_keys,
    parent_structure,
    same_parent,
    strip_salts,
)

PAMOIC = "O=C(O)c1cc2ccccc2c(Cc2c(O)c(C(=O)O)cc3ccccc23)c1O"
PICRIC = "O=[N+]([O-])c1cc([N+](=O)[O-])c(O)c([N+](=O)[O-])c1"
OLEIC = "CCCCCCCCC=CCCCCCCCC(=O)O"
STEARIC = "CCCCCCCCCCCCCCCCCC(=O)O"
IMIPRAMINE = "CN(C)CCCN1c2ccccc2CCc2ccccc21"
PROPRANOLOL = "CC(C)NCC(O)COc1cccc2ccccc12"


def key(smiles):
    return Chem.MolToInchiKey(Chem.MolFromSmiles(smiles))


# (salt, its parent)
SALTS = [
    # An organic acid larger than, or as large as, its partner.
    (f"{IMIPRAMINE}.{IMIPRAMINE}.{PAMOIC}", IMIPRAMINE),
    (f"CN1CCCC1.{PAMOIC}", "CN1CCCC1"),
    (f"CC1CCN(C)C1.{PICRIC}", "CC1CCN(C)C1"),
    (f"C1COCCN1.{STEARIC}", "C1COCCN1"),
    ("NCc1ccccc1.OC(=O)c1ccccc1", "NCc1ccccc1"),
    # Inorganic counter-ions, hydrates and solvates.
    (f"{IMIPRAMINE}.Cl", IMIPRAMINE),
    (f"{PROPRANOLOL}.Br.O", PROPRANOLOL),
    (f"{PROPRANOLOL}.CCO", PROPRANOLOL),
    ("CC(C)Cc1ccc(C(C)C(=O)[O-])cc1.[Na+]", "CC(C)Cc1ccc(C(C)C(=O)O)cc1"),
    ("N=C(N)N.Cl", "N=C(N)N"),
    # The acid is on the salt list itself, so ChEMBL's pipeline alone strips nothing.
    ("CCCCCCCCC=CCCCCCCCC(=O)[O-].[Na+]", OLEIC),
    ("[Na+].[Na+].O=C([O-])c1cc2ccccc2c(Cc2c(O)c(C(=O)[O-])cc3ccccc23)c1O", PAMOIC),
    ("CC(=O)[O-].[Na+]", "CC(=O)O"),
    ("[Na+].[Cl-].CC(=O)O", "CC(=O)O"),
    ("[NH4+].CC(=O)[O-]", "CC(=O)O"),
    ("C[N+](C)(C)CCO.[Cl-]", "C[N+](C)(C)CCO"),
    ("N[C@@H](CCC(=O)[O-])C(=O)O.O.[Na+]", "N[C@@H](CCC(=O)O)C(=O)O"),
    # RDKit's list used to leave the bare metal here.
    ("[Ba+2].O=C([O-])C(O)C(O)C(=O)[O-]", "O=C(O)C(O)C(O)C(=O)O"),
    # Drawn as a covalent bond.
    ("CCCCO[Na]", "CCCCO"),
    # A charge is all there is to remove.
    ("CC(=O)[O-]", "CC(=O)O"),
]


class TestParentStructure:
    @pytest.mark.parametrize("salt, parent", SALTS)
    def test_found(self, salt, parent):
        found = parent_structure(salt)
        assert found.status == "found" and found.fragments == (found.smiles,)
        assert key(found.smiles) == key(parent)

    @pytest.mark.parametrize("smiles", [
        "CC(=O)Oc1ccccc1C(=O)O",
        "[NH3+]CC(=O)[O-]",                        # a zwitterion has the neutral form's key
        "O=C(O)[C@H](O)[C@@H](O)C(=O)O",           # ChEMBL would flatten tartaric acid
        "[2H]C([2H])([2H])O",                      # and remove the label
        "CCO",
    ])
    def test_unchanged(self, smiles):
        found = parent_structure(smiles)
        assert found.status == "unchanged" and found.smiles == Chem.CanonSmiles(smiles)

    def test_stereo_and_isotopes_survive_salt_removal(self):
        assert strip_salts("[Na+].O=C([O-])[C@H](O)[C@@H](O)C(=O)O") == Chem.CanonSmiles(
            "O=C(O)[C@H](O)[C@@H](O)C(=O)O")
        assert "[2H]" in strip_salts("[2H]C([2H])([2H])Oc1ccccc1CN.Cl")

    @pytest.mark.parametrize("smiles, fragments", [
        (f"{OLEIC}.NCCO", {OLEIC, "NCCO"}),
        ("CC(C)NC(=O)NS(=O)(=O)c1ccc(Cl)cc1.C1CCNCC1",
         {"CC(C)NC(=O)NS(=O)(=O)c1ccc(Cl)cc1", "C1CCNCC1"}),
    ])
    def test_ambiguous_lists_the_candidates(self, smiles, fragments):
        found = parent_structure(smiles)
        assert found.status == "ambiguous" and found.smiles is None
        assert {key(f) for f in found.fragments} == {key(f) for f in fragments}

    @pytest.mark.parametrize("smiles, status", [
        ("[Cu+2].O=C([O-])C=CC(=O)[O-]", "metal"),
        ("[Fe+2].c1cc[cH-]c1.c1cc[cH-]c1", "metal"),
        ("[Na+].[Cl-]", "inorganic"),
        ("[Na+].[Na+].O=C([O-])[O-]", "inorganic"),
        ("[K+].[C-]#N", "inorganic"),
        ("O", "inorganic"),
    ])
    def test_no_parent(self, smiles, status):
        assert parent_structure(smiles) == (status, None, ())

    @pytest.mark.parametrize("smiles", [None, "", float("nan"), "not a smiles"])
    def test_nothing_to_read(self, smiles):
        assert parent_structure(smiles) == (None, None, ())

    def test_every_status_is_documented(self):
        assert set(PARENT_STATUSES) == {"unchanged", "found", "ambiguous", "metal", "inorganic"}


class TestExtraPatterns:
    ACID = "OC(=O)C1CCC1"

    def test_they_add_to_the_default_list(self):
        smiles = f"{IMIPRAMINE}.{self.ACID}.Cl"
        assert parent_structure(smiles).status == "ambiguous"
        assert key(strip_salts(smiles, [self.ACID])) == key(IMIPRAMINE)

    def test_an_unbracketed_pattern_works_and_matches_the_anion(self):
        smiles = "C[N+](C)(C)CCCCCC.O=C([O-])C1CCC1"
        assert strip_salts(smiles, [self.ACID]) == "CCCCCC[N+](C)(C)C"

    def test_only_whole_fragments_are_removed(self):
        assert strip_salts("CC(=O)Oc1ccccc1C(=O)O.Cl", ["CC(=O)O"]) == "CC(=O)Oc1ccccc1C(=O)O"

    def test_patterns_that_would_remove_everything_are_ignored(self):
        assert strip_salts("CCCCC", ["CCCCC"]) == "CCCCC"

    def test_an_invalid_pattern_is_an_error(self):
        with pytest.raises(ValueError, match="SMARTS"):
            compile_salt_patterns(["CC(=O"])
        with pytest.raises(ValueError, match="SMARTS"):
            strip_salts("CCO", ["CC(=O"])


class TestParentKeys:
    @pytest.mark.parametrize("left, right", [
        ("CC(=O)[O-].[Na+]", "CC(=O)O"),
        (f"{IMIPRAMINE}.{PAMOIC}", f"{IMIPRAMINE}.Cl"),
        ("C[C@H](O)C(=O)O", "CC(O)C(=O)O"),
        ("CC(=O)CC(C)=O", "CC(=O)C=C(C)O"),                           # keto and enol
        ("[Cu+2].[O-]S(=O)(=O)[O-].O.O.O", "[Cu+2].[O-]S(=O)(=O)[O-]"),
        # A complex as metal ion and anion, and as metal and acid.
        ("[Fe+3].[Na+].[O-]C(=O)CN(CC(=O)[O-])CC(=O)[O-]", "[Fe].[Na+].OC(=O)CN(CC(=O)O)CC(=O)O"),
        ("[Mn+2].[H+].[O-]C(=O)c1ccccc1[O-]", "[Mn].OC(=O)c1ccccc1O"),
        # Ring and chain: glucose, fructose, maltose, 2-deoxyribose, glucosamine.
        ("OCC1OC(O)C(O)C(O)C1O", "O=CC(O)C(O)C(O)C(O)CO"),
        ("OCC1(O)OCC(O)C(O)C1O", "O=C(CO)C(O)C(O)C(O)CO"),
        ("OCC1(O)OC(CO)C(O)C1O", "O=C(CO)C(O)C(O)C(O)CO"),
        ("OCC1OC(OC2C(O)C(O)C(O)OC2CO)C(O)C(O)C1O",
         "O=CC(O)C(O)C(OC1OC(CO)C(O)C(O)C1O)C(O)CO"),
        ("OCC1OC(O)CC1O", "O=CCC(O)C(O)CO"),
        ("NC1C(O)OC(CO)C(O)C1O.Cl", "NC(C=O)C(O)C(O)C(O)CO"),
    ])
    def test_forms_of_one_compound(self, left, right):
        assert parent_keys(left) and parent_keys(left) == parent_keys(right)

    @pytest.mark.parametrize("left, right", [
        (f"{IMIPRAMINE}.{PAMOIC}", f"CN1CCCC1.{PAMOIC}"),             # two drugs, one acid
        ("O=CC(O)C(O)C(O)C(O)CO", "O=C(CO)C(O)C(O)C(O)CO"),           # glucose, fructose
        ("[Cu+2].[O-]S(=O)(=O)[O-]", "[Zn+2].[O-]S(=O)(=O)[O-]"),
        ("[Cu+2].[Cl-].[Cl-]", "[Cu+2].[Br-].[Br-]"),
        ("OC1CCCCO1", "O=CCCCCO"),                                    # no sugar: left alone
        (f"{OLEIC}.NCCO", f"{OLEIC}.C1CCNCC1"),
    ])
    def test_different_compounds(self, left, right):
        assert not same_parent(parent_keys(left), parent_keys(right))

    def test_a_mixture_agrees_with_each_of_its_parts(self):
        mixture = parent_keys(f"{OLEIC}.NCCO")
        assert same_parent(mixture, parent_keys(OLEIC)) and same_parent(parent_keys("NCCO"), mixture)

    @pytest.mark.parametrize("smiles", [None, "not a smiles"])
    def test_nothing_agrees_with_nothing(self, smiles):
        assert parent_keys(smiles) == frozenset()
        assert not same_parent(parent_keys(smiles), parent_keys(smiles))
