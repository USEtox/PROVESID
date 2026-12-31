"""Tests for the chebifier taxonomy backend (provesid.taxonomy).

Every test here runs **without** the optional ``chebifier`` extra installed. They
exercise the guard/feature-detection, the storage redirect, the index patch,
prediction normalisation, the tidy-schema row building and ``to_labels``.

There are deliberately no end-to-end classification tests: chebifier's full model
stack is heavy to install (see ``scripts/install_chebifier.sh``) and the suite
must not depend on it. See the note at the end of this file.
"""

import os
import sys
import types

import pandas as pd
import pytest

from provesid.taxonomy import (
    CHEBIFIER_PINNED_VERSION,
    TAXONOMY_COLUMNS,
    ChebifierClassifier,
    ChebifierMissingError,
    _build_element_class_mapping,
    _configure_chebifier_storage,
    chebifier_available,
    default_ensemble_available,
    ensure_element_class_mappings,
    ensure_v244_indices,
    missing_ensemble_modules,
)


class TestFeatureDetection:
    """The optional dependency must be detectable and guarded cleanly."""

    def test_chebifier_available_is_bool(self):
        assert isinstance(chebifier_available(), bool)

    def test_missing_ensemble_modules_lists_module_names(self):
        """The report of what is missing must be a list of module names."""
        missing = missing_ensemble_modules()
        assert isinstance(missing, list)
        assert all(isinstance(name, str) and name for name in missing)

    def test_default_ensemble_available_agrees_with_missing_list(self):
        assert default_ensemble_available() == (missing_ensemble_modules() == [])

    def test_full_ensemble_implies_chebifier_itself(self):
        """A complete ensemble necessarily includes chebifier.

        The converse must not be assumed: `pip install 'provesid[chebifier]'`
        provides chebifier but not the graph, rule-based and c3p model packages,
        so `chebifier_available()` alone does not mean classification will work.
        These two functions exist so callers can tell the difference up front
        instead of hitting a bare ModuleNotFoundError at predict time.
        """
        if default_ensemble_available():
            assert chebifier_available()

    def test_missing_extra_raises_actionable_error(self):
        """Without chebifier, classify raises ChebifierMissingError (not ImportError)."""
        if chebifier_available():
            pytest.skip("chebifier is installed; missing-extra path not exercised")
        # use_cache=False forces the ensemble to load (bypassing the shared,
        # cross-environment on-disk cache), so the guard is actually exercised.
        clf = ChebifierClassifier(use_cache=False)
        with pytest.raises(ChebifierMissingError) as exc:
            clf.classify(["c1ccccc1"])
        assert "install" in str(exc.value).lower()


class TestStorageRedirect:
    """Model caches must be redirected under the PROVESID dataset dir."""

    def test_configure_sets_env_when_unset(self, tmp_path, monkeypatch):
        for var in ("HF_HOME", "HF_HUB_CACHE", "TORCH_HOME"):
            monkeypatch.delenv(var, raising=False)
        base = _configure_chebifier_storage(str(tmp_path))
        assert base == str(tmp_path)
        assert os.environ["HF_HOME"] == os.path.join(str(tmp_path), "huggingface")
        assert os.environ["TORCH_HOME"] == os.path.join(str(tmp_path), "torch")

    def test_configure_respects_existing_env(self, tmp_path, monkeypatch):
        monkeypatch.setenv("HF_HOME", "/already/set")
        _configure_chebifier_storage(str(tmp_path))
        assert os.environ["HF_HOME"] == "/already/set"

    def test_configure_honors_provesid_data_dir(self, tmp_path, monkeypatch):
        for var in ("HF_HOME", "HF_HUB_CACHE", "TORCH_HOME"):
            monkeypatch.delenv(var, raising=False)
        monkeypatch.setenv("PROVESID_DATA_DIR", str(tmp_path))
        base = _configure_chebifier_storage(None)
        assert str(tmp_path) in base


class TestIndexPatch:
    """The v244 index compatibility helper must be safe to call anywhere."""

    def test_ensure_v244_indices_noop_without_chebai_graph(self):
        if pytest.importorskip is None:  # pragma: no cover
            pass
        try:
            import chebai_graph  # noqa: F401
            installed = True
        except ImportError:
            installed = False
        result = ensure_v244_indices()
        if not installed:
            assert result == {}
        else:
            # Idempotent: after one call, a second call reports everything "ok".
            ensure_v244_indices()
            second = ensure_v244_indices()
            assert all(v in {"ok", "missing"} for v in second.values())


class _Graph:
    """The part of the ChEBI graph the mapping reads: nodes with a name."""

    def __init__(self, *names):
        self.nodes = {str(i): {"name": name} for i, name in enumerate(names)}


class TestElementClassMapping:
    """T-1: the last class whose name contained the words used to win."""

    @pytest.mark.parametrize("backwards", [False, True])
    def test_only_the_exact_class_counts(self, backwards):
        names = ["organic molecular entity", "carbon group molecular entity",
                 "zinc molecular entity", "zinc molecular entity cation", None,
                 "hydrogen molecular entity",
                 "organoiodine compound", "organoiodine heterocyclic compound",
                 "organophosphorus compound"]
        graph = _Graph(*(reversed(names) if backwards else names))
        named = {i: node["name"] for i, node in graph.nodes.items()}

        entities = _build_element_class_mapping(graph, "XMolecularEntityClassifier")
        assert {n: named[i] for n, i in entities.items()} == {
            6: "organic molecular entity", 30: "zinc molecular entity"}
        organo = _build_element_class_mapping(graph, "OrganoXCompoundClassifier")
        assert {n: named[i] for n, i in organo.items()} == {53: "organoiodine compound"}

    def test_files_of_an_earlier_version_are_replaced(self, tmp_path, monkeypatch):
        """A file was never written again, so an upgrade kept the wrong classes."""
        utils = types.ModuleType("chebifier.utils")
        utils.load_chebi_graph = lambda: _Graph("organic molecular entity")
        monkeypatch.setitem(sys.modules, "chebifier", types.ModuleType("chebifier"))
        monkeypatch.setitem(sys.modules, "chebifier.utils", utils)
        folder = tmp_path / "data" / "chebi_v244"
        folder.mkdir(parents=True)
        name = "XMolecularEntityClassifier"
        mapping = folder / f"{name}_element_class_mapping.csv"
        mapping.write_text("element_num,chebi_id\n6,wrong\n")

        assert ensure_element_class_mappings(str(tmp_path))[name] == "written"
        assert mapping.read_text().split() == ["element_num,chebi_id", "6,0"]
        assert ensure_element_class_mappings(str(tmp_path))[name] == "ok"


class TestPredictionNormalisation:
    """Different chebifier return shapes collapse to {id: confidence}."""

    def test_none_prediction(self):
        assert ChebifierClassifier._normalize_prediction(None) == {}

    def test_list_of_ids(self):
        norm = ChebifierClassifier._normalize_prediction(["22712", 33655])
        assert norm == {"22712": None, "33655": None}

    def test_dict_with_scores(self):
        norm = ChebifierClassifier._normalize_prediction({"22712": 0.9, "33655": None})
        assert norm == {"22712": 0.9, "33655": None}


class TestRowAndLabels:
    """Row assembly and to_labels operate on plain data (no model needed)."""

    def _classifier(self):
        return ChebifierClassifier(use_cache=False, resolve_names=False)

    def test_build_row_schema_and_join(self):
        row = self._classifier()._build_row(
            "c1ccccc1", "UHOVQNZJYSORNB-UHFFFAOYSA-N",
            {"22712": None, "33655": None},
        )
        assert set(row) == set(TAXONOMY_COLUMNS)
        assert row["source"] == "chebifier"
        assert row["chebi_ids"] == "22712|33655"
        assert row["chebi_names"] is None
        assert row["confidence"] is None
        # ClassyFire levels are empty for this backend
        assert row["kingdom"] is None and row["class"] is None

    def test_build_row_with_confidence(self):
        row = self._classifier()._build_row(
            "c1ccccc1", "KEY", {"22712": 0.9, "33655": 0.5}
        )
        assert row["confidence"] == "0.9|0.5"

    def test_build_row_empty_prediction(self):
        row = self._classifier()._build_row("c1ccccc1", "KEY", {})
        assert row["chebi_ids"] is None

    def test_to_labels(self):
        df = pd.DataFrame(
            [{"inchikey": "KEY1", "chebi_ids": "a|b"},
             {"inchikey": "KEY2", "chebi_ids": "c"}]
        )
        labels = ChebifierClassifier.to_labels(df, level="chebi_ids")
        assert labels == {"KEY1": "a|b", "KEY2": "c"}

    def test_to_labels_unknown_level_raises(self):
        df = pd.DataFrame([{"inchikey": "KEY", "chebi_ids": "a"}])
        with pytest.raises(KeyError):
            ChebifierClassifier.to_labels(df, level="nope")


class _FakeEnsemble:
    """Stands in for chebifier: records its batches, fails what it is told to."""

    def __init__(self, answers, on_run=None):
        self.answers = answers
        self.batches = []
        self.on_run = on_run

    def predict_smiles_list(self, smiles_list):
        self.batches.append(list(smiles_list))
        if self.on_run:
            self.on_run()
        return [self.answers.get(smiles) for smiles in smiles_list]


ANSWERS = {"CCO": ["30879", "33822"], "OCC": ["30879", "33822"], "c1ccccc1": ["22712"], "[He]": []}


@pytest.fixture
def make_classifier(tmp_path, monkeypatch):
    """Classifiers on a fake ensemble, sharing one throwaway cache and data folder."""
    monkeypatch.setenv("PROVESID_CACHE_DIR", str(tmp_path / "cache"))
    # The classifier points these at its data folder; restore them afterwards.
    for var in ("HF_HOME", "HF_HUB_CACHE", "TORCH_HOME"):
        monkeypatch.setenv(var, str(tmp_path / "unused"))
    (tmp_path / "data").mkdir()

    def make(answers=ANSWERS, on_run=None, **kwargs):
        clf = ChebifierClassifier(data_dir=str(tmp_path), **kwargs)
        clf._ensemble = _FakeEnsemble(answers, on_run)
        return clf

    return make


@pytest.mark.unit
class TestPredictionCache:
    """T-2: the cache must not mix configurations or keep a failure."""

    def test_a_second_classifier_reads_the_first_ones_predictions(self, make_classifier):
        first, second = make_classifier(), make_classifier()
        one = first.classify(["CCO", "c1ccccc1"])
        two = second.classify(["CCO", "c1ccccc1"])
        assert first._ensemble.batches == [["CCO", "c1ccccc1"]]
        assert second._ensemble.batches == []
        pd.testing.assert_frame_equal(one, two)

    def test_two_configurations_do_not_share_predictions(self, make_classifier):
        """Every custom configuration used to have the one key ``"custom"``."""
        a = make_classifier({"CCO": ["1"]}, model_configs={"electra": {"model_weight": 1}})
        b = make_classifier({"CCO": ["2"]}, model_configs={"electra": {"model_weight": 100}})
        assert a.classify("CCO").loc[0, "chebi_ids"] == "1"
        assert b.classify("CCO").loc[0, "chebi_ids"] == "2"

    def test_a_configuration_file_counts_by_its_content(self, make_classifier, tmp_path):
        path = tmp_path / "ensemble.yml"
        path.write_text("electra: {model_weight: 1}")
        before = make_classifier(model_configs=str(path))._configuration_signature()
        assert make_classifier(model_configs=str(path))._configuration_signature() == before
        path.write_text("electra: {model_weight: 100}")
        assert make_classifier(model_configs=str(path))._configuration_signature() != before

    @pytest.mark.parametrize("options", [
        {"with_scores": True}, {"exclude_models": ["c3p"]}, {"model_configs": {}}])
    def test_every_option_that_changes_the_result_changes_the_key(self, make_classifier, options):
        plain = make_classifier()._configuration_signature()
        assert make_classifier(**options)._configuration_signature() != plain

    def test_the_order_of_excluded_models_does_not_matter(self, make_classifier):
        one = make_classifier(exclude_models=["c3p", "chemlog"])
        two = make_classifier(exclude_models=["chemlog", "c3p"])
        assert one._configuration_signature() == two._configuration_signature()

    def test_an_upgraded_model_package_changes_the_key(self, make_classifier, monkeypatch):
        clf = make_classifier()
        before = clf._configuration_signature()
        monkeypatch.setattr("provesid.taxonomy._installed_version", lambda name: "99.0")
        assert clf._configuration_signature() != before

    def test_corrected_element_mappings_retire_the_old_predictions(self, make_classifier, tmp_path):
        """T-1: wrong mapping files gave wrong classes, which outlived the fix."""
        folder = tmp_path / "data" / "chebi_v244"
        folder.mkdir()
        mapping = folder / "XMolecularEntityClassifier_element_class_mapping.csv"
        mapping.write_text("element_num,chebi_id\n7,wrong\n")
        make_classifier({"CCO": ["wrong"]}).classify("CCO")
        mapping.write_text("element_num,chebi_id\n7,right\n")
        assert make_classifier({"CCO": ["right"]}).classify("CCO").loc[0, "chebi_ids"] == "right"

    def test_mappings_written_during_the_run_are_part_of_the_key(self, make_classifier, tmp_path):
        """The first run writes the mapping files, and must be found by the second."""
        def write_mapping():
            folder = tmp_path / "data" / "chebi_v244"
            folder.mkdir()
            (folder / "XMolecularEntityClassifier_element_class_mapping.csv").write_text("x")

        make_classifier(on_run=write_mapping).classify("CCO")
        second = make_classifier()
        second.classify("CCO")
        assert second._ensemble.batches == []

    def test_a_failed_prediction_is_tried_again(self, make_classifier, caplog):
        """A failure was stored as "belongs to no class", for good."""
        assert make_classifier({}).classify("CCO").loc[0, "chebi_ids"] is None
        assert "No model could classify 1 of 1 structures: CCO" in caplog.text
        assert make_classifier().classify("CCO").loc[0, "chebi_ids"] == "30879|33822"

    def test_a_structure_in_no_class_is_kept(self, make_classifier):
        """No class is an answer, unlike a failure."""
        assert make_classifier().classify("[He]").loc[0, "chebi_ids"] is None
        again = make_classifier()
        again.classify("[He]")
        assert again._ensemble.batches == []

    def test_a_repeated_structure_is_classified_once(self, make_classifier):
        clf = make_classifier()
        table = clf.classify(["CCO", "c1ccccc1", "OCC", "CCO"])
        assert clf._ensemble.batches == [["CCO", "c1ccccc1"]]
        assert table["smiles"].tolist() == ["CCO", "c1ccccc1", "OCC", "CCO"]
        assert table["chebi_ids"].tolist() == ["30879|33822", "22712", "30879|33822", "30879|33822"]

    def test_without_the_cache_each_spelling_is_run_and_nothing_is_stored(self, make_classifier):
        clf = make_classifier(use_cache=False)
        clf.classify(["CCO", "OCC", "CCO"])
        assert clf._ensemble.batches == [["CCO", "OCC"]]
        assert clf.cache.info()["entries"] == 0

    def test_a_smiles_that_does_not_parse_is_not_stored(self, make_classifier):
        clf = make_classifier({"not a smiles": ["1"]})
        clf.classify(["not a smiles", "not a smiles"])
        assert clf._ensemble.batches == [["not a smiles"]]
        assert clf.cache.info()["entries"] == 0


@pytest.mark.unit
class TestClassNames:
    """Names come from the ontology snapshot, not from the ChEBI web service."""

    def test_names_are_read_once_and_without_the_network(self, make_classifier, monkeypatch):
        reads = []

        def names(data_dir):
            reads.append(data_dir)
            return {"30879": "alcohol", "22712": "benzenes"}

        monkeypatch.setattr("provesid.taxonomy.chebi_class_names", names)
        monkeypatch.setattr("provesid.chebi.ChEBI.get_compound",
                            lambda *a, **k: pytest.fail("asked the ChEBI service"))
        clf = make_classifier(resolve_names=True)
        table = clf.classify(["CCO", "c1ccccc1", "[He]"])
        assert table["chebi_names"].fillna("").tolist() == ["alcohol|CHEBI:33822", "benzenes", ""]
        assert len(reads) == 1


@pytest.mark.unit
def test_the_version_is_the_installed_one(monkeypatch):
    """chebifier has no ``__version__``, so this always said the pinned version."""
    import importlib.metadata

    monkeypatch.setattr(importlib.metadata, "version", lambda name: "1.2.1")
    assert ChebifierClassifier().chebifier_version == "1.2.1"


class TestPinnedVersion:
    def test_pinned_version_constant(self):
        assert CHEBIFIER_PINNED_VERSION == "1.2.2"


# There are deliberately no end-to-end classification tests. chebifier is an
# optional extra whose full model stack (transformer, graph/GNN, rule-based and
# c3p models) is heavy to install and needs a torch-version-matched torch_scatter
# wheel -- see scripts/install_chebifier.sh -- so the suite does not depend on it.
# The tests above cover everything reachable without the extra: the guard, the
# storage redirect, the index patch, prediction normalisation and the tidy
# output schema. To exercise real classification, run the example notebook or:
#
#     python -c "from provesid import classify_chebifier; \
#                print(classify_chebifier(['c1ccccc1']))"
