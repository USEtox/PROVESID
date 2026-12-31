"""Chemical taxonomy classification backends for PROVESID.

This module provides high-level "give me chemical-class labels for these
structures" capabilities on top of PROVESID's identifier resolution. The first
backend implemented here is
[`ChebifierClassifier`][provesid.taxonomy.ChebifierClassifier], a wrapper
around the offline, AI-based ChEB-AI ``chebifier`` ensemble that assigns ChEBI
ontology classes to molecules.

``chebifier`` is a heavy, optional dependency (it pulls in PyTorch and, for the
graph models, part of the PyG stack). It is therefore **not** a core requirement
of PROVESID; install it with::

    bash scripts/install_chebifier.sh

which wraps ``pip install 'chebifier[models]'`` plus the ``torch_scatter`` wheel
the graph models need from the PyG index.

See ``docs/guide/chebifier.md`` for the full installation story and known issues, and
``plans/2026-07-02-chemical-taxonomy-classyfire-chebifier.md`` (§10) for the
design rationale.

Key design points (mirrors the PROVESID conventions):

* **Optional + lazily imported.** Importing
  [`provesid.taxonomy`][provesid.taxonomy] never requires PyTorch.
  ``chebifier`` is imported only when a
  [`ChebifierClassifier`][provesid.taxonomy.ChebifierClassifier] actually needs
  it, and a missing install raises a clear
  [`ChebifierMissingError`][provesid.taxonomy.ChebifierMissingError] rather
  than a raw ``ModuleNotFoundError``.
* **Systemwide model storage.** Model weights are redirected to the shared
  per-user PROVESID dataset directory
  ([`provesid.utils.user_dataset_path`][provesid.utils.user_dataset_path],
  overridable with ``PROVESID_DATA_DIR``) so a single copy is reused across all
  virtual environments on the machine, exactly like the other large PROVESID
  datasets.
* **InChIKey-keyed, resumable cache.** Each structure is classified once and
  the prediction kept on disk
  ([`ResultStore`][provesid.cache.ResultStore]), under the InChIKey and
  everything else the prediction depends on: the ensemble's configuration, the
  installed versions of its packages and the element-to-class mapping files. A
  re-run over the same chemicals never loads the model. Failed predictions are
  not kept.
* **Self-healing checkpoint compatibility.** chebifier's graph checkpoints
  require chebai-graph's property index vocabularies in a specific (older) state.
  ``chebifier[models]==1.2.2`` pins a matching ``chebai-graph``, and
  [`ensure_v244_indices`][provesid.taxonomy.ensure_v244_indices] restores the
  indices if a drifted version is installed over it.
"""

from __future__ import annotations

import contextlib
import csv
import hashlib
import importlib.metadata
import importlib.util
import json
import logging
import os
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Union

import pandas as pd

from .cache import ResultStore
from .search import normalize_structure
from .utils import user_cache_path, user_dataset_path

logger = logging.getLogger(__name__)

CHEBIFIER_PINNED_VERSION = "1.2.2"
"""chebifier release this backend is validated against (see docs/guide/chebifier.md)."""

TAXONOMY_COLUMNS = [
    "inchikey",
    "smiles",
    "kingdom",
    "superclass",
    "class",
    "subclass",
    "chebi_ids",
    "chebi_names",
    "source",
    "confidence",
]
"""Columns of the tidy taxonomy table returned by ``classify`` (shared with the
planned ClassyFire backend, hence the ClassyFire-only level columns).
"""

# ---------------------------------------------------------------------------
# chebai-graph property-index compatibility (v244 checkpoints)
# ---------------------------------------------------------------------------
# chebifier ships GNN checkpoints ("v244") whose edge/node feature widths are
# fixed by chebai-graph's one-hot property vocabularies. A chebai-graph commit
# (ea77f36, 2026-03-02, first released in chebai-graph 1.1.0) appended tokens to
# three of them, widening the graph feature vectors and breaking checkpoint
# loading with "mat1 and mat2 shapes cannot be multiplied". These are the
# pre-drift (commit 677d44b) contents that match the v244 checkpoints; they are
# also what chebai-graph 1.0.0 -- the version chebifier[models] pins -- ships,
# so the check below is a no-op on a clean install.
_V244_PROPERTY_INDICES: Dict[str, List[str]] = {
    "BondType": ["DATIVE", "SINGLE", "AROMATIC", "TRIPLE", "DOUBLE"],
    "AtomNumHs": ["0", "3", "2", "4", "1", "5", "6"],
    "NumAtomBonds": ["0", "1", "2", "4", "5", "3", "6", "8", "7", "10", "12"],
}


class ChebifierError(Exception):
    """
    Base class for errors raised by the chebifier taxonomy backend.

    Raised on its own for a bad ensemble configuration, such as an
    ``exclude_models`` name the ensemble does not have.

    Examples:
        >>> ChebifierClassifier(exclude_models=["no_such_model"]).ensemble  # doctest: +SKIP
        Traceback (most recent call last):
        ...
        provesid.taxonomy.ChebifierError: exclude_models names not in the ensemble configuration: ['no_such_model']. ...
    """


class ChebifierMissingError(ChebifierError):
    """
    Raised when the optional ``chebifier`` dependency is not installed.

    Raised when the ensemble is first built, not on import or construction;
    check [`chebifier_available`][provesid.taxonomy.chebifier_available] first
    to avoid it.

    Examples:
        >>> issubclass(ChebifierMissingError, ChebifierError)
        True
    """


def chebifier_available() -> bool:
    """Return whether the optional ``chebifier`` package is importable.

    This is a cheap check (it does not import PyTorch or load any model) suitable
    for feature-detection and for skipping tests when the extra is absent.

    Returns:
        ``True`` if ``chebifier`` can be imported, ``False`` otherwise.

    Examples:
        >>> from provesid.taxonomy import chebifier_available
        >>> isinstance(chebifier_available(), bool)
        True
    """
    return importlib.util.find_spec("chebifier") is not None


_DEFAULT_ENSEMBLE_MODULES = (
    "chebifier",
    "chebai",         # electra transformer model
    "chebai_graph",   # graph (GNN) models
    "chemlog",        # rule-based models
    "chemlog_extra",  # chemlog_element / chemlog_organox models
    "c3p",            # c3p model
)
"""Modules the *default* chebifier ensemble needs, beyond ``chebifier`` itself.
``pip install 'provesid[chebifier]'`` (i.e. ``chebifier[models]``) installs all
of them; the graph models additionally need ``torch_scatter`` from the PyG wheel
index, which is what ``scripts/install_chebifier.sh`` adds. Missing any of these
makes the default ensemble fail at predict time with a bare
``ModuleNotFoundError``.
"""


def _installed_version(package: str) -> Optional[str]:
    """The installed version of a package, or None. Imports nothing."""
    try:
        return importlib.metadata.version(package)
    except importlib.metadata.PackageNotFoundError:
        return None


def missing_ensemble_modules() -> List[str]:
    """Modules required by the default chebifier ensemble that are not installed.

    Use this to decide whether a full classification run can succeed.
    [`chebifier_available`][provesid.taxonomy.chebifier_available] only reports
    whether ``chebifier`` itself imports, which is not enough: the default
    ensemble also loads transformer, graph, rule-based and c3p models from
    separate packages, and a partial install fails only once prediction is
    attempted.

    Returns:
        The missing module names, in the order they appear in the ensemble.
        Empty when the full default ensemble can be constructed.

    Examples:
        >>> from provesid.taxonomy import missing_ensemble_modules
        >>> missing_ensemble_modules()  # doctest: +SKIP
        ['c3p']
    """
    return [
        name
        for name in _DEFAULT_ENSEMBLE_MODULES
        if importlib.util.find_spec(name) is None
    ]


def default_ensemble_available() -> bool:
    """Whether every module the default chebifier ensemble needs is installed.

    Returns:
        ``True`` when
        [`missing_ensemble_modules`][provesid.taxonomy.missing_ensemble_modules]
        is empty.

    Examples:
        >>> from provesid.taxonomy import default_ensemble_available
        >>> default_ensemble_available() == (missing_ensemble_modules() == [])
        True
    """
    return not missing_ensemble_modules()


def _configure_chebifier_storage(data_dir: Optional[str] = None) -> str:
    """Redirect Hugging Face / torch model caches into the PROVESID dataset dir.

    chebifier downloads its model weights from the Hugging Face Hub on first use.
    By default those land in ``~/.cache/huggingface``; this points them at the
    shared per-user PROVESID dataset directory instead, so a single copy is
    reused across virtual environments. Environment variables already set by the
    user are respected (never overridden).

    Must be called **before** ``chebifier``/``torch``/``huggingface_hub`` are
    imported, since those libraries read these variables at import time.

    Args:
        data_dir: Explicit base directory for chebifier data. When ``None``,
            uses ``user_dataset_path("chebifier")`` (honors ``PROVESID_DATA_DIR``).

    Returns:
        The base directory used for chebifier storage.
    """
    base = data_dir or user_dataset_path("chebifier", ensure_exists=False)
    os.environ.setdefault("HF_HOME", os.path.join(base, "huggingface"))
    os.environ.setdefault("HF_HUB_CACHE", os.path.join(base, "huggingface", "hub"))
    os.environ.setdefault("TORCH_HOME", os.path.join(base, "torch"))
    return base


def ensure_v244_indices() -> Dict[str, str]:
    """Ensure chebai-graph's property indices match chebifier's v244 checkpoints.

    Reverts the ``BondType``/``AtomNumHs``/``NumAtomBonds`` one-hot vocabularies
    inside the installed ``chebai_graph`` package to their pre-drift contents when
    a newer (drifted) version is present. Without this, chebifier's graph (GNN)
    models fail to load with a tensor-shape error. This is a safety net for a
    hand-upgraded ``chebai_graph``: the version pinned by ``chebifier[models]``
    (1.0.0) already matches, so every property reports ``"ok"`` on a clean
    install. The operation is idempotent and a no-op when the indices already
    match or when ``chebai_graph`` is not installed. See ``docs/guide/chebifier.md`` for
    the full root-cause writeup.

    Returns:
        Mapping of property name to a status string: ``"patched"``, ``"ok"``
        (already matching), or ``"missing"`` (index file not found). Empty
        when ``chebai_graph`` is not installed.

    Note:
        ``"patched"`` means a file inside the installed ``chebai_graph``
        package was rewritten.

    Examples:
        >>> ensure_v244_indices()                                  # doctest: +SKIP
        {'BondType': 'ok', 'AtomNumHs': 'ok', 'NumAtomBonds': 'ok'}
    """
    try:
        import chebai_graph  # noqa: F401 - only need its location
    except ImportError:
        logger.debug("chebai_graph not installed; skipping v244 index check")
        return {}

    bin_dir = os.path.join(
        os.path.dirname(chebai_graph.__file__), "preprocessing", "bin"
    )
    results: Dict[str, str] = {}
    for prop, tokens in _V244_PROPERTY_INDICES.items():
        path = os.path.join(bin_dir, prop, "indices_one_hot.txt")
        if not os.path.exists(path):
            logger.warning("chebai-graph index file not found: %s", path)
            results[prop] = "missing"
            continue
        with open(path, "r") as handle:
            current = [line.strip() for line in handle if line.strip()]
        if current == tokens:
            results[prop] = "ok"
            continue
        with open(path, "w") as handle:
            handle.write("\n".join(tokens) + "\n")
        logger.info(
            "Patched chebai-graph %s index to v244 state (%d -> %d tokens)",
            prop,
            len(current),
            len(tokens),
        )
        results[prop] = "patched"
    return results


ELEMENT_MAPPING_FORMAT = "2"
"""Written next to the element mapping files. Files without it, or with another
value, come from a version of PROVESID that could choose the wrong class, and
are built again.
"""


def ensure_element_class_mappings(
    data_dir: Optional[str] = None, chebi_version: int = 244
) -> Dict[str, str]:
    """Ensure ``chemlog_extra``'s element-to-ChEBI-class mapping files exist.

    ``chemlog_extra``'s by-element classifiers read
    ``data/chebi_v<version>/<Classifier>_element_class_mapping.csv`` **relative to
    the current working directory**, and rebuild it from the ChEBI graph when the
    file is absent. That rebuild crashes on the current graph — 288 of its 205k
    nodes carry ``name: None``, and the builder does
    ``" molecular entity" in properties["name"]`` — so the chemlog models cannot
    be constructed at all without these files, and the whole ensemble fails with
    ``TypeError: argument of type 'NoneType' is not iterable``.

    This writes both files into the PROVESID chebifier data directory, matching
    the classes by their exact names. Files that an earlier version of PROVESID
    wrote are replaced, because their classes could be wrong.
    [`ChebifierClassifier.ensemble`][provesid.taxonomy.ChebifierClassifier.ensemble]
    then builds the ensemble with that directory as the working directory, so
    the files are found without writing anything into the caller's working
    directory.

    Args:
        data_dir: Base directory for chebifier data. When ``None``, uses
            ``user_dataset_path("chebifier")``.
        chebi_version: ChEBI version the mappings are built for. Must match the
            version chemlog_extra asks for (its default, 244).

    Returns:
        Mapping of classifier name to a status string: ``"written"``, ``"ok"``
        (already present and up to date), or ``"unavailable"`` (chebifier not installed, so the
        ChEBI graph could not be loaded).

    Examples:
        >>> from provesid.taxonomy import ensure_element_class_mappings
        >>> ensure_element_class_mappings()  # doctest: +SKIP
        {'XMolecularEntityClassifier': 'ok', 'OrganoXCompoundClassifier': 'ok'}
    """
    base = data_dir or user_dataset_path("chebifier", ensure_exists=False)
    target_dir = os.path.join(base, "data", f"chebi_v{chebi_version}")

    paths = {
        name: os.path.join(target_dir, f"{name}_element_class_mapping.csv")
        for name in ("XMolecularEntityClassifier", "OrganoXCompoundClassifier")
    }
    format_file = Path(target_dir, "element_class_mapping.format")
    up_to_date = (format_file.exists()
                  and format_file.read_text().strip() == ELEMENT_MAPPING_FORMAT)
    results = {name: "ok" for name, path in paths.items()
               if up_to_date and os.path.exists(path)}
    missing = [name for name in paths if name not in results]
    if not missing:
        return results

    try:
        from chebifier.utils import load_chebi_graph
    except ImportError:
        logger.debug("chebifier not installed; skipping element class mappings")
        return {name: "unavailable" for name in paths}

    chebi_graph = load_chebi_graph()
    os.makedirs(target_dir, exist_ok=True)
    for name in missing:
        mapping = _build_element_class_mapping(chebi_graph, name)
        with open(paths[name], "w", newline="") as handle:
            writer = csv.writer(handle)
            writer.writerow(["element_num", "chebi_id"])
            for element_num, chebi_id in mapping.items():
                writer.writerow([element_num, chebi_id])
        logger.info(
            "Wrote %s element class mapping (%d entries) to %s",
            name, len(mapping), paths[name],
        )
        results[name] = "written"
    format_file.write_text(ELEMENT_MAPPING_FORMAT + "\n")
    return results


def _build_element_class_mapping(chebi_graph, classifier_name: str) -> Dict[int, str]:
    """Find the ChEBI class of each element's compounds, by its exact name.

    The classes are ``"<element> molecular entity"`` and ``"organo<element>
    compound"``. Carbon's is ``"organic molecular entity"``.

    ``chemlog_extra.alg_classification`` also accepts names that only contain
    these words, and keeps the last one it meets. For iodine that could be
    ``"organoiodine heterocyclic compound"``, depending on the order of the
    graph. Its omissions are kept: hydrogen among the molecular entities and
    phosphorus among the organo compounds, which chemlog handles elsewhere.

    Args:
        chebi_graph: The ChEBI ontology graph loaded by chebifier. Nodes
            without a name are skipped.
        classifier_name: ``"XMolecularEntityClassifier"`` or
            ``"OrganoXCompoundClassifier"``.

    Returns:
        Mapping of atomic number to ChEBI id (as a string), for the elements
        that have such a class.

    Raises:
        ValueError: If ``classifier_name`` is not one of the two supported names.
    """
    from rdkit import Chem

    table = Chem.GetPeriodicTable()
    elements = {number: table.GetElementName(number).lower() for number in range(1, 119)}

    if classifier_name == "XMolecularEntityClassifier":
        del elements[1]    # ChemLog's atom formalisation has no explicit hydrogens
        class_names = {f"{name} molecular entity": n for n, name in elements.items()}
        del class_names["carbon molecular entity"]
        class_names["organic molecular entity"] = 6
    elif classifier_name == "OrganoXCompoundClassifier":
        del elements[15]   # organophosphorus has a broader definition upstream
        class_names = {f"organo{name} compound": n for n, name in elements.items()}
    else:
        raise ValueError(
            "classifier_name must be 'XMolecularEntityClassifier' or "
            f"'OrganoXCompoundClassifier', got {classifier_name!r}"
        )

    mapping: Dict[int, str] = {}
    for chebi_id, properties in chebi_graph.nodes.items():
        number = class_names.get(properties.get("name"))
        if number is not None:
            mapping[number] = str(chebi_id)
    return mapping


def chebi_class_names(data_dir: Optional[str] = None) -> Dict[str, str]:
    """ChEBI id -> name for every term, read from chebifier's ontology snapshot.

    chebifier already ships (and the ensemble already loads) a pickled networkx
    graph of the whole ChEBI hierarchy, whose nodes carry their names. Reading it
    is an **offline** alternative to resolving names one at a time through the
    online ChEBI client, which matters when labelling thousands of predicted
    classes at once.

    Args:
        data_dir: Base directory for chebifier storage; defaults to the shared
            PROVESID dataset dir, exactly as
            [`ChebifierClassifier`][provesid.taxonomy.ChebifierClassifier]
            does.

    Returns:
        ``{"33659": "organic aromatic compound", ...}`` -- ids are bare, without
        the ``CHEBI:`` prefix, matching what the ensemble predicts.

    Raises:
        ChebifierMissingError: If ``chebifier`` is not installed.

    Examples:
        >>> from provesid.taxonomy import chebi_class_names
        >>> chebi_class_names()["33659"]  # doctest: +SKIP
        'organic aromatic compound'
    """
    if not chebifier_available():
        raise ChebifierMissingError(
            "Reading ChEBI class names requires the optional 'chebifier' extra. "
            "Install with:\n    bash scripts/install_chebifier.sh"
        )
    resolved = _configure_chebifier_storage(data_dir)
    from chebifier.utils import load_chebi_graph

    os.makedirs(resolved, exist_ok=True)
    with contextlib.chdir(resolved):
        graph = load_chebi_graph()
    return {
        str(node): props["name"]
        for node, props in graph.nodes(data=True)
        if props.get("name")
    }


def _load_chebifier():
    """Import and return the ``chebifier.BaseEnsemble`` class.

    Raises:
        ChebifierMissingError: If the optional ``chebifier`` extra is not
            installed, with instructions for installing it.
    """
    try:
        from chebifier import BaseEnsemble
    except ImportError as exc:  # pragma: no cover - exercised only without extra
        raise ChebifierMissingError(
            "The chebifier taxonomy backend requires the optional 'chebifier' "
            "extra and its model dependencies. Install with:\n"
            "    bash scripts/install_chebifier.sh\n"
            "or, for the transformer/rule-based models only (no graph models):\n"
            "    pip install 'provesid[chebifier]'"
        ) from exc
    return BaseEnsemble


class ChebifierClassifier:
    """Classify molecules into ChEBI ontology classes with the chebifier ensemble.

    Wraps the ChEB-AI ``chebifier`` ensemble behind PROVESID conventions:
    systemwide model storage, an InChIKey-keyed resumable cache, and a tidy
    `pandas.DataFrame` output. The (expensive) ensemble is constructed
    lazily on first use and reused for the lifetime of the instance.

    Args:
        data_dir: Base directory for chebifier model storage. Defaults to
            ``user_dataset_path("chebifier")`` (honors ``PROVESID_DATA_DIR``).
        use_cache: When ``True`` (default), predictions are kept on disk by
            InChIKey and reused on subsequent calls. See ``cache`` below.
        resolve_names: When ``True``, fill ``chebi_names`` from the ontology
            snapshot chebifier ships
            ([`chebi_class_names`][provesid.taxonomy.chebi_class_names]),
            without the network. The snapshot is read once per instance.
            Defaults to ``False``.
        model_configs: Optional custom chebifier ensemble configuration (path or
            dict) passed straight to ``BaseEnsemble``. When ``None``, chebifier's
            default ensemble is used.
        patch_indices: When ``True`` (default), call
            [`ensure_v244_indices`][provesid.taxonomy.ensure_v244_indices]
            before loading the ensemble so the graph models load correctly.
        with_scores: When ``True``, populate the ``confidence`` column with the
            ensemble's smoothed net score for each predicted class instead of
            leaving it empty. See
            [`predict_with_scores`][provesid.taxonomy.ChebifierClassifier.predict_with_scores].
        exclude_models: Model names to drop from the ensemble configuration, e.g.
            ``["electra_chebi50-3star_v244"]`` to build a fallback ensemble for
            structures that crash the transformer's tokenizer (see
            [`classify`][provesid.taxonomy.ChebifierClassifier.classify]).
            Applied on top of ``model_configs``.

    Attributes:
        cache: The [`ResultStore`][provesid.cache.ResultStore] predictions are
            kept in, the ``chebifier`` folder of
            [`user_cache_path`][provesid.utils.user_cache_path].
            ``clf.cache.info()`` reports its size and ``clf.cache.clear()``
            empties it. An entry is found again only by a classifier with the
            same models, package versions and element mapping files, so none
            has to be cleared after an upgrade; clearing only frees the space.

    Raises:
        ChebifierMissingError: If ``chebifier`` is not installed (raised when the
            ensemble is first constructed, or the class names first read).

    Examples:
        >>> from provesid.taxonomy import ChebifierClassifier
        >>> clf = ChebifierClassifier()
        >>> df = clf.classify(["c1ccccc1", "CCO"])                 # doctest: +SKIP
        >>> df["inchikey"].tolist()                                # doctest: +SKIP
        ['UHOVQNZJYSORNB-UHFFFAOYSA-N', 'LFQSCWFLJHTTHZ-UHFFFAOYSA-N']
        >>> "30879" in df.loc[1, "chebi_ids"].split("|")           # doctest: +SKIP
        True

        CHEBI:30879 is "alcohol". The first call loads the whole ensemble,
        which takes the better part of a minute; later calls for the same
        structures come from the cache.
    """

    def __init__(
        self,
        data_dir: Optional[str] = None,
        use_cache: bool = True,
        resolve_names: bool = False,
        model_configs: Optional[Union[str, Dict[str, Any]]] = None,
        patch_indices: bool = True,
        with_scores: bool = False,
        exclude_models: Optional[Sequence[str]] = None,
    ) -> None:
        self.data_dir = _configure_chebifier_storage(data_dir)
        self.use_cache = use_cache
        self.resolve_names = resolve_names
        self.model_configs = model_configs
        self.patch_indices = patch_indices
        self.with_scores = with_scores
        self.exclude_models = list(exclude_models or ())
        self.cache = ResultStore(user_cache_path("chebifier", ensure_exists=False))
        self._ensemble = None
        self._class_names: Optional[Dict[str, str]] = None

    # -- lazy resources ----------------------------------------------------
    @property
    def chebifier_version(self) -> str:
        """
        Installed chebifier version; the pinned version when it is not installed.

        Read from the package's metadata, since chebifier has no
        ``__version__``. Part of every cache key, so upgrading chebifier
        re-classifies.

        Examples:
            >>> ChebifierClassifier().chebifier_version            # doctest: +SKIP
            '1.2.2'
        """
        return _installed_version("chebifier") or CHEBIFIER_PINNED_VERSION

    @property
    def ensemble(self):
        """The lazily-constructed, reused ``BaseEnsemble`` instance.

        Note:
            The ensemble is built with
            [`data_dir`][provesid.taxonomy.ChebifierClassifier] as the working
            directory, because ``chemlog_extra`` resolves its element-class
            mapping files relative to the working directory (see
            [`ensure_element_class_mappings`][provesid.taxonomy.ensure_element_class_mappings]).
            The previous directory is always restored.

        Raises:
            ChebifierMissingError: If ``chebifier`` is not installed.

        Examples:
            >>> type(ChebifierClassifier().ensemble).__name__      # doctest: +SKIP
            'BaseEnsemble'
        """
        if self._ensemble is None:
            base_ensemble_cls = _load_chebifier()
            if self.patch_indices:
                ensure_v244_indices()
            ensure_element_class_mappings(self.data_dir)
            logger.info(
                "Loading chebifier ensemble (weights cache: %s). First run "
                "downloads model weights.",
                os.environ.get("HF_HOME", "<default>"),
            )
            with contextlib.chdir(self.data_dir):
                configs = self._resolve_model_configs()
                if configs is not None:
                    self._ensemble = base_ensemble_cls(model_configs=configs)
                else:
                    self._ensemble = base_ensemble_cls()
        return self._ensemble

    def _resolve_model_configs(self):
        """The ensemble configuration to build, after applying ``exclude_models``.

        Returns ``None`` (meaning "chebifier's default") when nothing has to be
        customised, so the common path stays byte-identical to upstream.
        """
        if not self.exclude_models:
            return self.model_configs
        if self.model_configs is None:
            from chebifier.utils import get_default_configs

            config = dict(get_default_configs())
        elif isinstance(self.model_configs, dict):
            config = dict(self.model_configs)
        else:
            import yaml

            with open(self.model_configs, "r") as fh:
                config = yaml.safe_load(fh)
        unknown = [m for m in self.exclude_models if m not in config]
        if unknown:
            raise ChebifierError(
                f"exclude_models names not in the ensemble configuration: {unknown}. "
                f"Available: {sorted(config)}"
            )
        for name in self.exclude_models:
            config.pop(name)
        if not config:
            raise ChebifierError("exclude_models removed every model from the ensemble")
        return config

    # -- caching helpers ---------------------------------------------------
    def _configuration_signature(self) -> str:
        """Everything a prediction depends on besides the structure, hashed.

        Two classifiers share stored predictions only when they agree on all
        of it:

        - ``model_configs``, by content: the dict, or the bytes of the file;
        - ``exclude_models``, in any order;
        - ``with_scores``, so a score-less entry is never served to a caller
          that asked for scores;
        - the installed versions of the ensemble's packages;
        - the element-to-class mapping files, whose errors once put wrong
          classes in the cache that outlived the corrected files.

        Files a configuration points to in turn, such as a local checkpoint,
        are known by their path only.

        Returns:
            A SHA-256 in hexadecimal.
        """
        if isinstance(self.model_configs, (str, os.PathLike)):
            configs = hashlib.sha256(Path(self.model_configs).read_bytes()).hexdigest()
        else:
            configs = self.model_configs
        mapping_files = sorted(
            Path(self.data_dir, "data").glob("chebi_v*/*_element_class_mapping.csv")
        )
        signature = {
            "model_configs": configs,
            "exclude_models": sorted(set(self.exclude_models)),
            "with_scores": bool(self.with_scores),
            "packages": {name: _installed_version(name) for name in _DEFAULT_ENSEMBLE_MODULES},
            "element_mappings": {
                f"{path.parent.name}/{path.name}": hashlib.sha256(path.read_bytes()).hexdigest()
                for path in mapping_files
            },
        }
        text = json.dumps(signature, sort_keys=True, default=repr)
        return hashlib.sha256(text.encode()).hexdigest()

    @staticmethod
    def _cache_key(inchikey: str, signature: str) -> str:
        """The key of one structure's prediction under one configuration."""
        return f"{inchikey}::{signature}"

    @staticmethod
    def _normalize_prediction(prediction: Any) -> Dict[str, Optional[float]]:
        """Normalise one chebifier prediction into ``{chebi_id: confidence}``.

        chebifier's ``predict_smiles_list`` returns, per molecule, either a list
        of predicted ChEBI id strings or a mapping of id to score (depending on
        version/config); ``None`` for structures it could not classify. This
        collapses all shapes into an ordered ``{id: confidence}`` dict (with
        ``None`` confidence when the backend does not provide one).
        """
        if prediction is None:
            return {}
        if isinstance(prediction, dict):
            return {str(k): (float(v) if v is not None else None)
                    for k, v in prediction.items()}
        # list/tuple/set of ids
        return {str(cid): None for cid in prediction}

    def predict_with_scores(self, smiles_list: Sequence[str]) -> List[Optional[Dict[str, float]]]:
        """Predict ChEBI classes *and* the score behind each decision.

        ``BaseEnsemble.predict_smiles_list`` returns only the surviving class
        ids; the smoothed net score it thresholds at 0 to get them is computed
        and then discarded. This runs the same four steps
        (``gather_predictions`` -> ``consolidate_predictions`` ->
        ``smoother`` -> ``> 0``) and keeps the score, so callers get a per-label
        confidence for free -- the models are run exactly once, no differently
        and no more often than upstream does.

        Args:
            smiles_list: Structures to classify.

        Returns:
            One entry per input: a ``{chebi_id: smoothed_score}`` mapping, or
            ``None`` for a structure no model could classify (upstream's
            "complete failure", which ``predict_smiles_list`` also reports as
            ``None``).

        Note:
            Verified to reproduce ``predict_smiles_list``'s label sets exactly.
            The scores are the *smoothed* ones, i.e. the values the ontology
            consistency pass actually thresholds, so ``score > 0`` holds for
            every returned label. Not cached;
            [`classify`][provesid.taxonomy.ChebifierClassifier.classify] with
            ``with_scores=True`` is.

        Examples:
            >>> scores = ChebifierClassifier().predict_with_scores(["CCO"])[0]  # doctest: +SKIP
            >>> scores["30879"], round(scores["2571"], 3)                        # doctest: +SKIP
            (1.0, 0.866)
        """
        import torch

        ens = self.ensemble
        with contextlib.chdir(self.data_dir):
            logits, classes = ens.gather_predictions(list(smiles_list))
            class_idx = {cls: i for i, cls in enumerate(classes)}
            weights = ens.calculate_classwise_weights(class_idx)
            net_score, has_valid = ens.consolidate_predictions(logits, weights)
            if ens.smoother is not None:
                ens.smoother.set_label_names(list(classes))
                score = ens.smoother(net_score)
            else:
                score = net_score
            decisions = (score > 0) & has_valid
            failures = torch.all(~has_valid, dim=1)

        out: List[Optional[Dict[str, float]]] = []
        for i in range(len(smiles_list)):
            if bool(failures[i]):
                out.append(None)
                continue
            out.append({
                classes[j]: float(score[i, j])
                for j in torch.nonzero(decisions[i], as_tuple=True)[0].tolist()
            })
        return out

    # -- core API ----------------------------------------------------------
    def classify(
        self,
        smiles: Union[str, Sequence[str]],
        inchikeys: Optional[Sequence[Optional[str]]] = None,
    ) -> pd.DataFrame:
        """Classify one or more structures into ChEBI ontology classes.

        A structure that occurs several times is classified once: the same
        InChIKey with the cache on, the same SMILES with it off.

        Args:
            smiles: A SMILES string or a sequence of SMILES strings.
            inchikeys: Optional pre-computed InChIKeys aligned with ``smiles``.
                When omitted, InChIKeys are derived from the SMILES with RDKit.
                Predictions are kept by InChIKey, so supplying canonical values
                makes caching consistent across equivalent SMILES.

        Returns:
            A `pandas.DataFrame` with one row per input structure and the
            columns in
            [`TAXONOMY_COLUMNS`][provesid.taxonomy.TAXONOMY_COLUMNS]. For this
            backend the ClassyFire level columns
            (``kingdom``/``superclass``/``class``/``subclass``) are ``None``;
            ``chebi_ids`` holds the ``|``-joined predicted ChEBI ids,
            ``chebi_names`` the ``|``-joined names when ``resolve_names`` is
            set (``CHEBI:<id>`` for a class the snapshot does not name),
            ``source`` is ``"chebifier"``, and ``confidence`` the ``|``-joined
            per-label scores when available. ``chebi_ids`` is None both for a
            structure in no class and for one that no model could read; the
            second is logged at WARNING and tried again on the next call.

        Raises:
            ChebifierMissingError: If ``chebifier`` is not installed.
            ValueError: If ``inchikeys`` is not the length of ``smiles``.

        Examples:
            >>> clf = ChebifierClassifier(with_scores=True)
            >>> row = clf.classify("CCO").iloc[0]                  # doctest: +SKIP
            >>> row["source"], row["chebi_ids"].split("|")[:3]     # doctest: +SKIP
            ('chebifier', ['134179', '23367', '24431'])
            >>> row["confidence"].split("|")[:3]                   # doctest: +SKIP
            ['1', '1', '1']
        """
        if isinstance(smiles, str):
            smiles_list: List[str] = [smiles]
        else:
            smiles_list = list(smiles)

        if inchikeys is not None and len(inchikeys) != len(smiles_list):
            raise ValueError(
                "inchikeys must be the same length as smiles "
                f"({len(inchikeys)} != {len(smiles_list)})"
            )

        # Resolve InChIKeys (cache keys) for every input.
        resolved_keys: List[Optional[str]] = []
        for idx, smi in enumerate(smiles_list):
            key = inchikeys[idx] if inchikeys is not None else None
            if not key:
                key = normalize_structure(smi).get("inchikey")
            resolved_keys.append(key)

        # Rows that share an identity share a prediction. With the cache off
        # that is the exact SMILES, so that every spelling is really run.
        rows_of: Dict[str, List[int]] = {}
        for idx, key in enumerate(resolved_keys):
            identity = key if self.use_cache and key else smiles_list[idx]
            rows_of.setdefault(identity, []).append(idx)

        predictions: List[Optional[Dict[str, Optional[float]]]] = [None] * len(smiles_list)
        signature = self._configuration_signature() if self.use_cache else ""
        to_run: List[List[int]] = []
        for indices in rows_of.values():
            key = resolved_keys[indices[0]]
            if self.use_cache and key:
                found, value = self.cache.get(self._cache_key(key, signature))
                if found:
                    for idx in indices:
                        predictions[idx] = value
                    continue
            to_run.append(indices)

        # Run the ensemble on the cache misses (single batched call).
        if to_run:
            batch = [smiles_list[indices[0]] for indices in to_run]
            if self.with_scores:
                raw = self.predict_with_scores(batch)
            else:
                # chdir for the same reason the ensemble is *built* under it: the
                # models resolve some data paths (chebi_v244/, disjoint_*.csv)
                # relative to the working directory, and without this they are
                # written into whatever directory the caller happened to run in.
                with contextlib.chdir(self.data_dir):
                    raw = self.ensemble.predict_smiles_list(batch)
            if self.use_cache:
                # Again, because building the ensemble writes missing mapping files.
                signature = self._configuration_signature()
            failed = []
            for indices, prediction in zip(to_run, raw):
                if prediction is None:
                    # No model could read it. Not stored: a later run may do better.
                    failed.append(smiles_list[indices[0]])
                    continue
                norm = self._normalize_prediction(prediction)
                for idx in indices:
                    predictions[idx] = norm
                key = resolved_keys[indices[0]]
                if self.use_cache and key:
                    self.cache.set(self._cache_key(key, signature), norm)
            if failed:
                logger.warning(
                    "No model could classify %d of %d structures: %s",
                    len(failed), len(batch), ", ".join(failed[:5]) + (", ..." if failed[5:] else ""),
                )

        rows = [
            self._build_row(smiles_list[i], resolved_keys[i], predictions[i] or {})
            for i in range(len(smiles_list))
        ]
        return pd.DataFrame(rows, columns=TAXONOMY_COLUMNS)

    def _build_row(
        self,
        smiles: str,
        inchikey: Optional[str],
        prediction: Dict[str, Optional[float]],
    ) -> Dict[str, Any]:
        """Assemble one tidy-schema row from a normalised prediction."""
        chebi_ids = list(prediction.keys())
        confidences = [prediction[cid] for cid in chebi_ids]
        names = self._resolve_names(chebi_ids) if self.resolve_names else None
        has_conf = any(c is not None for c in confidences)
        return {
            "inchikey": inchikey,
            "smiles": smiles,
            "kingdom": None,
            "superclass": None,
            "class": None,
            "subclass": None,
            "chebi_ids": "|".join(chebi_ids) if chebi_ids else None,
            "chebi_names": "|".join(names) if names else None,
            "source": "chebifier",
            "confidence": (
                "|".join("" if c is None else f"{c:g}" for c in confidences)
                if has_conf
                else None
            ),
        }

    def _resolve_names(self, chebi_ids: Sequence[str]) -> List[str]:
        """Names of ChEBI ids from the local ontology snapshot, read once.

        An id the snapshot does not name comes back as ``CHEBI:<id>``.
        """
        if not chebi_ids:
            return []
        if self._class_names is None:
            self._class_names = chebi_class_names(self.data_dir)
        return [self._class_names.get(cid) or f"CHEBI:{cid}" for cid in chebi_ids]

    @staticmethod
    def to_labels(df: pd.DataFrame, level: str = "chebi_ids") -> Dict[str, Optional[str]]:
        """Collapse a taxonomy table to a ``{inchikey: label}`` mapping.

        Args:
            df: A taxonomy table as returned by
                [`classify`][provesid.taxonomy.ChebifierClassifier.classify].
            level: The column to use as the label (e.g. ``"chebi_ids"`` or
                ``"chebi_names"``).

        Returns:
            Mapping from InChIKey to the chosen label (``None`` when absent).

        Raises:
            KeyError: If ``level`` is not a column of ``df``.

        Examples:
            >>> table = pd.DataFrame({"inchikey": ["LFQSCWFLJHTTHZ-UHFFFAOYSA-N"],
            ...                       "chebi_ids": ["30879|33822"]})
            >>> ChebifierClassifier.to_labels(table)
            {'LFQSCWFLJHTTHZ-UHFFFAOYSA-N': '30879|33822'}
        """
        if level not in df.columns:
            raise KeyError(f"Unknown level {level!r}; available: {list(df.columns)}")
        return dict(zip(df["inchikey"], df[level]))


def classify_chebifier(
    smiles: Union[str, Sequence[str]],
    inchikeys: Optional[Sequence[Optional[str]]] = None,
    *,
    data_dir: Optional[str] = None,
    use_cache: bool = True,
    resolve_names: bool = False,
) -> pd.DataFrame:
    """Classify structures with the chebifier ensemble (convenience wrapper).

    Thin functional wrapper over
    [`ChebifierClassifier`][provesid.taxonomy.ChebifierClassifier] for one-off
    calls. For repeated calls, construct a
    [`ChebifierClassifier`][provesid.taxonomy.ChebifierClassifier] once and
    reuse it so the model is loaded a single time.

    Args:
        smiles: A SMILES string or sequence of SMILES strings.
        inchikeys: Optional pre-computed InChIKeys aligned with ``smiles``.
        data_dir: Base directory for chebifier model storage.
        use_cache: Whether to keep predictions on disk and reuse them.
        resolve_names: Whether to fill in the ChEBI names, from the local
            ontology snapshot.

    Returns:
        A tidy taxonomy `pandas.DataFrame` (see
        [`ChebifierClassifier.classify`][provesid.taxonomy.ChebifierClassifier.classify]).

    Raises:
        ChebifierMissingError: If ``chebifier`` is not installed.

    Examples:
        >>> from provesid.taxonomy import classify_chebifier
        >>> table = classify_chebifier("CCO")                     # doctest: +SKIP
        >>> table.loc[0, "inchikey"]                              # doctest: +SKIP
        'LFQSCWFLJHTTHZ-UHFFFAOYSA-N'
    """
    classifier = ChebifierClassifier(
        data_dir=data_dir, use_cache=use_cache, resolve_names=resolve_names
    )
    return classifier.classify(smiles, inchikeys=inchikeys)
