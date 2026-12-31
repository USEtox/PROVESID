"""Candidate records and the consensus vote behind [`Search`][provesid.search.Search].

A *candidate* is one source's answer about one compound, normalised into a plain
dict so that a ChEBI row, a CompTox row and a ZeroPM row can be compared without
caring where each came from. [`make_candidate`][provesid.tools.make_candidate]
builds one; the ``candidate_from_*`` adapters build one from a particular
source's row shape.

[`compute_consensus`][provesid.tools.compute_consensus] is the vote: it scores
every candidate against every other and returns the source whose answer the
others corroborate best, together with per-source agreement scores. That is
what [`Search`][provesid.search.Search] turns into the ``confidence`` column
and what ``min_source_support`` filters on.

The rest are the small predicates and converters those two need — missing-value
handling, CAS extraction, RDKit round-trips. They are public because
[`provesid.search`][provesid.search] imports them across the module boundary,
not because callers are expected to reach for them directly.
"""

from typing import List, Optional, Dict, Any, Tuple
import pandas as pd
import logging
import re
from collections import Counter
from difflib import SequenceMatcher
from itertools import combinations

from .chebi_sdf import is_polymer_molfile
from .utils import check_CASRN
from .zeropm import ZeroPM
from .chembl import CheMBL

# Optional RDKit import
try:
    from rdkit import Chem, rdBase
    from rdkit.Chem import Descriptors, rdMolDescriptors
    RDKIT_AVAILABLE = True
except ImportError:
    Chem = None
    rdBase = None
    RDKIT_AVAILABLE = False
    logging.warning("RDKit not available. Install with: pip install rdkit-pypi")

log = logging.getLogger(__name__)



def is_missing(value: Any) -> bool:
    """Report whether a value carries no information.

    Sources disagree about how to say "nothing": ``None``, ``float('nan')``,
    an empty string, and the literal string ``"nan"`` all turn up in rows read
    from SQLite and from pandas. This treats all of them the same.

    Args:
        value: Any value read from a source row.

    Returns:
        True when the value is None, NaN, blank, or the string ``"nan"``.

    Examples:
        >>> is_missing(None), is_missing("nan"), is_missing("  ")
        (True, True, True)
        >>> is_missing(0)
        False
    """
    if value is None:
        return True
    if isinstance(value, str):
        return value.strip() == "" or value.strip().lower() == "nan"
    try:
        return bool(pd.isna(value))
    except Exception:
        return False


def pick_first(*values: Any) -> Any:
    """Return the first argument that carries information.

    Used to fill a field from a preferred source, falling back through less
    preferred ones, without a chain of conditionals.

    Args:
        *values: Candidate values, most preferred first.

    Returns:
        The first value for which [`is_missing`][provesid.tools.is_missing] is
        False, or None when every argument is missing.

    Examples:
        >>> pick_first(None, float("nan"), "aspirin", "ASA")
        'aspirin'
    """
    for value in values:
        if not is_missing(value):
            return value
    return None


def normalize_synonyms(value: Any) -> Optional[str]:
    """Render synonyms as one semicolon-separated string.

    Sources hand back synonyms as a list, a set, or an already-joined string.
    Candidate records store one string, so every shape collapses to the same
    representation before comparison.

    Args:
        value: A synonym collection or a string of synonyms.

    Returns:
        The synonyms joined by ``"; "``, or None when there are none.

    Examples:
        >>> normalize_synonyms(["aspirin", "ASA", None])
        'aspirin; ASA'
    """
    if is_missing(value):
        return None

    if isinstance(value, (list, tuple, set)):
        cleaned = [str(v).strip() for v in value if not is_missing(v)]
        return "; ".join(cleaned) if cleaned else None

    text = str(value).strip()
    return text if text else None


_CAS_PATTERN = re.compile(r"\b\d{2,7}-\d{2}-\d\b")

UNRANKED_CAS_SOURCES = ("ChEBI", "ChEMBL", "CACTUS")
"""Sources whose CAS numbers carry no ranking.

Their candidates list the numbers by registry number (see
[`sort_cas_by_number`][provesid.tools.sort_cas_by_number]), and
[`pick_casrn`][provesid.tools.pick_casrn] asks one that lists several only
when no other source has a number.
"""


def to_float(value: Any) -> Optional[float]:
    """Convert a value to float, or to None when it will not convert.

    Molecular masses arrive as floats, as strings, and as NaN, sometimes in the
    same column. Comparisons need a float or nothing, never an exception.

    Args:
        value: The value to convert.

    Returns:
        The value as a float, or None when it is missing or unparseable.

    Examples:
        >>> to_float("180.16"), to_float("n/a")
        (180.16, None)
    """
    if is_missing(value):
        return None
    try:
        return float(value)
    except Exception:
        return None


def text_similarity(a: Optional[str], b: Optional[str]) -> float:
    """Score how alike two names are, ignoring case and surrounding space.

    A cheap ``difflib`` ratio, used only as a weak signal in
    [`candidate_similarity`][provesid.tools.candidate_similarity]: names
    corroborate a match but never decide one, because two sources routinely use
    different names for the same structure.

    Args:
        a: One name, or None.
        b: The other name, or None.

    Returns:
        1.0 for an exact match after normalisation, 0.0 when either side is
        missing, otherwise the ``SequenceMatcher`` ratio in [0, 1].

    Examples:
        >>> text_similarity("Aspirin", "aspirin ")
        1.0
        >>> round(text_similarity("aspirin", "asprin"), 2)
        0.92
    """
    if is_missing(a) or is_missing(b):
        return 0.0
    a_text = str(a).strip().lower()
    b_text = str(b).strip().lower()
    if a_text == b_text:
        return 1.0
    return SequenceMatcher(None, a_text, b_text).ratio()


def extract_cas_values(value: Any) -> List[str]:
    r"""Find every CAS Registry Number anywhere inside a value.

    Walks dicts, lists, tuples and sets recursively and pattern-matches the
    text of everything else, so an entire source row can be handed over
    without knowing which of its columns holds a CAS.

    A match (``\d{2,7}-\d{2}-\d``) is kept only when its check digit
    agrees (see [`check_CASRN`][provesid.utils.check_CASRN]). That drops
    malformed numbers such as PubChem's ``001-02-2`` for atrazine and most
    number-shaped fragments of other text: ChEBI's InChI for
    ``XFNLWIPNTYNNJX-UHFFFAOYSA-N`` contains ``...(12)14-10-6-8...``. One
    such fragment in ten still has a valid check digit by chance, so pass
    the fields that hold CAS numbers, not a whole row, where the source has
    such fields.

    The numbers keep the order they are found in, because a source's order
    can carry meaning: CompTox's ``CASRN`` column holds the current number,
    and PubChem lists its synonyms most relevant first. A set has no order,
    so its members are read sorted.

    Args:
        value: A row, a collection, or a single value of any type.

    Returns:
        The distinct CAS-shaped strings found, first occurrence first, or an
        empty list.

    Examples:
        >>> extract_cas_values({"CASRN": "50-78-2", "syn": ["ASA", "50-78-2"]})
        ['50-78-2']
        >>> extract_cas_values(["50-78-2", "11126-35-5 | 50-78-2"])
        ['50-78-2', '11126-35-5']
        >>> extract_cas_values("001-02-2; 1912-24-9")
        ['1912-24-9']
    """
    found: List[str] = []

    if value is None:
        return found

    if isinstance(value, dict):
        for dict_value in value.values():
            found.extend(extract_cas_values(dict_value))
    elif isinstance(value, (list, tuple)):
        for item in value:
            found.extend(extract_cas_values(item))
    elif isinstance(value, set):
        for item in sorted(value, key=str):
            found.extend(extract_cas_values(item))
    else:
        text = str(value)
        found.extend(cas for cas in _CAS_PATTERN.findall(text) if check_CASRN(cas))

    return list(dict.fromkeys(found))


def sort_cas_by_number(cas_values: List[str]) -> List[str]:
    """Order CAS numbers by registry number, lowest first.

    For sources whose list carries no ranking. The current number is
    usually the lowest, because the numbers that CAS later retired were
    mostly registered after it: of the 41,313 CompTox substances with more
    than one CAS, the ``CASRN`` column is the lowest number for 82.6%, and
    the smallest as a string for 42.5%. Where a source does rank its
    numbers, keep that order instead.

    Args:
        cas_values: CAS numbers, as returned by
            [`extract_cas_values`][provesid.tools.extract_cas_values].

    Returns:
        A new list, ordered by the number with the hyphens removed.

    Examples:
        >>> sort_cas_by_number(["11126-35-5", "50-78-2"])
        ['50-78-2', '11126-35-5']
    """
    return sorted(cas_values, key=lambda cas: int(cas.replace("-", "")))


def inchi_to_smiles(inchi: Optional[str]) -> Optional[str]:
    """Convert an InChI string to SMILES.

    Args:
        inchi: The InChI string, or None.

    Returns:
        The SMILES string, or None when the input is missing, RDKit is not
        installed, or RDKit cannot parse the InChI.

    Examples:
        >>> inchi_to_smiles("InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3")
        'CCO'
        >>> inchi_to_smiles(None) is None
        True
    """
    if is_missing(inchi) or not RDKIT_AVAILABLE or Chem is None:
        return None
    try:
        mol = Chem.MolFromInchi(str(inchi))
        if mol is None:
            return None
        return Chem.MolToSmiles(mol)
    except Exception:
        return None


def inchikey_from_smiles(smiles: Optional[str]) -> Optional[str]:
    """Derive an InChIKey from a SMILES string.

    Lets a source that publishes a structure but no InChIKey still be matched
    against one that publishes the key, which is how most cross-source
    agreement is actually established.

    Args:
        smiles: The SMILES string, or None.

    Returns:
        The InChIKey, or None when the input is missing, RDKit is not
        installed, or RDKit cannot parse the SMILES.

    Examples:
        >>> inchikey_from_smiles("OCC")
        'LFQSCWFLJHTTHZ-UHFFFAOYSA-N'
    """
    return _inchikey_from_inchi(_inchi_from_smiles(smiles))


def _inchi_from_smiles(smiles: Optional[str]) -> Optional[str]:
    """The standard InChI of a SMILES, or None when there is none to compute."""
    mol = _mol_from_smiles_quietly(smiles)
    if mol is None:
        return None
    try:
        with rdBase.BlockLogs():
            return Chem.MolToInchi(mol) or None
    except Exception:
        return None


def _inchikey_from_inchi(inchi: Optional[str]) -> Optional[str]:
    """The InChIKey of a standard InChI, or None for any other value."""
    if is_missing(inchi) or not str(inchi).startswith("InChI=1S/") or not RDKIT_AVAILABLE:
        return None
    try:
        return Chem.InchiToInchiKey(str(inchi)) or None
    except Exception:
        return None


def standardize_inchi_and_key(
    smiles: Optional[str], inchi: Optional[str], inchikey: Optional[str]
) -> Tuple[Optional[str], Optional[str]]:
    """Replace a non-standard InChI or InChIKey with the standard one.

    CompTox stores a non-standard InChIKey (flag ``N``, as in
    ``PGRHXDWITVMQBC-UHFFFAOYNA-N``) for about 11% of its substances, and
    ZeroPM a non-standard InChI (``InChI=1/...``) and key for about 5%. Such
    a key never equals the standard key another source publishes for the
    same structure, so it cannot be clustered with it or used to look the
    structure up elsewhere. This computes the standard InChI and key from the
    structure, the SMILES when there is one and the InChI otherwise.

    A value that is already standard, or missing, is returned unchanged. A
    string that is not an InChIKey at all is also left alone.

    Args:
        smiles: The source's structure as SMILES, or None.
        inchi: The source's InChI, or None.
        inchikey: The source's InChIKey, or None.

    Returns:
        An ``(inchi, inchikey)`` tuple. A non-standard value is replaced by
        the standard one, or by None when no standard one can be computed
        (the structure is missing, RDKit cannot read it, or RDKit is not
        installed).

    Examples:
        >>> standardize_inchi_and_key(
        ...     "CC(=O)C1C(=O)OC(C)=CC1=O", None, "PGRHXDWITVMQBC-UHFFFAOYNA-N")
        (None, 'PGRHXDWITVMQBC-UHFFFAOYSA-N')
        >>> standardize_inchi_and_key(None, "InChI=1/CH2O/c1-2/h1H2", None)
        ('InChI=1S/CH2O/c1-2/h1H2', None)
        >>> standardize_inchi_and_key("C=O", None, "WSFSSNUMVMOOMR-UHFFFAOYSA-N")
        (None, 'WSFSSNUMVMOOMR-UHFFFAOYSA-N')
    """
    inchi_is_nonstandard = not is_missing(inchi) and str(inchi).startswith("InChI=1/")
    key_is_nonstandard = (
        not is_missing(inchikey)
        and len(str(inchikey)) == 27
        and str(inchikey)[23] == "N"
    )
    if not (inchi_is_nonstandard or key_is_nonstandard):
        return inchi, inchikey

    standard_inchi = None
    if RDKIT_AVAILABLE and Chem is not None:
        # RDKit's InChI warnings ("Omitted undefined stereo") are expected for
        # these structures and say nothing the caller can act on.
        with rdBase.BlockLogs():
            try:
                mol = Chem.MolFromSmiles(str(smiles)) if not is_missing(smiles) else None
                if mol is None and not is_missing(inchi):
                    mol = Chem.MolFromInchi(str(inchi))
                if mol is not None:
                    standard_inchi = Chem.MolToInchi(mol) or None
            except Exception:
                standard_inchi = None
    standard_key = Chem.InchiToInchiKey(standard_inchi) if standard_inchi else None

    return (
        standard_inchi if inchi_is_nonstandard else inchi,
        standard_key if key_is_nonstandard else inchikey,
    )


def first_cas(cas_values: List[str]) -> Optional[str]:
    """Pick one CAS number out of a candidate's list.

    The list keeps the source's order (see
    [`extract_cas_values`][provesid.tools.extract_cas_values]), so the first
    number is the one the source puts first. For CompTox that is its
    ``CASRN`` column, the current number, ahead of the retired ones in its
    identifiers. Sorting the list instead would put aspirin's retired
    ``11126-35-5`` ahead of ``50-78-2``, since it is smaller as a string.

    Args:
        cas_values: CAS numbers, as returned by
            [`extract_cas_values`][provesid.tools.extract_cas_values].

    Returns:
        The first CAS number, or None when the list is empty.

    Examples:
        >>> first_cas(extract_cas_values(["50-78-2", "11126-35-5 | 50-78-2"]))
        '50-78-2'
        >>> first_cas([]) is None
        True
    """
    return cas_values[0] if cas_values else None


STRUCTURE_STATUSES = (
    "valid", "repaired:molfile", "repaired:inchi", "repaired:nh_repair", "invalid", "none",
)
"""The values of a candidate's and a result's ``structure_status``.

``valid``
    The SMILES the source gave parses as it is.
``repaired:<origin>``
    The SMILES the source gave does not parse, or parses to a structure other
    than the one its InChIKey names, and the structure was rebuilt from the
    source's own molfile, its InChI, or by putting back the hydrogen an
    aromatic ring nitrogen lost (``nh_repair``). A rebuilt structure is kept
    only when its InChIKey is the one the source states; see
    [`repair_structure`][provesid.tools.repair_structure]. In the 2026-05
    ChEBI SDF, 12,235 SMILES do not parse and 19,228 more parse to the wrong
    compound --- guanine's ``Nc1nc(=O)c2ncnc2n1`` lacks two hydrogens --- or
    without a double bond's configuration; the molfile rebuilds all but 437.
``invalid``
    The SMILES the source gave does not parse and could not be rebuilt, so
    the candidate carries no structure.
``none``
    The source gave no structure.
"""

# How many ring nitrogens an aromatic N-H repair may protonate at once, and
# how many combinations it may try.  Uracils and xanthines need two; a
# structure needing more is rarely an export slip.
_NH_REPAIR_MAX_HYDROGENS = 3
_NH_REPAIR_MAX_TRIALS = 500


def _mol_from_smiles_quietly(smiles: Optional[str]) -> Any:
    """Parse a SMILES with RDKit's error log silenced; None when it fails."""
    if is_missing(smiles) or not RDKIT_AVAILABLE or Chem is None:
        return None
    with rdBase.BlockLogs():
        try:
            return Chem.MolFromSmiles(str(smiles))
        except Exception:
            return None


def is_parsable_smiles(smiles: Optional[str]) -> bool:
    """Report whether RDKit can read and sanitise a SMILES.

    ChEBI's ``SMILES`` field fails this for about 6% of its records, mostly
    because an aromatic ring N-H was dropped on export (``c2nnnn2`` for a
    tetrazole). Without RDKit installed nothing can be checked, so any
    non-missing string passes.

    Args:
        smiles: The SMILES string, or None.

    Returns:
        True when the SMILES parses, False when it is missing or does not.

    Examples:
        >>> is_parsable_smiles("c1ccccc1"), is_parsable_smiles("c1nnnn1")
        (True, False)
    """
    if is_missing(smiles):
        return False
    if not RDKIT_AVAILABLE or Chem is None:
        return True
    return _mol_from_smiles_quietly(smiles) is not None


def _keys_agree(found: Optional[str], reference: Optional[str]) -> bool:
    """Whether a rebuilt structure's InChIKey is the one its source states.

    The full key must match, except where the source states no stereo
    (``UHFFFAOY`` in the second block) and the rebuilt structure has some:
    a molfile can carry wedges its InChI was generated without.
    """
    if is_missing(found) or is_missing(reference):
        return False
    found, reference = str(found), str(reference)
    if found == reference:
        return True
    return (
        len(found) == 27 and len(reference) == 27
        and found[:14] == reference[:14]
        and reference[15:23] == "UHFFFAOY"
        and found[-1] == reference[-1]
    )


def _reference_inchikey(inchi: Optional[str], inchikey: Optional[str]) -> Optional[str]:
    """The standard InChIKey a source states for its structure, if any.

    The stated key when it is standard; otherwise the key of the stated InChI
    when that is standard; otherwise None.
    """
    if not is_missing(inchikey) and len(str(inchikey)) == 27 and str(inchikey)[23] == "S":
        return str(inchikey)
    return _inchikey_from_inchi(inchi)


def _inchikey_of(mol: Any) -> Optional[str]:
    """The standard InChIKey of an RDKit molecule, or None."""
    try:
        with rdBase.BlockLogs():
            return Chem.MolToInchiKey(mol) or None
    except Exception:
        return None


def _add_aromatic_nh(smiles: str, reference_key: str) -> Optional[str]:
    """Put back the hydrogen(s) a SMILES dropped from aromatic ring nitrogens.

    The RDKit-cookbook repair for "can't kekulize": parse without
    sanitising, then give one, two or three neutral two-connected aromatic
    nitrogens an explicit hydrogen until the molecule sanitises *and* its
    InChIKey is ``reference_key``. The standard InChI treats the ring
    hydrogens as mobile, so any tautomer that sanitises gives the source's
    key; one that does not is a different compound and is not accepted.

    Args:
        smiles: The SMILES that failed to parse.
        reference_key: The InChIKey the source states for it.

    Returns:
        The repaired SMILES, or None when no combination gives the key.
    """
    with rdBase.BlockLogs():
        try:
            mol = Chem.MolFromSmiles(smiles, sanitize=False)
        except Exception:
            return None
        if mol is None:
            return None
        sites = [
            atom.GetIdx() for atom in mol.GetAtoms()
            if atom.GetSymbol() == "N" and atom.GetIsAromatic()
            and atom.GetNumExplicitHs() == 0 and atom.GetFormalCharge() == 0
            and atom.GetDegree() == 2
        ]
        trials = 0
        for n_hydrogens in range(1, min(_NH_REPAIR_MAX_HYDROGENS, len(sites)) + 1):
            for chosen in combinations(sites, n_hydrogens):
                trials += 1
                if trials > _NH_REPAIR_MAX_TRIALS:
                    return None
                trial = Chem.RWMol(mol)
                for idx in chosen:
                    trial.GetAtomWithIdx(idx).SetNumExplicitHs(1)
                try:
                    Chem.SanitizeMol(trial)
                except Exception:
                    continue
                if _keys_agree(_inchikey_of(trial), reference_key):
                    return Chem.MolToSmiles(trial)
    return None


def repair_structure(
    smiles: Optional[str],
    *,
    molfile: Optional[str] = None,
    inchi: Optional[str] = None,
    inchikey: Optional[str] = None,
) -> Tuple[Optional[str], Optional[str], str]:
    """Return a usable SMILES for a source's structure, rebuilding it if needed.

    A SMILES that parses is returned as it is. One that does not --- ChEBI's
    export drops the hydrogen of aromatic ring nitrogens, so valsartan's
    tetrazole reads ``c2nnnn2`` --- is rebuilt from what else the source
    says about the structure, in this order:

    1. its molfile (ChEBI's curated record, of which the SMILES is an export);
    2. its InChI;
    3. the SMILES itself, with the missing ring N-H put back
       (``nh_repair``).

    A rebuilt structure is accepted only when its InChIKey is the one the
    source states (or the key of the InChI it states): the full key, or the
    skeleton and charge when the source states no stereo. Otherwise the
    structure is given up as invalid rather than guessed.

    A SMILES that parses but is not the compound the source's InChIKey names
    is also rebuilt, from the molfile only, when one is given. ChEBI exports
    about 19,000 such SMILES: most lost the configuration of a double bond
    (``CCCCCC/C=CCCC...`` has one slash, so no stereo), and some 275 lost
    ring hydrogens and still parse (guanine as ``Nc1nc(=O)c2ncnc2n1``,
    C5H3N5O). The molfile is the curated record, and when its key is the
    stated one it wins. Without a molfile
    that agrees the SMILES is kept, and
    [`identity_consistent`][provesid.tools.identity_consistent] reports the
    disagreement.

    A missing SMILES is not rebuilt from the other fields: the source gave no
    structure, and that is reported as ``"none"``.

    Args:
        smiles: The source's SMILES, or None.
        molfile: The source's molfile (V2000 or V3000 block), or None.
        inchi: The source's InChI, or None.
        inchikey: The source's InChIKey, or None.

    Returns:
        A ``(smiles, origin, status)`` tuple: the usable SMILES, or None; the
        field it came from (``"smiles"``, ``"molfile"``, ``"inchi"``,
        ``"nh_repair"``), or None; and the
        [`STRUCTURE_STATUSES`][provesid.tools.STRUCTURE_STATUSES] entry.
        Without RDKit installed nothing is checked, and a SMILES is returned
        as ``"valid"``.

    Examples:
        >>> repair_structure("CCO")
        ('CCO', 'smiles', 'valid')
        >>> repair_structure("O=c1ncc(F)c(=O)n1",            # 5-fluorouracil, ChEBI
        ...                  inchikey="GHASVSINZRGABV-UHFFFAOYSA-N")
        ('O=c1[nH]cc(F)c(=O)[nH]1', 'nh_repair', 'repaired:nh_repair')
        >>> repair_structure("O=c1ncc(F)c(=O)n1", inchikey="XLYOFNOQVPJJNP-UHFFFAOYSA-N")
        (None, None, 'invalid')
        >>> repair_structure(None)
        (None, None, 'none')
    """
    if is_missing(smiles):
        return None, None, "none"
    if not RDKIT_AVAILABLE or Chem is None:
        return str(smiles), "smiles", "valid"

    def rebuild(origin: str) -> Optional[str]:
        """The SMILES of the molfile or InChI, when its key is the reference."""
        text = molfile if origin == "molfile" else inchi
        if is_missing(text):
            return None
        with rdBase.BlockLogs():
            try:
                mol = Chem.MolFromMolBlock(str(text)) if origin == "molfile" else Chem.MolFromInchi(str(text))
            except Exception:
                mol = None
        if mol is None or not _keys_agree(_inchikey_of(mol), reference):
            return None
        return Chem.MolToSmiles(mol)

    reference = _reference_inchikey(inchi, inchikey)
    parsed = _mol_from_smiles_quietly(smiles)
    if parsed is not None:
        if reference is None or is_missing(molfile) or _keys_agree(_inchikey_of(parsed), reference):
            return str(smiles), "smiles", "valid"
        rebuilt = rebuild("molfile")
        if rebuilt is not None:
            log.debug("SMILES %r is not %s; taken from the molfile.", smiles, reference)
            return rebuilt, "molfile", "repaired:molfile"
        return str(smiles), "smiles", "valid"

    if reference is None:
        log.debug("Unparsable SMILES %r and no InChIKey to check a repair against.", smiles)
        return None, None, "invalid"

    for origin in ("molfile", "inchi"):
        rebuilt = rebuild(origin)
        if rebuilt is not None:
            log.debug("Unparsable SMILES %r rebuilt from the %s.", smiles, origin)
            return rebuilt, origin, f"repaired:{origin}"

    repaired = _add_aromatic_nh(str(smiles), reference)
    if repaired is not None:
        log.debug("Unparsable SMILES %r repaired to %r.", smiles, repaired)
        return repaired, "nh_repair", "repaired:nh_repair"

    log.debug("Unparsable SMILES %r could not be rebuilt to %s.", smiles, reference)
    return None, None, "invalid"


def make_candidate(
    source: str,
    *,
    name: Optional[str] = None,
    iupac_name: Optional[str] = None,
    molecular_formula: Optional[str] = None,
    smiles: Optional[str] = None,
    molfile: Optional[str] = None,
    inchi: Optional[str] = None,
    inchikey: Optional[str] = None,
    dtxsid: Optional[str] = None,
    molecular_mass: Optional[float] = None,
    synonyms: Optional[str] = None,
    cas_candidates: Optional[List[str]] = None,
    derived_from: Optional[str] = None,
    polymer: bool = False,
) -> Dict[str, Any]:
    """Build one source's answer in the shape every comparison expects.

    A candidate is a plain dict with a fixed set of keys, so a ChEBI row and a
    ZeroPM row can be scored against each other without either side knowing
    where the other came from. The SMILES is canonicalised on the way in, and
    the molecular mass is taken from the source when it gives one and computed
    from the structure when it does not — both so that two sources stating the
    same compound differently still compare equal. For the same reason a
    non-standard InChI or InChIKey, which CompTox and ZeroPM store for some
    substances, is replaced by the standard one; see
    [`standardize_inchi_and_key`][provesid.tools.standardize_inchi_and_key].
    An InChIKey the source does not state is computed from its structure:
    records are grouped by InChIKey, so ``OCC`` without a key would otherwise
    be a different compound from ``CCO`` with one.

    A SMILES that RDKit cannot read is never passed on. It is rebuilt from the
    source's molfile or InChI, or repaired, when the result has the InChIKey
    the source states, and dropped otherwise; see
    [`repair_structure`][provesid.tools.repair_structure]. The string the
    source gave is kept in ``source_smiles_raw``, and ``structure_status``
    says what happened.

    Args:
        source: Display name of the source, e.g. ``"ChEBI"``. This is what
            appears in ``source_details`` and in the consensus report.
        name: The source's preferred name for the compound.
        iupac_name: The IUPAC name, where the source distinguishes it.
        molecular_formula: The molecular formula as the source states it.
        smiles: The structure as SMILES.
        molfile: The structure as a molfile, used only to rebuild a SMILES
            that does not parse.
        inchi: The structure as InChI. A non-standard one is replaced.
        inchikey: The InChIKey. A non-standard one is replaced.
        dtxsid: The DSSTox identifier, for sources that carry one.
        molecular_mass: The mass the source states; falls back to the mass
            RDKit computes from ``smiles``.
        synonyms: Synonyms, already flattened by
            [`normalize_synonyms`][provesid.tools.normalize_synonyms].
        cas_candidates: Every CAS the row mentions, in the source's order.
            Duplicates are dropped and the first occurrence kept, so the
            first number stays the one
            [`first_cas`][provesid.tools.first_cas] reports.
        derived_from: For a candidate found by another source's answer
            rather than by the query --- ChEMBL, which holds no CAS numbers,
            looked up by the structure ChEBI found for one --- that source's
            display name. Such a candidate is an echo, not a second opinion,
            and [`compute_consensus`][provesid.tools.compute_consensus] does
            not count it.
        polymer: Whether the source's record is a polymer drawn as its
            repeating unit. Its InChIKey is then the unit's, and says nothing
            about which substance the record is.

    Returns:
        The candidate record: a dict with the keys ``source``, ``name``,
        ``IUPAC_name``, ``molecular_formula``, ``SMILES``,
        ``canonical_smiles``, ``InChI``, ``InChIKey``, ``DTXSID``,
        ``molecular_mass``, ``Synonyms``, ``CAS_candidates``,
        ``structure_status``, ``structure_origin``, ``source_smiles_raw``,
        ``derived_from``, ``polymer``, and ``structure_inchi`` and
        ``structure_inchikey``, which are computed from ``SMILES`` and can
        differ from what the source states.

    Examples:
        >>> cand = make_candidate("ChEBI", name="aspirin", smiles="CC(=O)Oc1ccccc1C(=O)O")
        >>> cand["canonical_smiles"]
        'CC(=O)Oc1ccccc1C(=O)O'
        >>> round(cand["molecular_mass"], 2)
        180.16
        >>> make_candidate("CACTUS", smiles="OCC")["InChIKey"]
        'LFQSCWFLJHTTHZ-UHFFFAOYSA-N'
        >>> make_candidate("CompTox", smiles="CC(=O)C1C(=O)OC(C)=CC1=O",
        ...                inchikey="PGRHXDWITVMQBC-UHFFFAOYNA-N")["InChIKey"]
        'PGRHXDWITVMQBC-UHFFFAOYSA-N'

        ChEBI's SMILES for allopurinol lacks its ring N-H:

        >>> cand = make_candidate("ChEBI", smiles="Oc1ncnc2nncc12",
        ...                       inchikey="OFCNXPDARWKPPY-UHFFFAOYSA-N")
        >>> cand["structure_status"], cand["source_smiles_raw"]
        ('repaired:nh_repair', 'Oc1ncnc2nncc12')
    """
    raw_smiles = None if is_missing(smiles) else str(smiles)
    smiles, structure_origin, structure_status = repair_structure(
        raw_smiles, molfile=molfile, inchi=inchi, inchikey=inchikey
    )
    canonical_smiles, rdkit_mass = smiles_to_canonical_and_mass(smiles)
    inchi, inchikey = standardize_inchi_and_key(smiles, inchi, inchikey)
    structure_inchi = _inchi_from_smiles(smiles)
    structure_inchikey = _inchikey_from_inchi(structure_inchi)
    return {
        "source": source,
        "name": name,
        "IUPAC_name": iupac_name,
        "molecular_formula": molecular_formula,
        "SMILES": smiles,
        "canonical_smiles": canonical_smiles,
        "InChI": inchi,
        "InChIKey": pick_first(inchikey, structure_inchikey, _inchikey_from_inchi(inchi)),
        "DTXSID": dtxsid,
        "molecular_mass": pick_first(to_float(molecular_mass), rdkit_mass),
        "Synonyms": synonyms,
        "CAS_candidates": list(dict.fromkeys(cas_candidates or [])),
        "structure_status": structure_status,
        "structure_origin": structure_origin,
        "source_smiles_raw": raw_smiles,
        "derived_from": derived_from,
        "polymer": polymer,
        "structure_inchi": structure_inchi,
        "structure_inchikey": structure_inchikey,
    }


STEREO_AGREEMENTS = ("agree", "incomplete", "contradictory")
"""How the exact forms several sources give for one compound compare.

``agree``
    The same stereochemistry and isotopes in every source.
``incomplete``
    The forms differ, but one only leaves out what the other states: a flat
    structure beside an enantiomer, or a double bond without its geometry.
``contradictory``
    Two sources state different things: opposite configurations, or a
    labelled and an unlabelled compound.
"""


def exact_form(candidate: Dict[str, Any]) -> Tuple[Optional[str], Optional[str]]:
    """The exact compound a candidate stands for, as ``(InChIKey, InChI)``.

    That of its structure when it has one, since the structure is what a
    result returns; what the source states otherwise.

    Args:
        candidate: A record from
            [`make_candidate`][provesid.tools.make_candidate].

    Returns:
        The InChIKey and the InChI, each None when unknown.

    Examples:
        >>> exact_form(make_candidate("CompTox", smiles="CC=CC",
        ...                           inchikey="IAQRGUVFOMOMEM-ONEGZZNKSA-N"))[0]
        'IAQRGUVFOMOMEM-UHFFFAOYSA-N'
    """
    if not is_missing(candidate.get("structure_inchikey")):
        return candidate["structure_inchikey"], candidate.get("structure_inchi")
    inchikey, inchi = candidate.get("InChIKey"), candidate.get("InChI")
    return (
        None if is_missing(inchikey) else str(inchikey),
        None if is_missing(inchi) else str(inchi),
    )


def _split_inchi(inchi: str) -> Tuple[str, str]:
    """An InChI as (main and stereo layers without protonation, isotope layers)."""
    main, _, isotopes = inchi.partition("/i")
    return re.sub(r"/p[+-]\d+", "", main), isotopes


def compare_stereo(left: Tuple[Optional[str], Optional[str]],
                   right: Tuple[Optional[str], Optional[str]]) -> str:
    """Compare the stereochemistry of two forms of one compound.

    Both must have the same InChIKey skeleton. Their InChIs are compared
    rather than their SMILES, so that two tautomers, or an acid and its anion,
    differ only if their stereochemistry does.

    Args:
        left: One form, as [`exact_form`][provesid.tools.exact_form] gives it.
        right: The other form.

    Returns:
        One of [`STEREO_AGREEMENTS`][provesid.tools.STEREO_AGREEMENTS]. With
        an InChIKey only, a key without stereochemistry is ``"incomplete"``
        beside one that has some, and two different ones that both have some
        are ``"contradictory"``.

    Examples:
        >>> form = lambda smiles: exact_form(make_candidate("x", smiles=smiles))
        >>> compare_stereo(form("CC=CC"), form("C/C=C/C"))
        'incomplete'
        >>> compare_stereo(form("C/C=C\\\\C"), form("C/C=C/C"))
        'contradictory'
        >>> compare_stereo(form("C[C@H](N)C(=O)O"), form("C[C@H](N)C(=O)[O-]"))
        'agree'
    """
    (left_key, left_inchi), (right_key, right_inchi) = left, right
    if left_key == right_key:
        return "agree"

    if left_inchi and right_inchi:
        (left_main, left_isotopes) = _split_inchi(left_inchi)
        (right_main, right_isotopes) = _split_inchi(right_inchi)
        if left_isotopes != right_isotopes:
            return "contradictory"
        if left_main == right_main:
            return "agree"
        # A form without stereochemistry contradicts none. Settled here, since
        # RDKit can read the InChIs of two drawings as different tautomers.
        if not all(re.search(r"/[bt]", main) for main in (left_main, right_main)):
            return "incomplete"
        if RDKIT_AVAILABLE and Chem is not None:
            with rdBase.BlockLogs():
                left_mol, right_mol = Chem.MolFromInchi(left_main), Chem.MolFromInchi(right_main)
            if left_mol is not None and right_mol is not None:
                # As a query, an atom or bond without stereo matches any.
                one_has_less = (
                    left_mol.HasSubstructMatch(right_mol, useChirality=True)
                    or right_mol.HasSubstructMatch(left_mol, useChirality=True)
                )
                return "incomplete" if one_has_less else "contradictory"

    left_block, right_block = str(left_key)[15:23], str(right_key)[15:23]
    if left_block == right_block:
        return "agree"
    return "incomplete" if "UHFFFAOY" in (left_block, right_block) else "contradictory"


def adds_only_double_bonds(specific: Tuple[Optional[str], Optional[str]],
                           general: Tuple[Optional[str], Optional[str]]) -> bool:
    """Whether one form is another plus the geometry of double bonds.

    Such detail is safe to keep: a registry number given to a compound
    without its geometry still means that compound, usually the *trans* one.
    A stereocentre is different, since a racemate has its own number.

    Args:
        specific: The form that may say more, as
            [`exact_form`][provesid.tools.exact_form] gives it.
        general: The form that may say less.

    Returns:
        True when ``specific`` states the geometry of more double bonds,
        contradicts none, and the two are otherwise the same. False when an
        InChI is missing.

    Examples:
        >>> form = lambda smiles: exact_form(make_candidate("x", smiles=smiles))
        >>> adds_only_double_bonds(form("C/C=C/C"), form("CC=CC"))
        True
        >>> adds_only_double_bonds(form("CC=CC"), form("C/C=C/C"))
        False
        >>> adds_only_double_bonds(form("C[C@H](O)CC"), form("CC(O)CC"))
        False
    """
    if not specific[1] or not general[1]:
        return False

    def without_bonds(inchi: str) -> Tuple[str, int]:
        """The InChI without its /b layer, and how many bonds that defines.

        In the layer, ``18-17+`` is one bond; a comma separates bonds, and a
        semicolon the components of a salt.
        """
        layer = re.search(r"/b[^/]*", inchi)
        if layer is None:
            return inchi, 0
        return inchi.replace(layer.group(), "", 1), len(re.findall(r"[+-](?=[,;]|$)", layer.group()))

    specific_rest, specific_bonds = without_bonds(specific[1])
    general_rest, general_bonds = without_bonds(general[1])
    return (
        specific_rest == general_rest
        and specific_bonds > general_bonds
        and compare_stereo(specific, general) == "incomplete"
    )


def stereo_agreement(candidates: List[Dict[str, Any]]) -> Optional[str]:
    """Whether several sources give one compound the same stereochemistry.

    Args:
        candidates: Independent candidates for one compound: the same
            InChIKey skeleton, one per source.

    Returns:
        The worst comparison of any two, one of
        [`STEREO_AGREEMENTS`][provesid.tools.STEREO_AGREEMENTS]; None when
        fewer than two of them have a structure or an InChIKey to compare.

    Examples:
        >>> flat = make_candidate("ChEBI", smiles="CC(O)C(=O)O")
        >>> left = make_candidate("CompTox", smiles="C[C@H](O)C(=O)O")
        >>> right = make_candidate("PubChemID", smiles="C[C@@H](O)C(=O)O")
        >>> stereo_agreement([flat, left]), stereo_agreement([flat, left, right])
        ('incomplete', 'contradictory')
        >>> stereo_agreement([left]) is None
        True
    """
    forms = [form for form in map(exact_form, candidates) if form[0] is not None]
    if len(forms) < 2:
        return None
    distinct = list(dict(forms).items())
    found = {compare_stereo(a, b) for a, b in combinations(distinct, 2)} | {"agree"}
    return max(found, key=STEREO_AGREEMENTS.index)


def candidate_similarity(left: Dict[str, Any], right: Dict[str, Any]) -> float:
    """Score how strongly two candidates agree that they describe one compound.

    Each field the two candidates *both* carry contributes its weight to the
    denominator and, when the values match, to the numerator. Fields only one
    side has are ignored entirely, so a sparse source is neither rewarded nor
    punished for its silence — it simply has less to say.

    The weights rank the evidence: canonical SMILES (4) above CAS overlap and
    InChIKey (3 each), above InChI (2) and mass agreement (2), above formula
    (1) and name similarity (1). Mass and name score partially — a mass within
    0.2 scores full, within 1.0 scores half; a name similarity of 0.9 scores
    full, 0.7 scores half. Two SMILES whose candidates carry the same
    InChIKey count as agreeing: they are tautomers (ChEBI writes allopurinol
    ``Oc1ncnc2[nH]ncc12``, PubChem ``O=c1[nH]cnc2[nH]ncc12``), which the
    standard InChI deliberately does not tell apart.

    Args:
        left: One candidate record.
        right: The other candidate record.

    Returns:
        Weighted agreement in [0, 1]. Returns 0.0 when either side is None or
        when the two share no comparable field at all — note that "no shared
        evidence" and "shared evidence that disagrees" both come back as 0.0.

    Examples:
        >>> a = make_candidate("ChEBI", smiles="CC(=O)Oc1ccccc1C(=O)O")
        >>> b = make_candidate("CompTox", smiles="CC(=O)Oc1ccccc1C(=O)O")
        >>> candidate_similarity(a, b)
        1.0
    """
    if left is None or right is None:
        return 0.0

    score = 0.0
    weight = 0.0

    left_cas = set(left.get("CAS_candidates") or [])
    right_cas = set(right.get("CAS_candidates") or [])
    if left_cas and right_cas:
        weight += 3.0
        if left_cas.intersection(right_cas):
            score += 3.0

    left_ik = left.get("InChIKey")
    right_ik = right.get("InChIKey")
    same_key = not is_missing(left_ik) and str(left_ik) == str(right_ik)

    left_smiles = left.get("canonical_smiles")
    right_smiles = right.get("canonical_smiles")
    if not is_missing(left_smiles) and not is_missing(right_smiles):
        weight += 4.0
        if left_smiles == right_smiles or same_key:
            score += 4.0

    if not is_missing(left_ik) and not is_missing(right_ik):
        weight += 3.0
        if str(left_ik) == str(right_ik):
            score += 3.0

    left_inchi = left.get("InChI")
    right_inchi = right.get("InChI")
    if not is_missing(left_inchi) and not is_missing(right_inchi):
        weight += 2.0
        if str(left_inchi) == str(right_inchi):
            score += 2.0

    left_formula = left.get("molecular_formula")
    right_formula = right.get("molecular_formula")
    if not is_missing(left_formula) and not is_missing(right_formula):
        weight += 1.0
        if str(left_formula) == str(right_formula):
            score += 1.0

    left_mass = to_float(left.get("molecular_mass"))
    right_mass = to_float(right.get("molecular_mass"))
    if left_mass is not None and right_mass is not None:
        weight += 2.0
        diff = abs(left_mass - right_mass)
        if diff <= 0.2:
            score += 2.0
        elif diff <= 1.0:
            score += 1.0

    name_sim = text_similarity(left.get("name"), right.get("name"))
    if name_sim > 0.0:
        weight += 1.0
        if name_sim >= 0.9:
            score += 1.0
        elif name_sim >= 0.7:
            score += 0.5

    if weight == 0.0:
        return 0.0
    return score / weight




def candidate_compatible_with_consensus(
    candidate: Optional[Dict[str, Any]],
    consensus: Optional[Dict[str, Any]],
    threshold: float = 0.35,
) -> bool:
    """Decide whether a candidate may contribute to a result the consensus anchors.

    A source that disagrees with the consensus is describing a different
    compound, and letting it fill empty fields would assemble one record out
    of two substances. This is the gate that keeps that from happening.

    Args:
        candidate: The candidate under consideration, or None.
        consensus: The consensus candidate to measure against, or None when
            no consensus was reached.
        threshold: Minimum
            [`candidate_similarity`][provesid.tools.candidate_similarity]
            required. The default of 0.35 is permissive by design: it rejects a
            different compound without rejecting a sparse source that agrees on
            what little it states.

    Returns:
        True when the candidate agrees with the consensus closely enough, when
        it *is* the consensus source, or when there is no consensus to
        contradict. False when the candidate is None.

    Examples:
        >>> aspirin = make_candidate("ChEBI", smiles="CC(=O)Oc1ccccc1C(=O)O")
        >>> also_aspirin = make_candidate("CompTox", smiles="CC(=O)OC1=C(C=CC=C1)C(O)=O")
        >>> ethanol = make_candidate("ZeroPM", smiles="CCO")
        >>> candidate_compatible_with_consensus(also_aspirin, aspirin)
        True
        >>> candidate_compatible_with_consensus(ethanol, aspirin)
        False
    """
    if candidate is None:
        return False
    if consensus is None:
        return True
    if candidate.get("source") == consensus.get("source"):
        return True
    return candidate_similarity(candidate, consensus) >= threshold


def pick_casrn(candidates: List[Optional[Dict[str, Any]]]) -> Optional[str]:
    """Choose one CAS number for a hit from the candidates that make it up.

    Candidates are asked in the order given, and the first number of the
    first one that has any is the answer. A candidate from one of the
    [`UNRANKED_CAS_SOURCES`][provesid.tools.UNRANKED_CAS_SOURCES] that lists
    more than one number is asked last, because its first number is only the
    lowest: ChEBI lists (R)-camphor as ``76-22-2`` and ``464-49-3``, and
    CompTox, whose ``CASRN`` column is the current number, gives
    ``464-49-3``, the number for that stereoisomer. One number needs no
    ranking, so a source that gives only one keeps its place: for
    inorganics, PubChem often puts another form first (iron(II) oxide,
    ChEBI's ``1345-25-1``, is ``17125-56-3`` there).

    Args:
        candidates: The candidates applied to the hit, most trusted first.
            None entries are skipped.

    Returns:
        The chosen CAS number, or None when no candidate has one.

    Examples:
        >>> chebi = make_candidate("ChEBI", cas_candidates=["76-22-2", "464-49-3"])
        >>> comptox = make_candidate("CompTox", cas_candidates=["464-49-3"])
        >>> pick_casrn([chebi, comptox])
        '464-49-3'
        >>> pick_casrn([chebi, None])
        '76-22-2'
        >>> pick_casrn([make_candidate("ChEBI", cas_candidates=["1345-25-1"]),
        ...             make_candidate("PubChemID", cas_candidates=["17125-56-3", "1345-25-1"])])
        '1345-25-1'
        >>> pick_casrn([]) is None
        True
    """
    def offers_an_unranked_choice(cand: Dict[str, Any]) -> bool:
        return cand.get("source") in UNRANKED_CAS_SOURCES and len(cand.get("CAS_candidates") or []) > 1

    present = [cand for cand in candidates if cand is not None]
    # sorted() is stable, so the order given is kept within each group.
    for cand in sorted(present, key=offers_an_unranked_choice):
        cas = first_cas(cand.get("CAS_candidates") or [])
        if cas is not None:
            return cas
    return None


def apply_candidate_to_result(result: Dict[str, Any], candidate: Optional[Dict[str, Any]]) -> None:
    """Fill a result's empty fields from a candidate, in place.

    Never overwrites: a field already carrying a value is left alone, so
    applying candidates in priority order means the most trusted source that
    had something to say wins each field independently. A result can therefore
    take its structure from one source and its name from another.

    ``CASRN`` is not filled here. Which source's CAS is best depends on all
    the candidates together, so the caller chooses it with
    [`pick_casrn`][provesid.tools.pick_casrn].

    A SMILES that RDKit cannot read counts as missing: it neither fills the
    field nor keeps a later, compatible source's structure out of it.

    Args:
        result: The result dict to fill, modified in place.
        candidate: The candidate to read from. None is a no-op.

    Returns:
        None. The mutation is the point.

    Examples:
        >>> result = {"name": "aspirin", "SMILES": None}
        >>> apply_candidate_to_result(result, make_candidate(
        ...     "CompTox", name="Aspirin", smiles="CC(=O)OC1=C(C=CC=C1)C(O)=O"))
        >>> result["name"], result["SMILES"], result["source"]
        ('aspirin', 'CC(=O)OC1=C(C=CC=C1)C(O)=O', 'CompTox')
    """
    if candidate is None:
        return

    if not is_parsable_smiles(result.get("SMILES")):
        result["SMILES"] = None
    candidate_smiles = candidate.get("SMILES")
    if not is_parsable_smiles(candidate_smiles):
        candidate_smiles = None

    result["name"] = pick_first(result.get("name"), candidate.get("name"))
    result["IUPAC_name"] = pick_first(result.get("IUPAC_name"), candidate.get("IUPAC_name"))
    result["molecular_formula"] = pick_first(result.get("molecular_formula"), candidate.get("molecular_formula"))
    result["SMILES"] = pick_first(result.get("SMILES"), candidate_smiles)
    result["InChI"] = pick_first(result.get("InChI"), candidate.get("InChI"))
    result["InChIKey"] = pick_first(result.get("InChIKey"), candidate.get("InChIKey"))
    result["DTXSID"] = pick_first(result.get("DTXSID"), candidate.get("DTXSID"))
    result["molecular_mass"] = pick_first(result.get("molecular_mass"), candidate.get("molecular_mass"))
    result["Synonyms"] = pick_first(result.get("Synonyms"), normalize_synonyms(candidate.get("Synonyms")))

    if is_missing(result.get("source")) and candidate_smiles is not None:
        result["source"] = candidate.get("source")


def compute_consensus(candidates: Dict[str, Optional[Dict[str, Any]]]) -> Tuple[Optional[str], Dict[str, float], float]:
    """Hold the vote: which source's answer do the others corroborate?

    Every candidate is scored against every other with
    [`candidate_similarity`][provesid.tools.candidate_similarity] and given the
    mean of those scores as its support. The winner is the best-supported
    source — but among sources within 0.05 of the top score, the more reputable
    one wins instead. That tie-break matters because support is an average over
    *comparable* fields: a source stating almost nothing can agree perfectly on
    that little and score higher than a richer source that agrees about far
    more.

    Reputation order is ChEBI, CompTox, PubChemID, ZeroPM, ChEMBL; a source
    not on that list sorts last.

    A candidate with ``derived_from`` set does not vote. It was found through
    another source's answer --- ChEMBL by the structure ChEBI found for a CAS
    number --- so it agrees with that answer by construction, and counting it
    would hand any wrong first hit a free confirmation.

    Args:
        candidates: Source key to candidate record. Entries whose value is
            None, or that are ``derived_from`` another source, are ignored,
            so a source that found nothing does not vote.

    Returns:
        A tuple of:

        - the winning source key, or None when no independent source found
          anything;
        - per-source agreement with the winner, the winner itself scoring 1.0;
        - the mean of those scores, which is what becomes ``confidence``.

    Examples:
        >>> a = make_candidate("ChEBI", smiles="CC(=O)Oc1ccccc1C(=O)O")
        >>> b = make_candidate("CompTox", smiles="CC(=O)Oc1ccccc1C(=O)O")
        >>> source, scores, overall = compute_consensus({"chebi": a, "comptox": b})
        >>> source, overall
        ('chebi', 1.0)
        >>> echo = make_candidate("ChEMBL", smiles="CC(=O)Oc1ccccc1C(=O)O", derived_from="ChEBI")
        >>> compute_consensus({"chebi": a, "chembl": echo})[1]
        {'chebi': 1.0}
    """
    valid = {
        k: v for k, v in candidates.items()
        if v is not None and not v.get("derived_from")
    }
    if not valid:
        return None, {}, 0.0

    support: Dict[str, float] = {}
    sources = list(valid.keys())
    for source in sources:
        others = [other for other in sources if other != source]
        if not others:
            support[source] = 1.0
            continue
        sims = [candidate_similarity(valid[source], valid[other]) for other in others]
        support[source] = sum(sims) / len(sims)

    priority = ["chebi", "comptox", "pubchem", "zeropm", "chembl"]
    # Among sources within _PRIORITY_TOLERANCE of the top support score, prefer
    # by reputation (priority list).  This prevents a source missing structural
    # fields (e.g. no SMILES) from artificially inflating its support score
    # and winning over a more reputable source with essentially the same agreement.
    _PRIORITY_TOLERANCE = 0.05
    max_support = max(support.values())
    top_sources = [
        src for src in support if max_support - support[src] <= _PRIORITY_TOLERANCE
    ]
    top_sources.sort(
        key=lambda src: priority.index(src) if src in priority else len(priority)
    )
    consensus_source = top_sources[0]

    consensus_candidate = valid[consensus_source]
    source_match_scores = {
        src: (1.0 if src == consensus_source else candidate_similarity(consensus_candidate, valid[src]))
        for src in sources
    }
    overall = sum(source_match_scores.values()) / len(source_match_scores)
    return consensus_source, source_match_scores, overall


def candidate_from_chebi_row(row: Dict[str, Any]) -> Dict[str, Any]:
    """Adapt one ChEBI SDF row into a candidate record.

    Args:
        row: A row as [`ChebiSDF`][provesid.chebi_sdf.ChebiSDF] returns it.

    Returns:
        The candidate record. ChEBI states no mass, so the mass comes from
        RDKit via [`make_candidate`][provesid.tools.make_candidate]. The
        row's molfile is passed on, so that a SMILES ChEBI exported without
        an aromatic N-H (6% of its records) is rebuilt from it, and so that
        a polymer is recognised. The CAS
        numbers come from the ``CAS Registry Numbers`` field alone: the rest
        of the row, the InChI in particular, can contain CAS-shaped strings.
        ChEBI lists them sorted as text, which is no ranking, so they are
        reordered by [`sort_cas_by_number`][provesid.tools.sort_cas_by_number].

    Examples:
        >>> from provesid import ChebiSDF
        >>> row = ChebiSDF().get_compound_by_id("CHEBI:15365")   # doctest: +SKIP
        >>> cand = candidate_from_chebi_row(row)                 # doctest: +SKIP
        >>> cand["name"], cand["CAS_candidates"], round(cand["molecular_mass"], 2)  # doctest: +SKIP
        ('acetylsalicylic acid', ['50-78-2'], 180.16)
    """
    return make_candidate(
        "ChEBI",
        name=row.get("ChEBI NAME"),
        iupac_name=row.get("ChEBI NAME"),
        molecular_formula=row.get("FORMULA"),
        smiles=row.get("SMILES"),
        molfile=row.get("molfile"),
        inchi=row.get("INCHI"),
        inchikey=row.get("INCHIKEY"),
        synonyms=normalize_synonyms(row.get("SYNONYM")),
        cas_candidates=sort_cas_by_number(extract_cas_values(row.get("CAS Registry Numbers"))),
        polymer=is_polymer_molfile(row.get("molfile")),
    )


def candidate_from_comptox_row(row: Dict[str, Any]) -> Dict[str, Any]:
    """Adapt one CompTox row into a candidate record.

    Args:
        row: A row as [`CompToxID`][provesid.comptox.CompToxID] returns it.

    Returns:
        The candidate record, carrying the DTXSID and preferring the average
        mass over the monoisotopic one.

    Examples:
        >>> from provesid import CompToxID
        >>> cand = candidate_from_comptox_row(CompToxID().get_by_casrn("50-78-2"))  # doctest: +SKIP
        >>> cand["DTXSID"], cand["molecular_mass"]               # doctest: +SKIP
        ('DTXSID5020108', 180.159)
    """
    return make_candidate(
        "CompTox",
        name=row.get("PREFERRED_NAME"),
        iupac_name=row.get("IUPAC_NAME"),
        molecular_formula=row.get("MOLECULAR_FORMULA"),
        smiles=row.get("SMILES"),
        inchi=row.get("INCHI"),
        inchikey=row.get("INCHIKEY"),
        dtxsid=row.get("DTXSID"),
        molecular_mass=pick_first(row.get("AVERAGE_MASS"), row.get("MONOISOTOPIC_MASS")),
        synonyms=normalize_synonyms(row.get("identifiers")),
        cas_candidates=extract_cas_values([row.get("CASRN"), row.get("identifiers")]),
    )


def candidate_from_pubchem_row(row: Dict[str, Any]) -> Dict[str, Any]:
    """Adapt one PubChem row into a candidate record.

    Args:
        row: A row as [`PubChemID`][provesid.pubchem_id.PubChemID] returns it.

    Returns:
        The candidate record.

    Examples:
        >>> from provesid import PubChemID
        >>> cand = candidate_from_pubchem_row(PubChemID().get_by_cid(2244))  # doctest: +SKIP
        >>> cand["name"], cand["molecular_mass"], cand["CAS_candidates"]     # doctest: +SKIP
        ('Aspirin', 180.16, ['50-78-2'])
    """
    return make_candidate(
        "PubChemID",
        name=row.get("cmpdname"),
        iupac_name=row.get("iupacname"),
        molecular_formula=row.get("mf"),
        smiles=row.get("smiles"),
        inchi=row.get("inchi"),
        inchikey=row.get("inchikey"),
        molecular_mass=row.get("mw"),
        synonyms=normalize_synonyms(row.get("synonyms")),
        cas_candidates=extract_cas_values(row.get("cas_numbers")),
    )


def candidate_from_zeropm_name_table(name: str, table: pd.DataFrame) -> Optional[Dict[str, Any]]:
    """Adapt a ZeroPM name-lookup table into a single candidate record.

    ZeroPM answers a name with a ranked table rather than a row. The
    best-ranked entry supplies the structure; every name in the table becomes
    a synonym and every CAS a candidate CAS, which is what makes ZeroPM a
    useful corroborator of *identifiers* even where its structures are thin.
    ZeroPM publishes InChI but not SMILES, so the SMILES is derived.

    Args:
        name: The queried name, kept as the candidate's name.
        table: The lookup table, sorted by ``rank`` when that column exists.

    Returns:
        The candidate record, or None when the table is empty or None.

    Examples:
        >>> table = pd.DataFrame({"rank": [2, 1],
        ...                       "inchi": ["InChI=1S/CH4/h1H4", "InChI=1S/CH2O/c1-2/h1H2"],
        ...                       "inchikey": ["VNWKTOKETHGBQD-UHFFFAOYSA-N", "WSFSSNUMVMOOMR-UHFFFAOYSA-N"],
        ...                       "cas": ["74-82-8", "50-00-0"]})
        >>> cand = candidate_from_zeropm_name_table("Formaldehyde", table)
        >>> cand["SMILES"], cand["InChIKey"], cand["CAS_candidates"]
        ('C=O', 'WSFSSNUMVMOOMR-UHFFFAOYSA-N', ['50-00-0', '74-82-8'])
    """
    if table is None or table.empty:
        return None

    working = table.copy()
    if "rank" in working.columns:
        working = working.sort_values(by="rank", ascending=True, kind="stable")

    first = working.iloc[0]
    inchi = first.get("inchi")
    smiles = inchi_to_smiles(inchi)

    cas_values = []
    if "cas" in working.columns:
        cas_values = [str(v) for v in working["cas"].dropna().astype(str).tolist()]

    synonyms = None
    if "name" in working.columns and not working["name"].dropna().empty:
        synonyms = normalize_synonyms(working["name"].dropna().astype(str).unique().tolist())

    return make_candidate(
        "ZeroPM",
        name=name,
        iupac_name=name,
        smiles=smiles,
        inchi=inchi,
        inchikey=first.get("inchikey"),
        synonyms=synonyms,
        cas_candidates=extract_cas_values(cas_values),
    )


def candidate_from_zeropm_smiles(smiles_query: str, zeropm: ZeroPM) -> Optional[Dict[str, Any]]:
    """Adapt a ZeroPM structure lookup into a single candidate record.

    ZeroPM cannot be queried by structure directly. The SMILES is resolved to
    CAS numbers first, and the first five, in ZeroPM's order, are looked up
    and pooled — a cap, because a structure that matches many registry
    entries would otherwise cost one query each for no added agreement.

    Args:
        smiles_query: The structure to look up, as SMILES.
        zeropm: An initialised [`ZeroPM`][provesid.zeropm.ZeroPM] client.

    Returns:
        The candidate record. When the CAS numbers resolve to no rows, a
        minimal candidate carrying just the query structure and those CAS
        numbers is returned instead — they are still evidence. None when the
        structure resolves to no CAS at all.

        The structure is taken from a row whose InChIKey is the query's, when
        there is one: the pooled CAS numbers include relatives, and for
        ``"CCO"`` the first is 13C-labelled ethanol.

    Examples:
        >>> from provesid import ZeroPM
        >>> cand = candidate_from_zeropm_smiles("CCO", ZeroPM())  # doctest: +SKIP
        >>> cand["InChIKey"], "64-17-5" in cand["CAS_candidates"]  # doctest: +SKIP
        ('LFQSCWFLJHTTHZ-UHFFFAOYSA-N', True)
    """
    cas_result = zeropm.get_cas_from_smiles(smiles_query)
    cas_values = extract_cas_values(cas_result)
    if not cas_values:
        return None

    tables = []
    for cas in cas_values[:5]:
        table = zeropm.get_id_table_from_cas(cas)
        if table is not None and not table.empty:
            tables.append(table)

    if not tables:
        return make_candidate("ZeroPM", smiles=smiles_query, cas_candidates=cas_values)

    combined = pd.concat(tables, ignore_index=True)
    # The CAS numbers are not ranked and include relatives of the query: for
    # "CCO" they include 14742-23-5, 13C-labelled ethanol. Take the structure
    # from a row that is the query, when one is.
    query_key = inchikey_from_smiles(smiles_query)
    same_structure = combined[combined["inchikey"] == query_key] if query_key else combined.iloc[0:0]
    first = same_structure.iloc[0] if not same_structure.empty else combined.iloc[0]
    inchi = first.get("inchi")
    smiles = pick_first(smiles_query, inchi_to_smiles(inchi))

    synonyms = None
    if "synonyms" in combined.columns and not combined["synonyms"].dropna().empty:
        synonyms = normalize_synonyms(combined["synonyms"].dropna().astype(str).unique().tolist())

    return make_candidate(
        "ZeroPM",
        smiles=smiles,
        inchi=inchi,
        inchikey=first.get("inchikey"),
        synonyms=synonyms,
        cas_candidates=extract_cas_values(cas_values),
    )


def candidate_from_chembl_row(row: Dict[str, Any], chembl: Optional[CheMBL] = None) -> Dict[str, Any]:
    """Adapt one ChEMBL row into a candidate record.

    Args:
        row: A row as [`CheMBL`][provesid.chembl.CheMBL] returns it.
        chembl: An optional client, used to fetch the molecular mass, which
            lives in a properties table rather than in the row. Without it the
            mass falls back to RDKit. A failed fetch is swallowed: the
            candidate is worth having without its mass.

    Returns:
        The candidate record. ChEMBL states no formula. Its synonyms are
        sorted alphabetically, so the CAS numbers among them are reordered by
        [`sort_cas_by_number`][provesid.tools.sort_cas_by_number].

    Examples:
        >>> row = {"pref_name": "ASPIRIN", "canonical_smiles": "CC(=O)Oc1ccccc1C(=O)O",
        ...        "standard_inchi_key": "BSYNRYMUTXBXSQ-UHFFFAOYSA-N",
        ...        "synonyms": ["Aspirin", "50-78-2"]}
        >>> cand = candidate_from_chembl_row(row)
        >>> cand["name"], cand["CAS_candidates"], round(cand["molecular_mass"], 2)
        ('ASPIRIN', ['50-78-2'], 180.16)
    """
    props = None
    molregno = row.get("molregno")
    if chembl is not None and not is_missing(molregno):
        try:
            props = chembl.get_properties(int(molregno))
        except Exception:
            props = None

    return make_candidate(
        "ChEMBL",
        name=row.get("pref_name"),
        molecular_formula=None,
        smiles=row.get("canonical_smiles"),
        inchi=row.get("standard_inchi"),
        inchikey=row.get("standard_inchi_key"),
        molecular_mass=(props or {}).get("mw_freebase"),
        synonyms=normalize_synonyms(row.get("synonyms")),
        cas_candidates=sort_cas_by_number(extract_cas_values(row.get("synonyms"))),
    )


def candidate_from_pubchem_online(
    row: Dict[str, Any], synonyms: Optional[List[str]] = None
) -> Dict[str, Any]:
    """Adapt one PUG-REST property row into a candidate record.

    The online counterpart of
    [`candidate_from_pubchem_row`][provesid.tools.candidate_from_pubchem_row].
    It is kept apart from it, under its own source name, so that a result the
    network supplied can never be mistaken for one the local database did.

    Args:
        row: One row of
            [`get_properties_for_cids`][provesid.pubchem.PubChemAPI.get_properties_for_cids],
            asked for ``Title``, ``IUPACName``, ``MolecularFormula``,
            ``SMILES``, ``InChI``, ``InChIKey`` and ``MolecularWeight``.
        synonyms: The compound's synonyms from
            [`get_compound_synonyms`][provesid.pubchem.PubChemAPI.get_compound_synonyms],
            which is where PubChem keeps its CAS numbers.

    Returns:
        The candidate record, with source ``"PubChem (online)"``.

    Examples:
        >>> cand = candidate_from_pubchem_online(
        ...     {"CID": 2244, "Title": "Aspirin", "SMILES": "CC(=O)OC1=CC=CC=C1C(=O)O",
        ...      "MolecularWeight": "180.16"},
        ...     ["aspirin", "50-78-2"])
        >>> cand["source"], cand["CAS_candidates"], cand["molecular_mass"]
        ('PubChem (online)', ['50-78-2'], 180.16)
    """
    return make_candidate(
        "PubChem (online)",
        name=row.get("Title"),
        iupac_name=row.get("IUPACName"),
        molecular_formula=row.get("MolecularFormula"),
        smiles=row.get("SMILES"),
        inchi=row.get("InChI"),
        inchikey=row.get("InChIKey"),
        molecular_mass=row.get("MolecularWeight"),
        synonyms=normalize_synonyms(synonyms),
        cas_candidates=extract_cas_values(synonyms),
    )


def candidate_from_cactus(smiles: str, names: Optional[List[str]] = None) -> Dict[str, Any]:
    """Adapt an NCI/CADD Chemical Identifier Resolver answer into a candidate.

    CACTUS answers one representation per request, so the caller asks for the
    two that matter --- the structure and the name list --- and everything
    else is derived here: the InChIKey by RDKit, the CAS numbers from the
    names, among which CACTUS lists them. CACTUS's order is no ranking
    (ethanol's first CAS is ``121182-78-3``, not ``64-17-5``), so they are
    reordered by [`sort_cas_by_number`][provesid.tools.sort_cas_by_number].

    Args:
        smiles: The SMILES CACTUS resolved the identifier to.
        names: The ``names`` representation, one name per entry, most
            preferred first.

    Returns:
        The candidate record, with source ``"CACTUS"``.

    Examples:
        >>> cand = candidate_from_cactus("CC(=O)Oc1ccccc1C(O)=O", ["Aspirin", "50-78-2"])
        >>> cand["source"], cand["name"], cand["CAS_candidates"]
        ('CACTUS', 'Aspirin', ['50-78-2'])
    """
    names = [name for name in (names or []) if not is_missing(name)]
    return make_candidate(
        "CACTUS",
        name=names[0] if names else None,
        smiles=smiles,
        inchikey=inchikey_from_smiles(smiles),
        synonyms=normalize_synonyms(names),
        cas_candidates=sort_cas_by_number(extract_cas_values(names)),
    )





def smiles_to_canonical_and_mass(smiles: Optional[str]) -> Tuple[Optional[str], Optional[float]]:
    """Canonicalise a SMILES string and weigh it in a single RDKit parse.

    Both are needed for every candidate, and parsing is the expensive part, so
    they are produced together.

    Args:
        smiles: The SMILES string, or None.

    Returns:
        A ``(canonical_smiles, molecular_mass)`` tuple. Both are None when the
        input is missing or RDKit cannot parse it. Without RDKit installed,
        the SMILES is passed through unchanged and the mass is None — an
        uncanonicalised structure still matches an identical string from
        another source.

    Examples:
        >>> smiles, mass = smiles_to_canonical_and_mass("OCC")
        >>> smiles, round(mass, 3)
        ('CCO', 46.069)
        >>> smiles_to_canonical_and_mass("not a smiles")
        (None, None)
    """
    if is_missing(smiles):
        return None, None

    if not RDKIT_AVAILABLE or Chem is None:
        return str(smiles), None

    try:
        mol = Chem.MolFromSmiles(str(smiles))
        if mol is None:
            return None, None
        canonical = Chem.MolToSmiles(mol, canonical=True)
        mass = float(Descriptors.MolWt(mol)) if Descriptors is not None else None
        return canonical, mass
    except Exception as e:
        logging.warning(f"Failed to parse SMILES '{smiles}': {e}")
        return None, None


_FORMULA_TOKEN = re.compile(r"([A-Z][a-z]?)(\d*)|([(\[{])|([)\]}])(\d*)")
# A charge at the end of a formula. Set apart by a space, a caret or brackets,
# or after "]", the number can come before the sign: "SO4 2-", "SO4(2-)",
# "[Fe(CN)6]4-". Otherwise only a number after the sign belongs to the charge,
# as RDKit writes it ("C7H5NO5-2"): the 3 of "C5H9O3-" counts oxygens.
_FORMULA_CHARGE = re.compile(
    r"(?:[\s^]+|(?<=\]))(?:\d*[+-]|[+-]\d*)$|\((?:\d*[+-]|[+-]\d*)\)$|[+-]\d*$"
)
# "(C6H12N2O)1-7", a polymer: the "-7" is no charge. In "Fe(CN)6-4" it is one,
# since a range goes up.
_REPEAT_RANGE = re.compile(r"[)\]}](\d+)-(\d+)$")
# "Fe2+" is the ion of one iron atom. Of a nonmetal, "N2+" is a charged molecule.
_METAL_ION = re.compile(
    r"(?!(?:H|D|T|He|B|C|N|O|F|Ne|Si|P|S|Cl|Ar|As|Se|Br|Kr|Te|I|Xe)\d)([A-Z][a-z]?)\d\+$"
)
_ELEMENTS = frozenset(
    Chem.GetPeriodicTable().GetElementSymbol(z) for z in range(1, 119)
) | {"D", "T"} if RDKIT_AVAILABLE else frozenset()


def formula_element_counts(formula: Optional[str]) -> Optional[Dict[str, int]]:
    """Count the atoms of each element in a molecular formula.

    Sources write formulas differently --- ChEBI's ``C17H21NO.HCl``, CompTox's
    ``C17H22ClNO``, ``C2H3NaO2.3H2O`` for a hydrate --- so two formulas are
    compared by their element counts, not their text. Parts separated by a dot
    (``.`` or ``·``) are summed, each multiplied by a leading count; brackets
    are multiplied out; a charge at the end of a part (``-``, ``+2``, `` 2-``)
    is dropped; deuterium and tritium count as hydrogen.

    Args:
        formula: The formula, or None.

    Returns:
        Element symbol to atom count, or None when the formula is missing or
        is not a plain formula (``(C2H4O)n``, or ChEBI's ``C4H6O4R2`` for a
        group with two attachment points).

    Note:
        A charge written straight after an atom count cannot be told from it:
        ``SO42-`` has 42 oxygens. ``SO4 2-``, ``SO4-2`` and ``SO4(2-)`` are
        clear.

    Examples:
        >>> formula_element_counts("C17H21NO·HCl") == formula_element_counts("C17H22ClNO")
        True
        >>> formula_element_counts("C2H3NaO2.3H2O")
        {'C': 2, 'H': 9, 'Na': 1, 'O': 5}
        >>> formula_element_counts("Al2(SO4)3")
        {'Al': 2, 'O': 12, 'S': 3}
        >>> formula_element_counts("SO4 2-"), formula_element_counts("Fe2+")
        ({'O': 4, 'S': 1}, {'Fe': 1})
        >>> formula_element_counts("C7H5NO5-2") == formula_element_counts("C7H5NO5")
        True
        >>> formula_element_counts("C5H9O3-")
        {'C': 5, 'H': 9, 'O': 3}
        >>> formula_element_counts("(C2H4O)n") is None, formula_element_counts("C4H6O4R2") is None
        (True, True)
    """
    if is_missing(formula):
        return None
    counts: Counter = Counter()
    for part in re.split(r"[.·•∙⋅]", str(formula).replace("−", "-")):
        part = part.strip()
        repeats = _REPEAT_RANGE.search(part)
        if repeats and int(repeats.group(1)) < int(repeats.group(2)):
            return None
        multiplier_text = re.match(r"\d*", part).group()
        body = part[len(multiplier_text):].strip()
        ion = _METAL_ION.match(body)
        body = ion.group(1) if ion else _FORMULA_CHARGE.sub("", body)
        part_counts = _count_bracketed(body.replace(" ", ""))
        if not part_counts:
            return None
        multiplier = int(multiplier_text) if multiplier_text else 1
        for symbol, count in part_counts.items():
            counts["H" if symbol in ("D", "T") else symbol] += count * multiplier
    return dict(sorted(counts.items()))


def _count_bracketed(body: str) -> Optional[Dict[str, int]]:
    """Count the atoms of one formula without dots or charge.

    Args:
        body: The formula, such as ``"Al2(SO4)3"``.

    Returns:
        Element symbol to atom count, or None when anything in it is not an
        element, a number or a matching bracket.
    """
    # One Counter per bracket that is open, the whole formula at the bottom.
    levels: List[Counter] = [Counter()]
    opened: List[str] = []
    position = 0
    while position < len(body):
        token = _FORMULA_TOKEN.match(body, position)
        if token is None:
            return None
        position = token.end()
        symbol, count, opening, closing, repeat = token.groups()
        if symbol:
            if _ELEMENTS and symbol not in _ELEMENTS:
                return None
            levels[-1][symbol] += int(count) if count else 1
        elif opening:
            opened.append(opening)
            levels.append(Counter())
        else:
            if not opened or opened.pop() + closing not in ("()", "[]", "{}"):
                return None
            for inner, number in levels.pop().items():
                levels[-1][inner] += number * (int(repeat) if repeat else 1)
    return dict(levels[0]) if not opened else None


def structure_formula(smiles: Optional[str]) -> Optional[str]:
    """The molecular formula of a structure, as RDKit computes it.

    Args:
        smiles: The SMILES, or None.

    Returns:
        The Hill-order formula, every fragment merged into one, or None when
        the SMILES is missing or does not parse.

    Examples:
        >>> structure_formula("CNCC[C@@H](Oc1ccccc1C)c1ccccc1.Cl")
        'C17H22ClNO'
    """
    mol = _mol_from_smiles_quietly(smiles)
    if mol is None:
        return None
    return rdMolDescriptors.CalcMolFormula(mol)


def identity_consistent(
    smiles: Optional[str],
    inchikey: Optional[str] = None,
    formula: Optional[str] = None,
) -> Optional[bool]:
    """Check a structure against the InChIKey and formula stated for it.

    A source states a structure, an InChIKey and a formula, and nothing makes
    them agree: a result can be assembled whose key belongs to another
    compound than its SMILES. This compares the key and formula RDKit derives
    from the structure with the stated ones. The keys must have the same
    skeleton (first block) and protonation flag (last letter), and the same
    stereochemistry and isotopes (second block) when the stated key has any.
    A structure that lost a configuration its key has, or has the opposite
    one, is not the compound the key names: 0.6% of CompTox's records are
    such pairs. A stated key without stereo is not held against a structure
    that has some, since it does not contradict it. The formula
    must have the same element counts (see
    [`formula_element_counts`][provesid.tools.formula_element_counts]).

    Args:
        smiles: The structure, or None.
        inchikey: The InChIKey stated for it, or None.
        formula: The formula stated for it, or None.

    Returns:
        True when every stated value that can be compared agrees with the
        structure, False when one does not, and None when there is no
        structure or nothing stated to compare it with.

    Examples:
        >>> identity_consistent("CCO", "LFQSCWFLJHTTHZ-UHFFFAOYSA-N", "C2H6O")
        True
        >>> identity_consistent("CCO", formula="C3H8O")
        False
        >>> identity_consistent("C/C=C/C", "IAQRGUVFOMOMEM-UHFFFAOYSA-N")   # no stereo stated
        True
        >>> identity_consistent("CC=CC", "IAQRGUVFOMOMEM-ONEGZZNKSA-N")     # the key says trans
        False
        >>> identity_consistent(None, "LFQSCWFLJHTTHZ-UHFFFAOYSA-N") is None
        True
    """
    mol = _mol_from_smiles_quietly(smiles)
    if mol is None:
        return None

    verdicts: List[bool] = []
    if not is_missing(inchikey):
        verdicts.append(_keys_agree(_inchikey_of(mol), inchikey))
    stated_counts = formula_element_counts(formula)
    structure_counts = formula_element_counts(structure_formula(smiles))
    if stated_counts is not None and structure_counts is not None:
        verdicts.append(stated_counts == structure_counts)
    return all(verdicts) if verdicts else None
