"""The parent of a salt, solvate or mixture, and whether two structures share it.

A registry often holds one substance as a salt, a hydrate or the free acid.
[`parent_structure`][provesid.parents.parent_structure] finds the compound
those have in common, with ChEMBL's structure pipeline and its list of about
160 salts and solvents, and says so when there is no single one: which half of
ethanolamine oleate is "the" compound cannot be told from its structure.
[`parent_keys`][provesid.parents.parent_keys] is what
[`Search`][provesid.search.Search] compares two answers on.

A parent is redrawn (neutral, in ChEMBL's preferred tautomer). It is for
comparison and for the ``parent_*`` columns, never a replacement for the
structure a source gave.

Examples:
    >>> parent_structure("CN(C)CCCN1c2ccccc2CCc2ccccc21.Cl").smiles
    'CN(C)CCCN1c2ccccc2CCc2ccccc21'
    >>> parent_structure("CCCCCCCCC=CCCCCCCCC(=O)O.NCCO").status
    'ambiguous'
"""

from __future__ import annotations

import logging
from typing import Any, FrozenSet, List, NamedTuple, Optional, Sequence, Tuple

from .tools import is_missing

try:
    from chembl_structure_pipeline import standardizer as _chembl
    from rdkit import Chem, rdBase
    from rdkit.Chem.MolStandardize import rdMolStandardize

    RDKIT_AVAILABLE = True
except ImportError:  # pragma: no cover
    _chembl = Chem = rdBase = rdMolStandardize = None  # type: ignore[assignment]
    RDKIT_AVAILABLE = False

log = logging.getLogger(__name__)

PARENT_STATUSES = ("unchanged", "found", "ambiguous", "metal", "inorganic")
"""What [`parent_structure`][provesid.parents.parent_structure] can find.

``unchanged``
    The structure is its own parent: one neutral organic compound.
``found``
    Counter-ions, solvents or a charge were removed, and one organic compound
    is left.
``ambiguous``
    Several organic compounds are left, and nothing says which is meant.
``metal``
    A compound of a metal other than a simple counter-ion (or a large borane),
    which ChEMBL's rules do not take apart. It has no parent.
``inorganic``
    No organic compound in it. It has no parent.
"""

# Compounds of carbon that count as inorganic counter-ions, as canonical SMILES
# of the neutral form: carbonate, CO2, CO, cyanide, thiocyanate, cyanate.
_INORGANIC_CARBON = frozenset(
    ["O=C(O)O", "O=C=O", "[C-]#[O+]", "C#N", "N#CS", "N=C=S", "N#CO", "N=C=O"]
)


class Parent(NamedTuple):
    """The answer of [`parent_structure`][provesid.parents.parent_structure].

    Attributes:
        status: One of
            [`PARENT_STATUSES`][provesid.parents.PARENT_STATUSES], or None
            when the structure is missing or cannot be read.
        smiles: The parent as canonical SMILES, or None when there is none, or
            no single one.
        fragments: The organic compounds that could be the parent: one when
            it was found, several when it is ambiguous.
    """

    status: Optional[str]
    smiles: Optional[str]
    fragments: Tuple[str, ...]


def compile_salt_patterns(patterns: Optional[Sequence[str]]) -> List[Any]:
    """Parse the SMARTS of extra salts.

    Args:
        patterns: SMARTS strings, or None.

    Returns:
        The query molecules, in order.

    Raises:
        ValueError: If a pattern is not valid SMARTS.

    Examples:
        >>> len(compile_salt_patterns(["CC(=O)O", "[Cl,Br]"]))
        2
        >>> compile_salt_patterns(["CC(=O"])
        Traceback (most recent call last):
            ...
        ValueError: Not a valid SMARTS pattern for a salt: 'CC(=O'
    """
    compiled = []
    for pattern in patterns or ():
        with rdBase.BlockLogs():
            query = Chem.MolFromSmarts(pattern)
        if query is None:
            raise ValueError(f"Not a valid SMARTS pattern for a salt: {pattern!r}")
        compiled.append(query)
    return compiled


def parent_structure(
    smiles: Optional[str], extra_smarts: Optional[Sequence[str]] = None
) -> Parent:
    """Find the parent compound of a salt, solvate or mixture.

    The structure is standardised and its salts and solvents are removed with
    ``chembl-structure-pipeline``. When that leaves one organic compound, it is
    the parent, even beside a metal ion or halide: the pipeline returns sodium
    oleate whole, because oleic acid is itself on its salt list. When it leaves
    several, the parent is ambiguous.

    Two things differ from ChEMBL's own parents: isotopes are kept, and so is
    the stereochemistry of tartaric acid.

    Args:
        smiles: The structure.
        extra_smarts: SMARTS of further fragments to remove, in addition to
            ChEMBL's list. A pattern removes a fragment that it matches as a
            whole, drawn as given or neutral. Patterns that would remove
            everything are ignored.

    Returns:
        The [`Parent`][provesid.parents.Parent].

    Raises:
        ValueError: If a pattern in ``extra_smarts`` is not valid SMARTS.

    Examples:
        >>> parent_structure("CCCCCCCCC=CCCCCCCCC(=O)[O-].[Na+]")
        Parent(status='found', smiles='CCCCCCCCC=CCCCCCCCC(=O)O', fragments=('CCCCCCCCC=CCCCCCCCC(=O)O',))
        >>> parent_structure("C1COCCN1.CCCCCCCCCCCCCCCCCC(=O)O").smiles    # morpholine stearate
        'C1COCCN1'
        >>> parent_structure("[Cu+2].O=C([O-])C=CC(=O)[O-]").status
        'metal'
        >>> parent_structure("[Na+].[Cl-]").status
        'inorganic'
    """
    extra = compile_salt_patterns(extra_smarts)
    nothing = Parent(None, None, ())
    if is_missing(smiles) or not RDKIT_AVAILABLE:
        return nothing

    with rdBase.BlockLogs():
        mol = Chem.MolFromSmiles(str(smiles))
        if mol is None or mol.GetNumAtoms() == 0:
            return nothing
        try:
            whole = _standardize(_without(mol, extra))
            left, is_metal = _chembl.get_fragment_parent_mol(
                whole, check_exclusion=True, neutralize=True
            )
            if is_metal:
                return Parent("metal", None, ())
            # When only inorganic ions are left, the organic part was on the
            # salt list: the parent of an acetate is acetic acid.
            organic = _organic_fragments(left) or _organic_fragments(whole)
            if not organic:
                return Parent("inorganic", None, ())
            if len(organic) > 1:
                return Parent("ambiguous", None, tuple(organic))
            if _same_compound(organic[0], mol):
                own = Chem.MolToSmiles(mol)
                return Parent("unchanged", own, (own,))
            return Parent("found", organic[0], tuple(organic))
        except Exception as exc:
            log.warning("No parent could be determined for %r: %s", smiles, exc)
            return nothing


def strip_salts(
    smiles: Optional[str], extra_smarts: Optional[Sequence[str]] = None
) -> Optional[str]:
    """The parent of a salt or solvate as SMILES, or None without a single one.

    Short for ``parent_structure(...).smiles``. Use
    [`parent_structure`][provesid.parents.parent_structure] to learn why there
    is none.

    Args:
        smiles: Input SMILES (may contain ``.``-separated fragments).
        extra_smarts: SMARTS of further fragments to remove, in addition to
            the default salts and solvents.

    Returns:
        Canonical SMILES of the neutral parent. None when the input is missing
        or invalid, when several organic compounds could be the parent, and
        for inorganic and most metal compounds.

    Raises:
        ValueError: If a pattern in ``extra_smarts`` is not valid SMARTS.

    Examples:
        >>> strip_salts("CC(=O)[O-].[Na+]")
        'CC(=O)O'
        >>> strip_salts("CCCCCCCCC=CCCCCCCCC(=O)O.NCCO") is None    # ethanolamine oleate
        True
        >>> strip_salts("CCN1CCCC1.OC(=O)C1CCC1", extra_smarts=["OC(=O)C1CCC1"])
        'CCN1CCCC1'
    """
    return parent_structure(smiles, extra_smarts).smiles


def parent_keys(smiles: Optional[str]) -> FrozenSet[str]:
    """The compounds a structure is a form of, to compare two structures on.

    One InChIKey skeleton for each compound that could be the parent. A salt,
    solvate, charge state, stereoisomer or tautomer of one compound has the
    same key, and so have the ring and open-chain forms of a sugar. The
    standard InChI merges mobile ring hydrogens, but not keto/enol or
    azo/hydrazone forms, nor ring and chain: of 500 random CompTox CAS
    numbers, 6 of the 8 that looked contested were one compound drawn as two
    tautomers.

    A structure without a parent has a key for each of its parts except water
    and protons, so copper sulfate is not zinc sulfate, but is its own
    pentahydrate. A single atom is compared by element: one database draws a
    complex as Fe3+ and the anion, another as Fe and the acid.

    RDKit's tautomer canonicaliser is slow on large molecules, so call this
    only when there is something to compare.

    Args:
        smiles: The structure.

    Returns:
        The 14-character skeletons, and the symbols of single atoms; empty
        without a readable structure.

    Examples:
        >>> parent_keys("CC(=O)[O-].[Na+]") == parent_keys("CC(=O)O")
        True
        >>> ring, chain = "OCC1OC(O)C(O)C(O)C1O", "O=CC(O)C(O)C(O)C(O)CO"    # glucose
        >>> parent_keys(ring) == parent_keys(chain)
        True
        >>> parent_keys(chain) == parent_keys("O=C(CO)C(O)C(O)C(O)CO")       # fructose
        False
    """
    if is_missing(smiles) or not RDKIT_AVAILABLE:
        return frozenset()
    fragments = parent_structure(smiles).fragments
    if fragments:
        return frozenset(filter(None, map(_skeleton, fragments)))

    with rdBase.BlockLogs():
        mol = Chem.MolFromSmiles(str(smiles))
        if mol is None:
            return frozenset()
        parts = Chem.GetMolFrags(mol, asMols=True)
        atoms = {part.GetAtomWithIdx(0).GetSymbol() for part in parts if part.GetNumAtoms() == 1}
        larger = {_neutral_smiles(part) for part in parts if part.GetNumAtoms() > 1}
    # A lone oxygen is water or hydroxide.
    keys = (atoms - {"O", "H"}) | set(filter(None, map(_skeleton, larger)))
    return frozenset(keys or atoms)


def same_parent(left: FrozenSet[str], right: FrozenSet[str]) -> bool:
    """Whether two structures can be forms of one compound.

    True when the compounds one could be are among those the other could be:
    oleic acid and ethanolamine oleate do not contradict each other, while two
    amines that are both drawn as their oleates do.

    Args:
        left: The [`parent_keys`][provesid.parents.parent_keys] of one.
        right: Those of the other.

    Returns:
        True or False; False when either is empty.

    Examples:
        >>> salt = parent_keys("CCCCCCCCC=CCCCCCCCC(=O)O.NCCO")
        >>> same_parent(salt, parent_keys("CCCCCCCCC=CCCCCCCCC(=O)O"))
        True
        >>> same_parent(salt, parent_keys("CCO"))
        False
    """
    return bool(left and right) and (left <= right or right <= left)


# ── Helpers ──────────────────────────────────────────────────────────────────


def _standardize(mol: Any) -> Any:
    """ChEMBL's ``standardize_mol``, less its flattening of tartaric acid.

    The steps for molfile drawings are left out too, since the input is a
    molecule read from SMILES.
    """
    mol = _chembl.kekulize_mol(_chembl.update_mol_valences(mol))
    mol = _chembl.uncharge_mol(_chembl.normalize_mol(_chembl.remove_hs_from_mol(mol)))
    Chem.SanitizeMol(mol)
    return mol


def _neutral_smiles(mol: Any) -> str:
    """Canonical SMILES of the neutral form."""
    neutral = Chem.Mol(_chembl.uncharge_mol(mol))
    Chem.SanitizeMol(neutral)
    # Read back once, so that one compound always gives one string.
    written = Chem.MolToSmiles(neutral)
    reread = Chem.MolFromSmiles(written)
    return Chem.MolToSmiles(reread) if reread is not None else written


def _without(mol: Any, patterns: Sequence[Any]) -> Any:
    """The molecule without the fragments a pattern matches as a whole."""
    if not patterns:
        return mol

    def matched(fragment: Any) -> bool:
        return any(
            form.GetNumAtoms() == pattern.GetNumAtoms()
            and form.GetNumBonds() == pattern.GetNumBonds()
            and form.HasSubstructMatch(pattern)
            for form in (fragment, _chembl.uncharge_mol(fragment))
            for pattern in patterns
        )

    kept = [part for part in Chem.GetMolFrags(mol, asMols=True) if not matched(part)]
    if not kept:
        return mol
    whole = kept[0]
    for part in kept[1:]:
        whole = Chem.CombineMols(whole, part)
    Chem.SanitizeMol(whole)
    return whole


def _organic_fragments(mol: Any) -> List[str]:
    """The distinct organic compounds in a molecule, neutral, as SMILES."""
    found = []
    for part in Chem.GetMolFrags(mol, asMols=True):
        if any(atom.GetAtomicNum() == 6 for atom in part.GetAtoms()):
            smiles = _neutral_smiles(part)
            if smiles not in _INORGANIC_CARBON:
                found.append(smiles)
    return list(dict.fromkeys(found))


def _same_compound(smiles: str, mol: Any) -> bool:
    """Whether a SMILES has the InChIKey of a molecule (or its SMILES)."""
    other = Chem.MolFromSmiles(smiles)
    key = Chem.MolToInchiKey(mol)
    if key and other is not None:
        return Chem.MolToInchiKey(other) == key
    return smiles == Chem.MolToSmiles(mol)


def _open_sugar_rings(mol: Any) -> Any:
    """Redraw the ring form of a reducing sugar as its open chain.

    A ring is opened at a carbon that has both the ring oxygen and a hydroxyl
    group, in a five- or six-membered ring of otherwise saturated carbons that
    carry, themselves or on a neighbour outside the ring, at least two more
    oxygen or nitrogen atoms. The stereochemistry is not kept.
    """
    hemiacetal = Chem.MolFromSmarts("[OX2H1][CX4]@[OX2]")
    Chem.RemoveStereochemistry(mol)
    # At most one ring closes on each atom, which bounds the loop.
    for _ in range(mol.GetNumAtoms()):
        for hydroxyl, carbon, oxygen in mol.GetSubstructMatches(hemiacetal):
            if any(
                carbon in ring and oxygen in ring and _is_sugar_ring(mol, ring, carbon, oxygen)
                for ring in mol.GetRingInfo().AtomRings()
            ):
                break
        else:
            return mol
        opened = Chem.RWMol(mol)
        opened.RemoveBond(carbon, oxygen)
        opened.GetBondBetweenAtoms(hydroxyl, carbon).SetBondType(Chem.BondType.DOUBLE)
        Chem.SanitizeMol(opened)
        mol = Chem.MolFromSmiles(Chem.MolToSmiles(opened))
    return mol


def _is_sugar_ring(mol: Any, ring: Tuple[int, ...], carbon: int, oxygen: int) -> bool:
    """Whether a ring with a hemiacetal carbon is that of a sugar."""
    others = [mol.GetAtomWithIdx(i) for i in ring if i not in (carbon, oxygen)]
    if len(ring) not in (5, 6) or any(
        atom.GetAtomicNum() != 6 or atom.GetTotalDegree() != 4 for atom in others
    ):
        return False
    outside = [n for atom in others for n in atom.GetNeighbors() if n.GetIdx() not in ring]
    bearing = [n for n in outside if n.GetAtomicNum() in (7, 8)] + [
        far for n in outside if n.GetAtomicNum() == 6
        for far in n.GetNeighbors() if far.GetAtomicNum() in (7, 8)
    ]
    return len({atom.GetIdx() for atom in bearing}) >= 2


def _skeleton(smiles: str) -> Optional[str]:
    """InChIKey skeleton of one compound, whichever tautomer is drawn."""
    with rdBase.BlockLogs():
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return None
        try:
            mol = _open_sugar_rings(mol)
            # An open-chain sugar is left as it is: glucose and fructose are
            # tautomers of each other on paper, and different compounds.
            chain = Chem.MolFromSmarts(
                "[CX3;!R;!$(C(=O)[O,N])](=[OX1])[CX4;!R]([OX2,NX3])[CX4;!R][OX2,NX3]"
            )
            if not mol.HasSubstructMatch(chain):
                mol = rdMolStandardize.TautomerEnumerator().Canonicalize(mol)
            key = Chem.MolToInchiKey(mol)
        except Exception:
            key = Chem.MolToInchiKey(Chem.MolFromSmiles(smiles))
    return key[:14] if key else None
