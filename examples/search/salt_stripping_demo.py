"""Salt stripping demo.

``parent_structure`` finds the compound a salt or solvate is made from, and says
so when there is no single one. ``Search(..., strip_salts=True)`` reports it in
the ``parent_*`` columns beside the structure the databases give.

Run with::

    uv run python examples/search/salt_stripping_demo.py
"""

from provesid import Search, parent_structure

OLEIC_ACID = "CCCCCCCCC=CCCCCCCCC(=O)O"

# ── One structure ─────────────────────────────────────────────────────────────
examples = {
    "aspirin": "CC(=O)Oc1ccccc1C(=O)O",
    "sodium acetate": "CC(=O)[O-].[Na+]",
    "imipramine hydrochloride": "CN(C)CCCN1c2ccccc2CCc2ccccc21.Cl",
    "sodium oleate": "CCCCCCCCC=CCCCCCCCC(=O)[O-].[Na+]",
    "ethanolamine oleate": f"{OLEIC_ACID}.NCCO",        # which of the two is meant?
    "copper fumarate": "[Cu+2].O=C([O-])/C=C/C(=O)[O-]",
    "sodium chloride": "[Na+].[Cl-]",
}

print("=== parent_structure() ===")
for name, smiles in examples.items():
    parent = parent_structure(smiles)
    print(f"  {name:26}{parent.status:11}{', '.join(parent.fragments)}")

# A counter-ion ChEMBL's list lacks can be added as SMARTS.
smiles = "CCCCCCN(C)C.OC(=O)C1CCC1"
print("\n=== extra_smarts ===")
print(f"  default:   {parent_structure(smiles).status}")
print(f"  with acid: {parent_structure(smiles, ['OC(=O)C1CCC1']).smiles}")

# ── In a search ───────────────────────────────────────────────────────────────
print("\n=== Search with strip_salts=True ===")
with Search("cas", strip_salts=True, show_progress=False) as search:
    df = search.search(["50-78-2", "113-52-0", "142-47-2", "2272-11-9"])
print(
    df[["query", "name", "parent_status", "parent_smiles", "n_source_support", "parent_support"]]
    .to_string(index=False)
)
