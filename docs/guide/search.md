# Resolving identifiers with `Search`

`Search` takes a column of identifiers of one kind — CAS numbers, names,
SMILES, InChIs, InChIKeys, DTXSIDs or formulas — asks every installed offline
database about each, and returns one table: the structure the databases agree
on, every identifier they hold for it, where each came from, and how confident
the answer is. The [Search tutorial](../examples/search/search_tutorial.ipynb)
works through a real dataset with it.

```python
from provesid import Search

with Search("cas") as s:
    df = s.search(["50-78-2", "39400-72-1", "1912-24-9"])

df[["query", "name", "InChIKey", "source", "n_source_support", "confidence"]]
```

```text
        query                  name                     InChIKey   source  n_source_support  confidence
0     50-78-2  acetylsalicylic acid  BSYNRYMUTXBXSQ-UHFFFAOYSA-N    ChEBI                 3       0.880
1  39400-72-1              Atrazine  MXWJVTOOROXGIU-UHFFFAOYSA-N  CompTox                 1       0.765
2   1912-24-9              atrazine  MXWJVTOOROXGIU-UHFFFAOYSA-N    ChEBI                 3       0.900
```

The second query is a retired CAS number for atrazine. Only CompTox still
lists it, so the answer is right but carries one database's support, and its
confidence says so.

`search()` also takes a DataFrame, or a `.csv` or `.parquet` path, with
`column=` naming the identifiers. `enrich(df, column)` adds the result columns
to your own table instead, resolving each distinct value once — the cheap way
to attach identifiers to a measurement table where one compound fills many
rows. The full argument list is on the [API page](../api/search.md).

## Sources

By default `Search` queries four databases: **PubChem** (`PubChemID`),
**CompTox** (`CompToxID`), **ChEBI** (`ChebiSDF`) and **ChEMBL** (`CheMBL`).
It uses the ones that are installed, and logs once which are not; see
[Installing the offline databases](datasets.md).

**ZeroPM is left out** unless `sources` names it. It aggregates regulatory
inventories rather than curating compounds, so its name→structure rows are
noisier than the others, and as a full vote in the corroboration count they
used to push wrong structures up the ranking. It is also the one source that
retrieves misspelled names, which is why the `"recall"` preset turns it on.

`sources` chooses the databases: a list of keys, one key, or `"all"`.
A database left out is never opened.

```python
Search("cas", sources="all")                      # the four, plus ZeroPM
Search("cas", sources=["pubchem", "comptox"])     # these two and no others
```

What each source can be asked, and by which identifier, is one table,
`provesid.sources.LOOKUPS`. A gap in it is a source with no index for that
identifier, which `Search` reaches through one it does have — ChEMBL through
the InChIKeys the other sources found for a CAS number, for instance. A
record found that way is an echo of the answer that found it, not a second
opinion: it fills fields the others left empty, and is shown in
`source_details`, but it does not vote and does not count in
`n_source_support`.

A DTXSID is CompTox's own identifier, so for a DTXSID query the other
sources are asked for the CAS number CompTox gives the substance. Each that
holds it answers from its own record and votes, as for a CAS query; one that
does not is reached through the InChIKeys found, as an echo. A one-against-one
split goes to the CompTox record the DTXSID names, with `conflict` set.

## Presets

The arguments that decide what counts as a match and what is returned have
three named settings, `Search.PRESETS`:

| preset | what changes from `balanced` | for |
|---|---|---|
| `"balanced"` | nothing: the constructor's defaults | general use |
| `"strict"` | `min_source_support=2`, `on_conflict="refuse"` | tables where a wrong structure costs more than a missing one |
| `"recall"` | `fuzzy`, `inchikey_skeleton`, `sources="all"`, `n_hits="all"` | finding candidates to review by hand |

```python
Search.PRESETS["strict"]                          # a plain dict: inspect it
Search("name", preset="strict").search("atrazine")
Search("name", preset="recall", n_hits=3)         # explicit arguments win
df.attrs["preset"], df.attrs["settings"]          # what produced this frame
```

An argument passed explicitly overrides the preset, even when it equals the
`balanced` value: `preset="recall", sources=["chebi", "comptox", "pubchem",
"chembl"]` leaves ZeroPM out.

## Online fallback

`Search` opens no socket by default. With `online_fallback=True`, a query that
no offline source answered, and only such a query, is asked of PubChem
PUG-REST and the NCI/CADD resolver (CACTUS):

```python
df = Search("cas", online_fallback=True).search(["50-78-2", "1912-24-9"])
df["source"]                  # "PubChem (online)" / "CACTUS" on rows the network supplied
df.attrs["online_fallbacks"]  # how many queries went online
df.attrs["online_resolved"]   # how many of those came back with an answer
```

Each service counts as one vote in `n_source_support`, the same as a database.
A service that fails is logged and left out, and formula queries are never
sent. How the requests are paced and retried is described in
[Network behaviour](network.md).

## What each row says

| Column | Description |
|---|---|
| `query` | the input value |
| `CASRN` | the compound's CAS Registry Number, the current one where the sources say which; a search by a retired number reports the current one, and `query` keeps the number searched |
| `name`, `IUPAC_name` | preferred common name, IUPAC name |
| `molecular_formula`, `molecular_mass` | formula and molecular weight |
| `SMILES` | SMILES as the source gave it |
| `canonical_smiles`, `kekulized_smiles` | RDKit's canonical and Kekulé forms |
| `InChI`, `InChIKey` | InChI and full InChIKey |
| `DTXSID` | CompTox substance identifier |
| `Synonyms` | semicolon-separated synonyms |
| `parent_smiles`, `parent_inchikey` | the neutral compound a salt or solvate is made from, when it differs from the row's structure (`strip_salts=True`); see [Parents](#parents) |
| `parent_status` | `unchanged`, `found`, `ambiguous`, `metal` or `inorganic` (`strip_salts=True`) |
| `parent_fragments` | the compounds an `ambiguous` parent could be |
| `foundby` | how the match was found |
| `source` | the source that provided the primary SMILES |
| `source_details` | per-source record of what each database returned |
| `confidence` | overall confidence in [0, 1], see below |
| `match_method` | the matching method used |
| `match_score` | cross-source consensus score in [0, 1] |
| `consensus_source` | the source the consensus chose |
| `source_match_scores` | per-source agreement scores |
| `hit_rank` | rank among the hits for this query (0 = best) |
| `n_source_support` | independent databases carrying this structure, stereochemistry aside; see `stereo_agreement` |
| `parent_support` | independent databases with any form of the same parent: this salt, another one, a hydrate or the free acid; see [Parents](#parents) |
| `opsin_smiles` | OPSIN's parse of a name query (`use_opsin=True`) |
| `structure_status` | `valid`, `repaired:molfile` / `repaired:inchi` / `repaired:nh_repair`, `invalid` or `none`; see [Structure quality](#structure-quality) |
| `identity_consistent` | whether the InChIKey and formula the sources state belong to the structure |
| `source_inchikey`, `source_formula` | the InChIKey and formula as the sources state them |
| `stereo_agreement` | whether those databases give the same stereochemistry: `agree`, `incomplete`, `contradictory`, or None with fewer than two to compare; see [Stereochemistry](#stereochemistry) |
| `stereo_alternatives` | the other forms, as InChIKey → sources, when they do not agree |
| `n_clusters` | how many distinct compounds the sources returned for the query |
| `conflict` | independent sources disagree on the compound, or contradict each other's stereochemistry; see [Conflicts](#conflicts) |
| `runner_up_inchikey`, `runner_up_sources`, `runner_up_confidence` | the compound this row competed with |

With `n_hits` above 1 (or `"all"`) a query can have several rows, one per
candidate structure, ranked by `hit_rank`. The frame's `attrs` record the
preset and settings it was made with, the sources that were and were not
available, the dataset files they read (`dataset_versions`: path, size,
modification time and release of each, ChEBI's index format, and the provesid
version), and the online-fallback counts, so a saved result says how it was
produced.

An empty query (`None`, `NaN` or a blank string) is not searched. It keeps its
row, with `None` as its `query`.

## Structure quality

A row is only as useful as its structure, and three things can be wrong with
one that look fine at a glance. `Search` repairs what it can and says what it
could not.

**A source's SMILES does not parse, or is not the compound it names.** 6% of
ChEBI's exported SMILES drop the hydrogen of an aromatic ring nitrogen
(valsartan's tetrazole reads `c2nnnn2`), and RDKit cannot read them; another
10% parse but lost a double bond's configuration, or, like guanine's
`Nc1nc(=O)c2ncnc2n1`, two hydrogens. Each candidate's structure is rebuilt
from the source's own molfile, its InChI, or by putting the ring N–H back,
and the rebuild is kept only when its InChIKey is the one the source states.
`structure_status` says which: `repaired:molfile` for valsartan. A SMILES that
cannot be rebuilt is dropped rather than passed on, so another source's
structure can take its place; when none can, the row is `invalid`, has no
SMILES, scores lower, and is logged at WARNING.

**The identifiers belong to different molecules.** When the row has a
structure, `InChIKey`, `InChI`, `molecular_formula` and `molecular_mass` are
computed from it, so they always describe the `SMILES` of the row. What the
sources stated is kept in `source_inchikey` and `source_formula`, and
`identity_consistent` is False — and a WARNING logged — when they do not match
the structure in skeleton, charge, stereochemistry, isotopes or element counts.
A stated key without stereochemistry is not held against a structure that has
some. About 0.8% of CompTox's records have a SMILES that is not the compound
their InChIKey names, mostly because its stereochemistry is different or
missing; an InChIKey query takes its structure from another source when one
has the right one.

**No structure at all.** CompTox lists some substances (eprinomectin,
gentamicin, neomycin) as mixtures with a DTXSID and no structure. Such a record
joins the structured cluster of the same substance when exactly one shares its
DTXSID, name or CAS number, adding its DTXSID and its support. A row that ends
up with no structure (`structure_status` `none` or `invalid`) has its
confidence multiplied by 0.8, so a structured answer wins a tie.

## Structure queries

A SMILES, InChI or InChIKey query asks every source for the InChIKey, so it
does not matter how the SMILES is written, and the result is the exact form
asked for: (*S*)-mandelic acid gives `17199-29-0`, the flat SMILES the
racemate's `90-64-2`. A SMILES that has no InChIKey, because RDKit cannot read
it or because it has an attachment point, is compared as text.

One InChIKey can stand for more than one ChEBI entry, and two rules choose:

- **Zwitterions.** The standard InChI does not tell a zwitterion from the
  neutral molecule. The neutral entry is used, which is where ChEBI puts the
  CAS number, unless the SMILES of the query is itself charged.
- **Polymers.** ChEBI gives a polymer the InChIKey of its repeating unit:
  poly(vinyl alcohol) has ethanol's. The molecule is used. When ChEBI has only
  the polymer and another source has the molecule, ChEBI's entry is left out,
  and counts as not found in `source_details`, unless the two share a CAS
  number or a preferred name.

[`ChebiSDF.get_ids_by_inchikey`][provesid.chebi_sdf.ChebiSDF.get_ids_by_inchikey]
lists every entry with a key.

## Stereochemistry

The databases behind one row agree on the connectivity. They need not agree on
the stereochemistry: for 9.7% of ChEBI-registered CAS numbers they do not.
`stereo_agreement` says so:

| Value | Meaning |
|---|---|
| `agree` | the same stereochemistry and isotopes everywhere |
| `incomplete` | the forms differ, but one only leaves out what the other states |
| `contradictory` | two sources state different things, such as opposite enantiomers |

```python
df = Search("cas").search(["17199-29-0", "90-64-2"])
df[["name", "InChIKey", "stereo_agreement", "stereo_alternatives"]]
```

The row holds one form, and `stereo_alternatives` the others with their
sources. Check it before using a structure for anything that depends on
stereochemistry. `contradictory` sets [`conflict`](#conflicts); `incomplete`
does not. Neither lowers the confidence by itself.

Which form a query by CAS number, name or DTXSID returns:

1. **The one most databases give.** A racemate's number must not turn into one
   enantiomer because ChEBI holds that enantiomer: `119738-06-6` is
   quizalofop-tefuryl, with ChEBI's quizalofop-P-tefuryl in
   `stereo_alternatives`. When several forms are given equally often, it is the
   first source's: ChEBI, then CompTox, then PubChem.
2. **With the geometry of its double bonds, if a database knows it.** Acid
   Orange 7 (`633-96-5`) keeps ChEBI's (*E*) azo group, although CompTox and
   PubChem draw it without geometry. When databases state different
   geometries, the most common form stays.

The name and identifiers come from the databases that hold the returned form,
and from the others only where those have none. When ChEBI lists a CAS number
under several entries, the same rules choose among them: the racemate for
`90-64-2`, *trans*-resveratrol for `501-36-0`.

The cost of the first rule is that some single-enantiomer compounds lose detail
that one database has. A SMILES, InChI or InChIKey query always returns the
form it asks for.

## Parents

With `strip_salts=True`, the row also names the compound its salt or solvate is
made from. The row's own structure stays as it is.

```python
s = Search("cas", strip_salts=True)
s.search(["113-52-0", "2272-11-9"])[["name", "parent_status", "parent_smiles", "parent_fragments"]]
```

| `parent_status` | Meaning |
|---|---|
| `unchanged` | the structure is a neutral organic compound already |
| `found` | counter-ions, solvents or a charge were removed; see `parent_smiles` |
| `ambiguous` | several organic compounds are left, listed in `parent_fragments`: ethanolamine oleate (`2272-11-9`) is as much ethanolamine as oleic acid |
| `metal` | a transition-metal compound, which is not taken apart |
| `inorganic` | nothing organic in it |

Salts and solvents are recognised by ChEMBL's structure pipeline and its list
of about 160, so the parent of a pamoate or picrate is the drug, not the larger
acid. `salt_smarts=` adds patterns to that list; each must match a whole
fragment. The parent is redrawn, neutral and in ChEMBL's preferred tautomer. Two
limits come from the list: ethanolamines are on it and some fatty acids are
not, so triethanolamine isostearate gives isostearic acid.
[`parent_structure`](../api/parents.md) does the same for one SMILES.

`parent_support` is filled with or without `strip_salts`. When two databases
hold a sodium salt under a CAS number and a third its free acid,
`n_source_support` is 2 and `parent_support` 3. It does not enter the
confidence, and `min_source_support=` counts `n_source_support`.

## Conflicts

When independent databases return different compounds for one query, the
answer is a judgement, and the row says so:

```python
df = Search("cas", n_hits=1).search("118443-89-3")   # cefquinome sulfate
df[["name", "source", "conflict", "n_clusters", "runner_up_sources", "confidence"]]
```

```text
                 name   source  conflict  n_clusters runner_up_sources  confidence
0  Cefquinome sulfate  CompTox      True           2       [PubChemID]      0.3825
```

CompTox's record for this CAS number is a 1,2,4-thiadiazole; PubChem's is
cefquinome. A *conflict* is a different compound as the best answer of an
independent database — not a salt, solvate, charge state, stereoisomer or
tautomer of this one (they compare by the InChIKey skeleton of their
[parent](#parents)), not the ring form of a sugar beside its open chain, not
a lower-ranked alternative, and not a fuzzy or formula match, whose
results are alternatives by design. The confidence of a contested row is
multiplied by its share of the independent databases behind it and every
answer that disputes it: a one-against-one split halves it, two against one
keeps two thirds, and three databases with three answers leave a third each.

`contradictory` [stereochemistry](#stereochemistry) is a conflict too: the
databases agree on the compound, not on which stereoisomer or isotopic form
the number or name means. The confidence is not multiplied then, and the rival
forms are in `stereo_alternatives`, not in `runner_up_*`. To tell the two kinds
apart, look at `stereo_agreement`. Two exceptions: a SMILES, InChI or InChIKey
query says which form it means, so a row with that form is no conflict; and a
fuzzy match to the other enantiomer disputes nothing.

`on_conflict="refuse"`, part of the `"strict"` preset, returns a no-match row
with `conflict=True` instead of choosing. That costs answers the majority gets
right — tirapazamine's CAS number, where ChEBI and PubChem agree and CompTox
has the wrong formula — in exchange for never returning a disputed compound.
When only the stereochemistry is disputed, a form that at least two databases
give is returned, with `conflict=True`: valsartan (`137862-53-4`) is, and
paclobutrazol (`76738-62-0`), with one enantiomer in CompTox and the other in
PubChem, is not. Of 10,128 USEtox CAS numbers, 62 are contradictory and 29 of
these are refused.

## Validating hits against your own data

Most measurement tables already carry a molecular weight, a formula or a
structure, and checking each hit against it is the cheapest way to catch a
confident wrong answer. `validate=` names those columns; a hit that fails is
passed over for the next-ranked compound, and the checks each returned hit
passed are in `validated_by`:

```python
table = pd.DataFrame({"CAS": ["27314-97-2"], "MW": [178.15]})
s = Search("cas", validate={"mw": "MW", "mw_tolerance": 0.5})
s.search(table, column="CAS")[["name", "molecular_formula", "validated_by"]]
```

```text
           name molecular_formula validated_by
0  tirapazamine          C7H6N4O2           mw
```

The keys are `"mw"` (a molecular weight), `"smiles"` (a structure, compared
by weight; an identical one is also reported as `"smiles"`), `"formula"`
(element counts must match) and `"name"` (reported, never required). An empty
reference cell skips its check. This is
[`resolve_cascade`](../api/search.md)'s `accept=` check run inside a single
search, so it also works where `Search` is called directly.

## Confidence

Confidence combines four signals: how strong the match method is, how well the
candidate matches the query itself, how well the databases that answered agree
with each other, and how many of them carried the structure at all:

$$
\text{confidence} = \text{base}
\times (w_q \times \text{query\_score} + (1 - w_q))
\times (0.5 + 0.5 \times \text{consensus\_score})
\times \text{support}(n)
$$

| Match method | Base |
|---|---|
| Exact InChIKey | 1.00 |
| OPSIN parse of a name | 0.97 |
| Exact canonical SMILES | 0.95 |
| InChI | 0.95 |
| Exact CAS | 0.90 |
| DTXSID | 0.90 |
| Exact name | 0.80 |
| InChIKey skeleton | 0.75 |
| Fuzzy name | rapidfuzz ratio × 0.80 |
| Formula | 0.30 |

For exact-identifier methods `query_score` is 1.0, which collapses the second
term. `w_q` is the `query_weight` argument (default 0.5).

`support(n)` scales the score by the number of *independent* databases carrying
the structure, `n_source_support`:

| Databases agreeing | Factor |
|---|---|
| 0 (an OPSIN-only parse) | 1.00 |
| 1 | 0.85 |
| 2 | 0.95 |
| 3 or more | 1.00 |

This term is what keeps provenance from beating evidence. `consensus_score`
measures how well the sources that answered agree — but a lone source agrees
with itself perfectly, so without `support(n)` a single database hit (0.90)
would outrank a structure that three databases all carry (0.8777).

Use `min_source_support=` (on the constructor or per call) to require
corroboration outright: `Search("cas", min_source_support=2)` returns only
structures that at least two databases agree on, which is half of the
`"strict"` preset.

Two further factors apply after this one: a contested answer is multiplied by
its share of the independent databases (see [Conflicts](#conflicts)), and an
answer without a structure by 0.8.

Because corroboration drives confidence, a run with a database missing scores
lower than a full run on the same input. Scores are comparable only between
runs on the same set of sources, which `df.attrs["sources_available"]`
records; `Search(datasets="required")` refuses to run on fewer.

## Closing

`Search` is a context manager. It closes the database clients it constructed,
and leaves alone any you passed to its constructor — those are yours, and you
may still be using them:

```python
from provesid import Search, PubChemID

db = PubChemID()
with Search("cas", pubchem=db) as s:
    df = s.search("50-00-0")
db.get_by_cas("64-17-5")        # still open
```

Passing one client does not stop `Search` from building the others: here
ChEBI, CompTox and ChEMBL are opened as usual on the first search, and
closed at the end of the `with` block. To query only the client you pass,
add `sources="pubchem"`.
