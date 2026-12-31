# PROVESID Scientific Correctness & Code Health Audit (`opus_audit.md`)

**Date:** 2026-12-31
**Target:** `provesid` v0.9.0 (`HEAD` commit `c5c2f7b`)
**Revision:** 3, final. It takes in Neon's review of revision 2 (`neon_answers.md`). What changed is listed under "Changes in this revision".
**Status:** this is the working list and replaces `neon_audit.md`. Findings fixed since then carry a "Done" line.

**How it was checked.** The main claims of both reviewers were re-run against the installed databases (`~/.local/share/provesid`), the live services and about 95,000 real PubChem property statements. Each finding carries one label:

| Label | Meaning |
|---|---|
| **[run]** | Reproduced here by running the code |
| **[read]** | Confirmed by reading the code; not executed |
| **[Neon]** | Neon's claim, not rechecked here |

**Severity.** *Critical*: silently returns wrong or missing chemistry in ordinary use, shown on real data. *High*: the same but rarer, only in an opt-in feature, or needing an unusual input; or a documented feature that does not work. *Medium* / *Low*: limited, latent or cosmetic.

---

## Executive Summary

The two reviews now agree on the main findings. They differ on four details of the fixes, listed under "Where this differs from Neon's answers".

- **Looking up ethanol by InChIKey or SMILES returns poly(vinyl alcohol).** Ethylene glycol, acetaldehyde and 2-methoxyethanol also come back as polymers, with confidence 0.95 or more, in `strict` too. The same fault returns common amino acids as their zwitterion entry, without a CAS number when queried by SMILES (D-1).
- **`Search("smiles")` finds little that is not written exactly as stored.** 71-77% of random CompTox compounds queried by RDKit SMILES got no answer (S-1). The proposed fix was tested and works.
- **The property parser misreads real statements.** It takes citation years for temperatures (`None (EPA, 1998)` becomes 1998 °C), the reference density of water for the density, and mPa for MPa (P-11, P-1, P-2).
- **Sources disagree on stereochemistry for 9.7% of ChEBI-registered CAS numbers**, and the result does not say so (S-2).
- **`strip_salts` often returns the counter-ion.** `chembl-structure-pipeline`, already a dependency, gets nearly all the tested cases right (S-11).
- **The cache for online services has been removed** (2026-12-31). That closes C-1 to C-4 without fixing them one by one (Part IV).

### Critical findings

| ID | Problem | Measured extent |
|---|---|---|
| D-1 | A polymer replaces its small molecule in InChIKey and SMILES lookups | 66 InChIKeys, including common solvents; 455 more return a zwitterion entry |
| S-1 | SMILES queries compare text, not structures | 71-77% of random compounds unresolved |
| S-2 | Sources disagree on stereochemistry and nothing says so | 451 of 4,658 CAS numbers (9.7%); in 133 the returned form is outvoted |
| P-1 | `(water = 1): 0.79` is read as density 1.0 | 913 of 12,945 density statements (7.1%) |
| P-2 | `mPa` is read as `MPa` (10⁹ error) | 86 of 821 viscosity and 109 of 10,740 vapour pressure statements |
| P-11 | Citation year read as a temperature | 231 of 6,300 boiling point, 36 of 5,315 flash point and 54 of 1,000 autoignition statements |

C-1 (NumPy integers share a cache key) was also Critical. It went with the cache on 2026-12-31; in version 0.9.0 and earlier, pass `int(cid)`.

### Order of work

**Step 0: now, without code changes**
- Pass `int(cid)` to the PubChem clients in version 0.9.0 and earlier (C-1).
- Delete the two element mapping files and clear the chebifier cache. Recheck `EXProves` and `pKa` classes computed here after 3 August for compounds with iodine, selenium or the ten metals (T-1).

**Step 1: structure lookup**
- D-1 first, then S-1 and S-4. S-1's fix sends every source through InChIKey lookup, so D-1 has to be right before it.
- S-2 steps 1 and 2 (report the disagreement; use the matching entry), and S-12.
- Add the round-trip and common-solvent tests (Part V).

**Step 2: remove the online cache** (Part IV), together with removing duplicates inside batches. Do this before the parser: `PubChemView` stores parsed values on disk, so old misreadings would still be served after the parser is fixed. If the parser goes first, raise `CACHE_SCHEMA_VERSION`.

**Step 3: parser**
- P-1, P-2 and P-11, then P-3 to P-12, with the corpus test.
- Re-parse any stored density, viscosity, vapour pressure, boiling point, flash point or autoignition data.

**Step 4: clients and databases**
- O-1 to O-4, Z-1, Z-2, D-2, T-1 and T-2.
- S-3, S-5, S-8 and S-9.

**Step 5: parents and policy**
- S-11 and S-6, then S-7, then `parent_support` (Part VI, question 4).
- S-2 step 3, once questions 2 and 3 are decided.
- I-1 to I-3, and the PubChem cross-references.

### What is in good shape

- **Tests:** 1,731 passed, 34 skipped and none failed over all test files, live-service tests included. 27 of the skips need a CAS API key. The docstring examples were not run.
- The offline-first design, shared HTTP transport, structure repair and conflict columns from 0.9.0 work as described.
- The tests miss the bugs above because they assert on chosen examples. None checks a random sample of a database against itself (see Part V).

---

## Where this differs from Neon's answers

Neon's claims were re-run before being adopted. Most hold. These four are adopted in a changed form:

| Neon's answer | What was found |
|---|---|
| 391 InChIKeys have only a polymer entry, including 2-methoxyethanol, so ranking cannot help them. Exclude polymers from the InChIKey index. | **The gap is real; exclusion goes too far.** 35 of the 391 have only a fixed-count (`MUL`) group; they are ordinary salts and lipids. In the installed release 365 keys have only polymer entries, and CompTox or PubChem holds 38 of them. About a dozen of the 38 are wrong answers, but at least seven are salts with an open ratio, mostly drugs such as paromomycin sulfate, and exclusion would lose their ChEBI entry. 2-Methoxyethanol has its own entry in the installed release; only the older repository file lacks it. See D-1. |
| Under temperature headings, read the number in "Decomposes at 261 °F" as the value. | **Right under "Decomposition", wrong under "Boiling Point".** 45 of the 50 boiling point statements this would fill are decomposition or sublimation temperatures. See P-11. |
| `chembl-structure-pipeline` plus a short fallback solves most of S-11. | **Confirmed, and adopted.** A simpler fallback is enough: take the result when one organic fragment is left. See S-11. |
| Fix the parser first, then remove the cache. | **Reversed**, because parsed values are cached on disk. See Step 2 above. |

---

## Corrections to `neon_audit.md`

Neon has accepted all of these. They are kept so that the claims are not carried forward from `neon_audit.md`.

| Neon's claim | What was found |
|---|---|
| (S)-ibuprofen (`51146-56-6`) returns the flat structure, "empirically verified" | **Not reproduced.** The correct (S) form is returned with both the installed and the repository databases. The mechanism is real; borneol (`507-70-0`) and Noruron (`18530-56-8`) show it. |
| D-glucose: support 1, confidence 0.383 | True only for the older ChEBI file in `src/provesid/data`. With the installed release: support 2, confidence 0.56. `strict` still refuses it. |
| `for cid in df["cid"]` returns the first compound every time | **Wrong example.** pandas yields Python integers there, as does `.apply`. `.values`, `.unique()`, `.loc` and `.iloc` do fail. |
| Isotope correction wipes `mw` to `NULL`; `[99Tc]` cannot be parsed (Critical) | 0 of 8,082 labelled compounds become `NULL`, and `[99Tc]` parses. Three get a wrong mass (`[229Rn]`, `[218Pb]`, `[239Th]`). **Low.** |
| `VACUUM` corrupts every CompTox name lookup (Critical) | On a copy of the installed file, the four rowids sampled across the table were unchanged by `VACUUM`, because rowids have no gaps. Nothing in the package vacuums this file. **Low**, a latent design weakness. |
| ZeroPM batch calls crash above 999 inputs | A batch of 40,000 IDs ran, because this SQLite build allows 250,000. Other builds allow 32,766, or 999 before SQLite 3.32, so splitting the batches is still worthwhile. **Low** (D-4). |
| `×`, `^` and superscript exponents (Critical) | The errors are real, but 2 of 56,445 statements contain such an exponent, both garbled. PubChem writes `X10-5`, which parses correctly. **Medium.** |
| OPSIN breaks on `bicyclo[2.2.1]heptane` | It resolves correctly. `/`, `#` and `?` are the real problem (O-2). |
| OPSIN raises `KeyError` on polymers | `poly(ethylene)` returned normally, with empty InChI fields. |
| CACTUS returns several lines for "glucose" and "xylene" (Critical) | One line each, also for six more queries. The code would mishandle several lines, but this was not seen. **Medium.** |
| ChEBI POST crashes on Greek letters | `α-pinene` is sent correctly as UTF-8. |
| ChEBI molfile requests fail on the `Accept` header | A live molfile request succeeded. |
| `get_molecule_hierarchy` misreports prodrugs when `active_molregno` is `NULL` (High) | 0 of 2,786,844 rows are `NULL`. **Low.** |
| `datasets.status()` crashes on read-only systems | Only when the data directory does not exist and cannot be created. That does happen in containers and on clusters. **Low** (I-1). |
| "Non-deterministic" `LIMIT 1` and rank ties | The choice is arbitrary, not random: the same file should give the same answer. The scientific problem is that alternatives are hidden. |
| PubChem names containing `/` fail | Not settled. Names tried by GET and by POST were unknown to PubChem either way. |

---

## Part I — Core Structure Resolution (`search.py`, `tools.py`, `sources.py`, `utils.py`)

### S-1 [CRITICAL] `Search("smiles")` compares text, not structures [run]
- **Location:** `search.py:2272-2308` (`_resolve_smiles`)
- **Cause:** CompTox, PubChemID and ChEMBL are asked for an identical SMILES string. The InChIKey is computed, but only ChEBI is asked for it.
- **Measured** on 264 random CompTox compounds, queried by RDKit canonical SMILES:
  - 203 (77%) had no support from any source.
  - 239 (91%) missed CompTox, the database they came from. 236 of those are there under the computed InChIKey.
  - PubChemID missed 242 of the 257 it holds.
- **Example:** `preset="strict"` finds nothing for caffeine written as RDKit writes it. Benzene and aspirin lose their DTXSID.
- **Re-tested** on 144 other random CompTox compounds:

| Query | No support | Own DTXSID found |
|---|---:|---:|
| SMILES as CompTox writes it | 0 | 144 of 144 |
| RDKit canonical SMILES | 102 (71%) | 21 of 144 |
| SMILES as PubChem writes it | 0 | 22 of 120 |
| **InChIKey computed from the SMILES (the fix)** | **1** | **142 of 144** |

- The miss is visible as `n_source_support=0`, but nothing says that the format was the cause. A SMILES copied from PubChem finds PubChem and still misses CompTox.
- **Fix:** query every source by InChIKey, with the standard/non-standard variants. Keep text matching for SMILES that give no InChIKey. This also avoids scanning PubChem's unindexed `smiles` column. **Fix D-1 first.**
- **Done 2026-12-31.** On 500 new random CompTox compounds written as RDKit writes them, 1 has no support (266 before) and 498 return their own DTXSID (93 before). `Search("inchi")` asks ChEMBL by InChIKey too, which closes S-10 item 1.
- **Limit of the fix:** a standard InChIKey treats many tautomers as one compound. Keep the user's own SMILES in the result, as now.

### S-2 [CRITICAL] Stereochemistry disagreements are hidden [run]
- **Location:** `search.py:3021` (`fill_order`), `search.py:3625` (`_candidate_cluster_keys`)
- **Cause:** candidates are clustered on the 14-character skeleton, so stereoisomers fall together. Fields are then filled in a fixed order, ChEBI first, whichever source won the vote.
- **How often the sources differ.** Of 4,658 random ChEBI-registered CAS numbers with at least two sources in the cluster, 451 (9.7%) have different exact InChIKeys (stereochemistry or isotopes). In 239 of them, two different stereo-specific forms are given. `conflict` was `True` for 6 of the 451.
- **How often the returned form is outvoted:** 133 of 4,781 (2.8%; an earlier sample gave 108 of 3,883, also 2.8%). In nearly all of them CompTox and PubChem agree against ChEBI. That follows from ChEBI being filled first and says nothing about which source is right.

| Returned structure compared with the majority | Cases |
|---|---:|
| Contradicts it | 41 |
| Same, but with less stereochemistry | 34 |
| Same, with more stereochemistry: double bonds only | 24 |
| Same, with more stereochemistry: at least one stereocentre | 30 |
| Not separable by RDKit | 4 |

- **Example:** `90-64-2`, racemic mandelic acid, returns (S)-mandelic acid with confidence 0.82, no flag, in `strict` too. ChEBI also lists the racemate under this number, but only its first entry is used. A SMILES query for (S)-mandelic acid also returns the racemate's number, `90-64-2`, instead of `17199-29-0`.
- **Resveratrol** (`501-36-0`) goes the other way: the flat form is returned although ChEBI also holds the *trans* form.
- **Neon's fix** (consensus source first) would flatten double bonds that are known, as in Acid Orange 7 (`633-96-5`). Always taking the most detailed form would invent an enantiomer for racemates. Neither is safe as a blanket rule. Some cases cannot be settled from a CAS number at all: for `119738-06-6`, registries disagree on whether it means quizalofop-tefuryl or its single enantiomer, quizalofop-P-tefuryl.
- **Fix, step 1 (safe now):** add `stereo_agreement` with the values `agree`, `incomplete` (one form only adds detail to the other) and `contradictory`, and list the competing InChIKeys.
- **Fix, step 2:** when a source has several entries for the CAS number, use the one that matches the other sources. This settles 10 of the 133 cases, including both examples above.
- **Steps 1 and 2 done 2026-12-31**, as `stereo_agreement` and `stereo_alternatives`. One addition to step 2, following decision 2: ChEBI's first entry is kept when the better supported one only lacks the geometry of a double bond, as for methazolamide (`554-57-4`).
- **Fix, step 3 (needs a decision):** choose between the remaining forms by the rule in Part VI, question 2.
- **Step 3 done 2026-12-31.** With equally many sources for two forms, the first source decides, as before. Of 10,128 USEtox CAS numbers, 135 return another form or structure; 100 of these gain the geometry of a double bond.
- **Applies to CAS number, name and other registry queries only.** When the user gives an InChIKey or SMILES, that exact form must be returned. This already works for the ten compounds tried, including both mandelic acids and *trans*-resveratrol; add it as a test so that step 3 does not break it.

### S-11 [HIGH] `strip_salts` can return the counter-ion as the parent [run]
- **Location:** `search.py:520-530`
- **Cause:** fragments that RDKit's salt list does not know are resolved by keeping the largest one.
- **Measured** on CompTox compounds with two or more organic fragments. "Wrong" means that the common acid is returned instead of its partner:

| Set | Wrong now | Wrong with `chembl-structure-pipeline` |
|---|---:|---:|
| Pamoates and embonates (by name) | 22 of 28 | 0 |
| Picrates (by name or as `2,4,6-trinitrophenol--…`) | 244 of 333 | 0 (4 reported as ambiguous) |

- Imipramine pamoate gives pamoic acid. Revision 2 said that picrates showed no failures; that was wrong. Oleates and stearates fail too: morpholine stearate gives stearic acid.
- **Metals:** barium tartrate, copper but-2-enedioate and chromium oxalate give the bare metal ion as the parent, because RDKit's list removes the organic part.
- **Wider extent:** 120,436 of 1,246,399 CompTox structures have several fragments. In a random 8,000 of these, 1,500 (19%) have two or more different organic fragments. The current code always picks one. With the rule below, 910 get one parent, 435 are ambiguous and 155 are excluded as metal compounds. Where the library leaves one organic fragment (918, including 8 excluded), it disagrees with the current code on 79; most are salts of benzoic, picric or fatty acids where the current code keeps the acid.
- **Effect:** with `strip_salts=True` (off by default), `parent_smiles` and `parent_inchikey` can describe the wrong substance. `_parent_skeleton` uses the same function to detect conflicts, so two different drugs stored as pamoates can look like the same parent.
- **Fix:**
  1. Use `standardize_mol` and `get_parent_mol` from `chembl-structure-pipeline`, which carry ChEMBL's list of about 160 salts.
  2. If one organic fragment is left, that is the parent, even when a metal or halide remains. This covers sodium oleate and disodium pamoate, which the library alone returns unstripped because the acid itself is on the list.
  3. If several are left, report the parent as ambiguous and list the fragments. Ethanolamine oleate is an example.
  4. If the library sets its exclusion flag (many metal compounds), report no parent.
- **Changes to expect:** the parent comes back neutral, while `strip_salts` now keeps the charge of an anion. The library also redraws some tautomers (imidic acid to amide). Use it only for the parent columns and for comparison, never for `SMILES`.
- **Limit:** ethanolamines are on the salt list and some fatty acids are not, so triethanolamine isostearate gives isostearic acid.
- **Done 2026-12-31**, in `provesid/parents.py`. On all CompTox pamoates and embonates the acid is returned for 2 of 30 (24 before), and on all picrates for 8 of 344 (255 before); those 10 hold no other organic compound. Two departures from the library: isotopes and the stereochemistry of tartaric acid are kept.

### S-3 [HIGH] The Tanimoto fallback cannot find anything [run]
- **Location:** `search.py:2496-2561`
- It repeats the exact text lookups that have just failed, so it returns nothing. The documentation and the `recall` preset present it as similarity search.
- **Fix:** remove it from `PRESETS["recall"]` and the documentation until a fingerprint index exists.
- **Done 2026-12-31.** The code and the `similarity_threshold` argument are removed too.

### S-7 [HIGH] Ring and open-chain sugars are treated as rival compounds [run]
- **Location:** `search.py:3455-3555`
- `strict` refuses D-glucose (`50-99-7`) and D-fructose (`57-48-7`). The sources draw different forms, and neither InChI nor RDKit's tautomer tool merges them.
- Monosodium glutamate splits into two clusters, but `strict` still resolves it.
- The conflict penalty counts only the strongest rival, so a 1:1:1 split scores 0.50 instead of 0.33 [read].
- **Fix:** count all disputing sources, and recognise ring/chain pairs for common sugars.
- **Done 2026-12-31.** Any reducing sugar is recognised, by opening its ring. `strict` still needs two databases with the same drawn form, so its answer for a sugar depends on the ChEBI release: `parent_support` does not count towards `min_source_support`.

### S-4 [HIGH] A candidate without an InChIKey forms its own cluster [run]
- **Location:** `search.py:3625-3645`, `tools.py` (`make_candidate`)
- `CCO` with a key and `OCC` without one land in two clusters, so support is split.
- **Fix:** compute the InChIKey in `make_candidate` when it is missing. **Done 2026-12-31.**

### S-5 [HIGH] Ion and bracketed formulas are misread [run]
- **Location:** `tools.py:1525-1584`
- `SO4 2-` gives 42 oxygens. `Fe2+` gives two iron atoms. `Ca(OH)2`, `Al2(SO4)3` and `C17H21NO·HCl` give `None`.
- **Fix:** remove the charge before the spaces, treat `·` as `.`, and support brackets.
- **Done 2026-12-31.** `SO42-`, with nothing between count and charge, still reads as 42 oxygens: the text does not say which it is. The databases rarely use these notations. A sample of 217,178 ChEBI, CompTox and PubChem formulas, with all unusual ones among those read, gave another result for 3, so this matters for formulas in your own tables.

### S-6 [HIGH] `strip_salts(extra_smarts=...)` drops the default salts [run]
- **Location:** `search.py:517-519`
- Custom patterns replace RDKit's list instead of adding to it. A pattern such as `CC(=O)O` is wrapped in brackets, fails to parse, and the input comes back unstripped.
- **Fix:** run the default remover first, then the custom one, without adding brackets.
- **Done 2026-12-31**, with the custom patterns first, so that a salt on both lists cannot leave the custom one behind.

### S-12 [MEDIUM] CompTox structures that contradict their own InChIKey are not flagged [run]
- In 31,554 random CompTox rows, 243 (0.8%) have a SMILES whose InChIKey disagrees with the stored one:

| Difference | Rows |
|---|---:|
| Different stereochemistry | 130 |
| SMILES lacks stereochemistry the key has | 71 |
| Different skeleton | 42 |

- `Search` derives the InChIKey from the SMILES, so a query for one InChIKey can return another. This happened for 15 of 5,250 InChIKey queries. `identity_consistent` was `True` in the examples inspected.
- **Fix:** let `identity_consistent` compare stereochemistry, and prefer a source whose structure matches the queried key. **Done 2026-12-31.** When no source has the right structure, the row still returns the other one, with `identity_consistent = False` and a warning.

### S-9 [MEDIUM] Empty cells and batch helpers
- `None` and `NaN` in a list are searched as the words "None" and "nan". In a DataFrame, `NaN` reaches the clients as a float and logs errors [run].
- `resolve_cascade` tries only the top hit per stage, and does not remove duplicate queries [read].
- `enrich` with `validate=` raises a clear error. This is a missing feature, not a crash [run].
- **Done 2026-12-31** for the first two points. `enrich` with `validate=` is unchanged. A Series, tuple or array of queries was searched as one query; that is fixed too.

### S-8 [MEDIUM] `check_CASRN` accepts malformed numbers [run]
- **Location:** `utils.py:18-57`
- `00-00-0`, `1-0-2`, `000050-00-0`, an 8-digit first block and Arabic-Indic digits all pass. `None` raises `AttributeError`.
- **Fix:** require a string matching `[1-9][0-9]{1,6}-[0-9]{2}-[0-9]` before the check digit. **Done 2026-12-31.** The installed PubChemID database has 114 such numbers among 1,354,985 (`00-00-0`, `001-01-4`); they disappear when it is next built.

### S-10 [MEDIUM] Smaller defects in search [read]
1. `_resolve_inchi` asks ChEMBL by SMILES, not by InChIKey.
2. `pubchem_skeleton_search` uses `LIKE`, which scans the table. The CompTox version uses `GLOB` and its index.
3. ChEBI's skeleton lookup does not try the exact key first.
4. ChEBI name lookup skips synonyms once any name matches.
5. `candidate_similarity` compares formulas as text, and ignores names that share nothing.
6. RDKit warnings leak to the terminal during searches [run].
7. For a CAS number with several structures, only ChEBI returns more than one.

---

## Part II — Offline Databases and Builders

### D-1 [CRITICAL] One InChIKey, several ChEBI entries: the last one wins [run]
- **Location:** `chebi_sdf.py:313-319`
- The installed file has 181,048 entries with an InChIKey but 179,842 distinct keys, so 1,206 entries cannot be reached this way. InChI lookup has the same fault.

**Polymers.** ChEBI gives a polymer the InChIKey of its repeat unit or a small fragment, and polymer records often come later in the file. For 66 keys a polymer entry hides the small molecule. An earlier count by name found 65, and `Search("inchikey")` returned the polymer for 63 of them.

| InChIKey of | Name returned | CAS returned | Confidence |
|---|---|---|---:|
| Ethanol | poly(vinyl alcohol) macromolecule | `9002-89-5` | 0.95 |
| Ethylene glycol | poly(ethylene glycol) | `25322-68-3` | 0.99 |
| 2-Methoxyethanol | methoxypoly(ethylene glycol) | `9004-74-4` | 0.99 |
| Acetaldehyde | oxidised poly(vinyl alcohol) | `75-07-0` (correct) | 0.98 |
| Octamethyltrisiloxane | dimethicone macromolecule | `9006-65-9` | 1.00 |
| L-Glutamic acid | gamma-poly(L-glutamic acid) | `25513-46-6` | 0.98 |

- Each row mixes two substances: the DTXSID and structure are the small molecule's, the name and often the CAS number the polymer's. `strict` returns the same. `Search("cas")` is correct for all of them.
- **Consequence:** a table built from SMILES or InChIKeys and joined on the returned CAS number attaches the solvent to the polymer's data.

**Polymer entries with no small-molecule entry** (gap found by Neon). For 365 keys ChEBI has only polymer entries, so ranking has nothing better to offer. CompTox or PubChem holds 38 of these keys, and `Search` gave the polymer's name for all 38:

| Kind | Example | Correct handling |
|---|---|---|
| Different substance (about a dozen) | 2-methoxyethyl methacrylate is named poly(ethylene glycol) methyl ether methacrylate; vitamin MK 1 gets the CAS number of menaquinone | Take name and CAS number from the other source |
| Same salt, open ratio (at least seven) | paromomycin sulfate, icatibant acetate, telavancin hydrochloride | Keep the ChEBI entry |
| Polymer or surfactant in both | agarose, Nonoxynol-9 iodine | Either |

**Zwitterions** (new in this revision). 1,021 further keys have several non-polymer entries. For 455 the entry that wins is the zwitterion. ChEBI usually puts the CAS number on the neutral entry, so it is lost: for 363 keys the winning entry has no CAS number although another one does. SMILES queries for alanine, serine, lysine, valine, tryptophan, taurine, GABA and levodopa all return "… zwitterion" with no CAS number.

- **Fix:**
  1. Store a list per key, for InChIKey and InChI.
  2. While indexing, mark polymers from the molfile: an `M  STY` line with `SRU`, `COP`, `MON`, `MOD`, `CRO`, `GRA`, `MER` or `ANY`. This is Neon's proposal, and it is better than matching names. `MUL` is not a sign of a polymer: all 34 such entries with an InChIKey have a fixed count. Four polymers by name carry no such mark.
  3. Rank non-polymers first, then the entry with the fewest charged atoms (unless the query itself is charged), then the star rating. With this order, 31 keys instead of 363 lose their CAS number.
  4. When only a polymer entry exists, mark it, and do not take the name or CAS number from it if another source holds the key. Compare names or CAS numbers first, so that these salts keep their ChEBI entry.
  5. Raise `INDEX_FORMAT_VERSION`, so that existing index files are rebuilt.
- **Done 2026-12-31.** None of the 66 keys returns a polymer now, and 1 of the 1,021 keys with several non-polymer entries still returns a zwitterion's name. Two additions: a CAS number is the last tie-break, so that `chlorine(.)` with `22537-15-1` comes before `chlorine atom` without one; and a polymer that is left out does not count as support either. Names are compared by preferred name only, because PubChem lists "PEG-MEM" as a synonym of the monomer.
- **More generally:** never fill the name or CAS number from an entry whose class differs from the chosen structure.

### Z-1 [HIGH] ZeroPM batch probabilities lose data [run]
- **Location:** `zeropm.py:3732-3775`
- 33,463 of 130,954 probability rows belong to substances the batch method cannot return. The single lookup does return them.
- Two CAS numbers that map to the same substance leave one row, and the first number disappears [read].
- **Fix:** start from `pm_probabilities`, and return one row per input CAS number.
- **Done 2026-12-31.** The count above needs a correction: 19,948 of the rows belong to substances without a `zeropm_id`, and the batch returns these now. The other 13,515 name no substance at all in the released file, so no method can return them.

### Z-2 [HIGH] Tied top matches in ZeroPM are hidden [run]
- **Location:** `zeropm.py:630-636`
- 79,924 of 317,128 queries (25%) have more than one substance at rank 1. Callers take the first and get no signal. `Search` leaves ZeroPM out by default, which limits the damage.
- **Fix:** add a stated tie-break and report the number of ties.
- **Done 2026-12-31.** A tie means that the services ZeroPM asked (PubChem, CAS Common Chemistry, CompTox) disagree. The substance most services gave comes first, which settles 72,308 of the 79,924 ties; the lowest `inchi_id` decides the other 7,616. `get_top_matches` lists the tied substances, and the tables count them.

### D-2 [MEDIUM] PubChemID returns one compound for CAS numbers that have several [run]
- 13,284 of 1,354,985 CAS numbers map to more than one CID. The docstring says the first is returned, but no method gives the rest.
- **Fix:** add `get_all_by_cas()`. **Done 2026-12-31.** `Search` still uses only the first compound (S-10, item 7).

### D-3 [MEDIUM] Identifier input is not normalised consistently
- Spaces, lower case and an `InChIKey=` prefix cause misses. A shared `provesid.identifiers` module would fix this once [Neon].
- `%` and `_` in names act as wildcards in partial searches; no query escapes them [read].

### D-4 [MEDIUM] Other database findings
- PubChemID has no index on `smiles` or `cmpdname` [run].
- ZeroPM puts whole batches in one `IN (...)` clause. Split them into groups of about 500, since other SQLite builds have a lower limit [Neon].
- The ChEBI index is trusted if the file size matches, and is written in place [read].
- `mysqldump` decodes the `INSERT` lines of unwanted tables, contrary to its comment [read].
- `pubchem_ftp` switches off RDKit logging for the whole process [read].
- `build_pubchem_id_db` replaces the database without checking that any CAS rows were found [Neon].
- CompTox partial name search can return fewer hits than requested [Neon].
- SDF fields longer than one line are cut to the first line [read]. How many ChEBI records this affects was not measured.
- A ChEBI record without `M  END` would absorb the next record [read].
- `get_id_table_from_inchikey` pairs the caller's key with the stored InChI, even when only their flags match [read].
- ChEMBL lookups turn database errors into "not found" [Neon].
- ZeroPM's `limit=0`, raw SQL fragments and formula-search performance [Neon].

### D-5 [LOW] Latent or cosmetic
- CompTox's name index stores rowids. Storing DTXSIDs would be safer.
- Isotope masses missing from RDKit count as zero (3 compounds). Keep the old weight in that case.
- REACH treats "Na" as empty, but no substance in the workbook is named "Na". Two rows have placeholder CAS numbers.
- The ZeroPM mobility columns are swapped back by fixed code. The code comment says a test will fail if a later release corrects the file.
- The ChEMBL docstring example that calls `compact` would build an extract if only the full database is installed [Neon].

---

## Part III — Online Clients, PUG-View Parser and Taxonomy

### Parser: `pubchemview_parse.py`
Counts for P-1 to P-10 are from 56,445 statements PubChem publishes under six headings. All pages were read for viscosity, density and vapour pressure, and a selection for log P, melting point and solubility. P-11 and P-12 are from later samples of density (all pages), boiling point, flash point, autoignition temperature, refractive index and dissociation constant (part).

| ID | Severity | Input | Read as | Found |
|---|---|---|---|---:|
| P-1 | **Critical** | `Relative density (water = 1): 0.79` | 1.0 | 913 |
| P-2 | **Critical** | `1.056 mPa-s`, `0.013 mPa` | megapascal | 195 |
| P-3 | High | `.802 @ 20°C` | 802 | 8 |
| P-4 | High | `MP: 145-147 °C` | 145, upper bound lost | 159 |
| P-5 | High | `For more Solubility (Complete) data for NITROGLYCERIN (6 total)` | 6.0 | 119 |
| P-6 | Medium | `28 mg/100 mL` | unit `mg/100`, no SI value | 6 |
| P-7 | Medium | `log Kow = - 0.02` | +0.02 | 2 |
| P-8 | Medium | `0,44 mPa*s` (decimal comma) | 0.0 | 4 |
| P-9 | Medium | `O.44 mPa*s` (letter O) | 44 | 4 |
| P-10 | Medium | `×`, `^` or superscript exponents | exponent lost | 2 |
| P-11 | **Critical** | `None (EPA, 1998)`, `Decomposes at 261 °F (NTP, 1992)` | 1998 °C, 1992 °C | 321 |
| P-12 | Medium | `1268.6 kg/cu m`, `48.7 lb/cu ft` | unit cut to `kg/cu`, no SI value | 118 |

**Done 2026-12-31:** P-1 to P-12, the safeguard and the errors listed below. Compared on 108,088 statements under 16 headings; 3,550 are kept as a test (`tests/test_parser_corpus.py`). All pages were read except for solubility (14 of 74), log P (8 of 43), dissociation constants (9 of 14) and decomposition (3 of 4). Changes were reviewed by eye in samples, so the share of statements still misread is not known. Known to remain: typing errors in the source, and statements that give several values, of which one is returned.

- **P-1:** 909 of the 913 come from the International Chemical Safety Cards. The result looks like a normal density, so it passes any range check. (80 further statements where the value really is 1 are not counted.) Remove `(water = 1)` and `(air = 1)` before looking for the value.
- **P-2:** `mPa.s` works, but `mPa-s` and `mPa*s` do not. `_pressure_to_pa` in the same file already keeps the case of `mPa`; `_clean_unit` does not. Vapour pressures come out 10⁹ too high.
- **P-4** also reads `Melting point: 275-280 °F` as 275 °C, because the unit is lost with the upper bound. Let the labelled pattern in `_parse_numbers` (its pattern 3) accept a range; this covers both [Neon, cause confirmed by reading]. In 16,209 melting, boiling and flash point statements read for this revision, 408 labelled ranges lose their upper bound; the 159 in the table is from a smaller selection.
- **P-5:** reject statements that begin with "For more".
- **P-11, the year:** 231 of 6,300 boiling point statements (3.7%), 36 of 5,315 flash point and 54 of 1,000 autoignition statements. "Not flammable" becomes a flash point near 2000 °C, with a valid SI value. Remove `(SOURCE, year)` before looking for the value. Two flash points have the form `[ERG 2016] -14 °C`, so square brackets at the start must go too. With the year removed, all of these correctly give no value, apart from the two `[ERG …]` ones, which then have to give theirs.
- **P-11, the clause** (found by Neon): `Boils at 100 °C` gives no value, because "at 100 °C" is removed as a measurement condition, even under a temperature heading. The number then appears in `temperature_c`, as if it were the temperature of the measurement.
  - Under "Decomposition", read it as the value. This fills 43 of 1,549 statements.
  - Under other temperature headings, read it only when the verb fits the heading (boils, melts, freezes, flashes). "Decomposes at 932 °F" is not a boiling point, and 45 of the 50 boiling point statements concerned are of this kind. Leave `value` empty and report the temperature together with the process, for example in a `process` field.
  - In neither case put it in `temperature_c`.
- **Suggested safeguard:** in long HSDB statements the first number often belongs to another property (molecular weight, optical rotation, wavelength). When the statement names the property (`MP:`, `pKa =`, `INDEX OF REFRACTION:`), read the number after that label.

Other parser errors, reproduced but not counted [run]:
- `135 C`, `275 F` and `135 degrees C` get no SI value.
- `Insoluble in water at 25 deg C` returns a solubility of 25 °C.
- `140 °C (< 1 mm Hg)` attaches `<` to the boiling point.
- `0.5 mm Hg (67 Pa)` reports the conversion as the measurement pressure.
- `g/100ml ...: none` returns 100. This template was rare in the solubility pages sampled (1 case).

### T-1 [HIGH] Element classes point to the wrong ChEBI class [run]
- **Location:** `taxonomy.py:365-425` (`_build_element_class_mapping`)
- Any class name that starts with the element and contains "molecular entity" or "compound" overwrites the previous one, so the result depends on the order of the graph.
- The files in `~/.local/share/provesid/chebifier/data/chebi_v244/`, written on 3 August, are wrong for 14 elements: carbon, ten metals from scandium to zinc, and the "organo" classes of nitrogen, selenium and iodine.
- **Effect, measured** by running the full ensemble on 20 compounds with the installed files and with files rebuilt from the current graph:

| Compound | Installed files |
|---|---|
| Iodomethane, iodobenzene | wrongly *organoiodine heterocyclic compound*, *heterocyclic compound*; iodomethane also *cyclic compound* |
| Selenomethionine | wrongly *heterocyclic* and *cyclic* |
| Copper sulfate, zinc oxide, zinc chloride, nickel chloride | lose *copper / zinc / nickel molecular entity* |
| Methylamine, triethylamine | one to three extra general classes, none wrong |
| The other 11 | no change |

- **Why High:** it needs the optional chebifier extra and concerns few elements. One of the five ChEBI graph snapshots here produces the error; the current one does not. A mapping file is never rebuilt once written, so this machine keeps the bad one.
- **Do now:** delete the two CSV files and clear the chebifier cache; they are rebuilt correctly from the current graph. `EXProves` and `pKa` also call this classifier. If their classes were computed here after 3 August, recheck compounds with iodine, selenium or the ten metals.
- **Done 2026-12-31:** both files and the four cached results were deleted, and the files rebuilt from the current graph. All 14 wrong elements now have the exact class.
- **Code done 2026-12-31:** only the exact class name counts, and files from earlier versions are rebuilt. With the current graph this gives the same files as before.
- **Wider than first measured:** the wrong nitrogen class also changes ordinary nitrogen compounds. The old and new files were compared on 120 EXProves compounds; repeat runs on 55 of them were identical, so the differences come from the files.
  - 5 of 60 random compounds without iodine, selenium or the ten metals changed. One is a correction: a nitrogen mustard is no longer a *heterocyclic compound*. Three aromatic compounds lose a correct *cyclic compound* label, and trichloronitrosomethane loses *organic molecule*. The right files are therefore not better for every compound; the ensemble's scores shift with them.
  - 18 of 40 compounds labelled *organonitrogen heterocyclic compound* without having a heterocycle changed. With the old files 30 of them got that label, with the new ones 18, so part of the error comes from elsewhere in the ensemble.
- **Recheck:** `plans/2026-12-31-taxonomy-recheck.csv` lists 2,078 EXProves compounds and 1 `pKa` compound. It cannot list the ordinary nitrogen compounds, so only reclassifying all 99,503 compounds of the August EXProves build would make it consistent with the right files.
- **Fix:** match `"<element> molecular entity"` and `"organo<element> compound"` exactly. Carbon is the exception: its class is `"organic molecular entity"` [Neon]. The exact names were checked in two ChEBI snapshots: every other element has one, in RDKit's spelling, and none is duplicated. The present code also accepts `"carbon group molecular entity"` for carbon. The upstream package `chemlog_extra` has the same logic, so report it there.

### T-2 [HIGH] The taxonomy cache mixes and freezes results [read]
- **Done 2026-12-31**, as proposed. The key covers the content of `model_configs`, `exclude_models`, `with_scores`, the installed versions of the model packages, and the element mapping files, so a correction like T-1's retires the old predictions by itself.
- **Also found:** chebifier has no `__version__`, so the key and `chebifier_version` always gave the pinned 1.2.2. On this machine 1.2.1 is installed. Both now use the installed version.
- This cache holds local model results, not online answers, so it is not covered by the cache removal.
- All custom `model_configs` share the key `"custom"`, so two configurations serve each other's results (`taxonomy.py:659`).
- A failed name lookup is stored permanently as the ChEBI ID, and a failed prediction as an empty result (`taxonomy.py:818,845`).
- **Fix:** hash the configuration into the key, never store failures, and write the file to a temporary name before replacing the old one. Read class names from the local graph with the existing `chebi_class_names()`, which removes the online lookup and its cache.

### O-1 [HIGH] PubChem rejects SMILES with E/Z bonds [run]
- **Location:** `pubchem.py:805-835`
- `C/C=C/C` fails with HTTP 400 by GET and returns CID 62695 by POST. The method for InChI already uses POST. The error is raised rather than hidden, but the online fallback cannot resolve these compounds.
- **Fix:** POST SMILES and SDF queries.
- **Done 2026-12-31**, for the four structure searches too. By GET they failed with `PUGREST.ServerError`, which reads like an outage.

### O-2 [HIGH] OPSIN silently parses part of a name [run]
- **Location:** `opsin.py:299`
- Names are not URL-encoded. `benzene/toluene` returns **toluene**, and `butan-2-one#x` returns butan-2-one, both as `SUCCESS`.
- **Fix:** `quote(name, safe="")`.
- **Done 2026-12-31.** The service answers an encoded slash or backslash with HTTP 400, so such a name is reported as a failure without a request.

### O-3 [HIGH] A line break in a name shifts local OPSIN results [run]
- **Location:** `opsin.py:595-630` (`PYOPSIN.get_id_from_list`)
- For `["ethanol\nbenzene", "methane", "propane"]`, methane is given benzene's structure and propane is given methane's.
- **Fix:** replace line breaks in names, and check that the number of results matches.
- **Done 2026-12-31**, for every `PYOPSIN` method. A single name with a line break was wrong too: `ethanol\nbenzene` gave one molecule joined from both.
- **Also found:** `py2opsin` writes the names to `py2opsin_temp_input.txt` in the working directory, so two processes there could read each other's. Each run now has its own file.

### O-4 [HIGH] PUG-View keeps only the first part of a value [read]
- **Location:** `pubchemview.py:436-452`
- **Done 2026-12-31.** For 16 common compounds, 48 of 1,180 records hold several values: Kovats retention indices, collision cross sections and odour thresholds. The annotation tables joined several numbers into one string, of which one was read; they give a row each now.
- Later strings, numbers and references in a record are dropped. `get_property` also does not encode headings containing `&`, `#` or `%`.

### O-5 [MEDIUM] Other client findings
- **PubChem:** `get_cids_by_smiles` returns `[0]` for unknown structures [run]. This is documented, and `Search` filters it, but direct callers can be caught out.
- **PubChem:** "still working" (HTTP 202) replies are returned as if they were results [read].
- **PubChemID:** a compound without the requested property is reported as missing [read].
- **CACTUS:** several-line replies are not handled for keys, formulas and masses [read]. `get_molecular_data` makes 12 requests even after "not found" [read].
- **ChEBI:** `CHEBI 15377` becomes `CHEBI:CHEBI 15377` [run].
- **CAS:** `name_to_detail` ignores `timeout` for its second request, and `smiles_to_detail` can report a failed request as "not found" [read].

---

## Part IV — Infrastructure, Caching and Code Health

### Cache: remove it for online services [done]
**Done 2026-12-31**, all six points below. The other O-5 items, which do not come from the cache, are still open. One of them is that a "still working" reply (HTTP 202) is returned as a result.

The maintainer has decided that the cache is not a priority and can go for online calls. The evidence supports this.

**What it closes.** All of these come from the cache itself:

| ID | Problem |
|---|---|
| C-1 | `np.int64(2244)` and `np.int64(702)` share one key, so every CID after the first returns the first compound [run] |
| C-2 | Editing a returned dictionary changes what later calls receive [run] |
| C-3 | Parallel or interrupted writes can damage entries [read] |
| C-4 | Stale imports, unchecked file names, different keys for the same call, no size limit [read / Neon] |
| O-5 (part) | Failed synonym lookups and "still working" replies stored; old answers served after a change |

**Tested** in a copy of the package with the decorator switched off:
- NumPy CIDs return the right compounds.
- 1,682 tests pass and 7 fail. All 7 test caching itself. Most tests marked `slow` or `api` were not included.
- On a first run, five of six typical workflows made the same number of requests with and without the cache. The sixth, an OPSIN list with a repeated name, made 4 instead of 2.

**What is lost, and what to do about it:**
- **Repeats inside one batch.** Each duplicate becomes a request. Remove duplicates within the batch methods and `Search.search`, which currently queries every row.
- **Repeats between runs.** Every run contacts the service again. An interrupted batch starts over, and results can change as the services change. Users who need fixed inputs should save the results; say so in the documentation.
- **Several properties of one compound.** Four different `get_*` calls make four requests, with or without the cache. `extract_all_experimental_properties` needs one, so recommend it.
- **Rate limits** are handled in `http.py` and do not depend on the cache.

**What to change:**
1. Remove `@cached` from the 50 methods in `pubchem.py` (27), `pubchemview.py` (17), `cascommonchem.py` (3), `opsin.py` (2) and `resolver.py` (1).
2. In those clients, remove `use_cache`, `clear_cache`, `get_cache_info`, `__cache_key__` and `CACHE_SCHEMA_VERSION`. Merge the `_cached_*` helper methods into their callers.
3. Reduce `cache.py` to what chebifier needs: a small store keyed by a string. Drop the export, import and size functions, and their names in `__init__.py`.
4. Remove or shorten the three cache test files, `docs/guide/caching.md`, `docs/api/cache.md` and `examples/cache/`. Keep the tests that failures are reported rather than returned as "not found".
5. No deprecation period is needed under the project's principles, but list it in the changelog. In a search of 13 sibling projects, the only `use_cache` arguments passed to `provesid` were for the chebifier classifier, which keeps its cache.
6. Existing files in `~/.cache/provesid` are not removed by an upgrade. Tell users they can delete every folder except `chebifier`.

### I-1 [MEDIUM] Downloads [read]
- A resumed download does not check that the remote file is unchanged. **ZeroPM is the exposed case**: its URL follows a branch, and the check only confirms that the file is a database. ChEBI is protected by gzip's checksum, the PubChem FTP files by MD5, and the Zenodo files by fixed records.
- A complete `.part` file gets HTTP 416 and is deleted.
- `fetch(progress=False)` has no effect.
- ZeroPM `0-0-10` would sort below `0-0-4` [run].
- On a read-only system without a data directory, `datasets.status()`, `ChebiSDF()` and `Search` fail with `OSError`. Do not create the directory when only reading (**Low**) [Neon].
- **Done 2026-12-31**, all five. A partial download is compared with the server's size and `ETag`. `Last-Modified` counts only without an `ETag`: GitHub, which serves ZeroPM, gives the time of the request there. ZeroPM 0.0.3 and 0.0.4 have the same size, so the size alone would not do. Resuming and a complete `.part` were tried on small files at EBI and NCBI; for ZeroPM only the headers were compared.

### I-2 [MEDIUM] HTTP [run unless marked]
- `Retry-After: inf` is accepted, which blocks a host for the rest of the process. `nan` and negative values become 0.
- Timeout and throttling flags are not reset between attempts, so the final error can have the wrong type [read].
- `host_limiter("host:443")` uses `443` as the host. No caller in the package was seen passing that form (**Low**).
- **Done 2026-12-31**, all three. A hold is also limited to one day, since a very large number did the same as `inf`. Requests are paced with a clock that cannot jump.

### I-3 [MEDIUM] Packaging and tests
- `chembl-structure-pipeline`, `polars` and `numpy` are required but never imported in `src/provesid` [run]. Drop `polars`. `chembl-structure-pipeline` becomes used with S-11.
- `test_clients_still_expose_their_own_cache_helpers` fails without a CAS key [run]. It goes with the cache.
- One live test, `test_chebi.py::test_very_long_search_text`, took 92 seconds of a 97-second group and has no `slow` marker [run].
- `tests/test_pubchem.py` has live tests marked `unit`, and `tests/test_nci_resolver.py` has no `api` marker [read].
- `tests/test_pubchem_id_quick.py` contains no tests [run].
- `scripts/validate_name_search.py` still passes `chebi=None` to switch sources off, which now loads them [read].
- `src/provesid/data` holds an older ChEBI file than the installed one, and the tests use it. This is why Neon's glucose figures differ. Record the ChEBI release in the test output.
- **Done 2026-12-31.** `numpy` is dropped too; pandas installs it. 64 tests, not two files, contacted a live service without the `api` marker, found by recording their connections; the suite now fails such a test. The ChEBI file does not name its release, so the test header gives its size and date.

### I-4 [LOW] Maintainability
- `search.py`, `zeropm.py`, `chembl.py`, `pubchem.py` and `pubchem_id.py` each exceed 2,100 lines. Split them when they are next changed for another reason.

---

## Part V — Recommendations

### Identity model for `Search`
Neon's two-level idea is sound: agree on the parent first, then choose the exact form. Three changes to it:

1. **Report disagreement before resolving it.** For stereochemistry, neither "majority wins" nor "most detail wins" is right in general (S-2).
2. **Fix S-11 before relying on parents.** Parent-level voting would otherwise merge unrelated drugs that share a large counter-ion.
3. **Keep one substance per row.** Name, CAS number, DTXSID and structure should come from sources that hold the chosen exact form. D-1 and S-2 both produce mixed rows.

Standardise structures only for comparison, and always return the curated structure unchanged.

### Tests that would have caught these
- **Round trip:** take 500 random compounds from each database, query by SMILES, InChI, InChIKey and CAS number, and require the same InChIKey back. This finds S-1, S-2, S-12 and D-1.
- **Parser corpus:** store a few thousand real PubChem statements and review any change in the parsed values. Include every heading the parser supports, and check that temperatures and densities are physically possible. This finds P-1 to P-12.
- **Common compounds:** the 50 most used solvents and monomers and the 20 amino acids, queried by CAS number, InChIKey and SMILES, must give the same name and CAS number each time. This finds D-1.
- **Salts:** a table of about 50 drug salts with known parents, including pamoates, picrates and metal salts, plus some that must be reported as ambiguous.
- **Stereochemistry:** a query by exact InChIKey or SMILES returns that exact form.

### Compared with MoleculeResolver
Neon's comparison was not rechecked. Its main advice still fits the evidence here: keep the offline-first design, and add standardisation as a comparison layer.

---

## Part VI — Decisions for the Maintainer

**Decided 2026-12-31:** all seven recommendations below are accepted as written (see `plans/2026-12-31-audit-fixes.md`).

| Question | Decision |
|---|---|
| 1. Standardisation library | `chembl-structure-pipeline`, with the rule in S-11 |
| 2. One form more specific | Double bonds only: the specific form. Stereocentres: the majority form, with the specific one listed. Both marked `incomplete`. InChIKey and SMILES queries return the form given |
| 3. Contradictory stereochemistry | `conflict=True` for `contradictory` only, after the effect on USEtox and EXProves is reported. **Reported and switched on 2026-12-31**: 62 of 10,128 USEtox and 297 of 64,654 EXProves CAS numbers are flagged, and `strict` refuses 29 and 161 of them |
| 4. Salt and free acid | Separate `parent_support`, after S-11 |
| 5. Tanimoto search | Remove |
| 6. Chebifier cache | Keep a small one, with the T-2 changes |
| 7. PubChem cross-references | After the Critical fixes, in a separate plan |

1. **Standardisation library.** `chembl-structure-pipeline` or RDKit's `rdMolStandardize`? *Recommendation:* `chembl-structure-pipeline`, with the rule in S-11. This reverses revision 2. It is already a dependency, needs only RDKit and setuptools, and its salt list solved the cases that a size rule cannot.
2. **One form is more specific than the majority.** Which should be returned for a CAS number, name or registry ID? *Recommendation:*
   - If the extra detail is only double-bond geometry, return the specific form, marked `incomplete`.
   - If it includes stereocentres, return the majority form, marked `incomplete`, and list the specific form as an alternative. A CAS number for a racemate must not turn into one enantiomer. The cost is that some natural products, such as papulacandin A, lose detail that ChEBI has, and so may single-enantiomer pesticides whose number is used loosely.
   - For InChIKey and SMILES queries, always return the form the user gave.
3. **Contradictory stereochemistry.** Should it set `conflict=True`? *Recommendation:* yes, but only for `contradictory`, never for `incomplete`. `strict` should refuse it unless two sources agree on the exact form. Up to 5% of ChEBI-registered CAS numbers (239 of 4,658) would be affected. So release `stereo_agreement` and the competing InChIKeys first, check the effect on the USEtox and EXProves lists, and then switch on the conflict.
4. **Salt and free acid under one CAS number.** Should the free acid count as support? *Recommendation:* count it separately as `parent_support`, and keep the salt in `SMILES`. Do this only after S-11 is fixed.
5. **Tanimoto search.** Remove or build? *Recommendation:* remove now.
6. **Chebifier cache.** Keep it once the online cache is gone? *Recommendation:* keep a small one, with the changes in T-2. Loading the models and classifying 20 compounds took 22 seconds, and the results depend only on the structure and model version.
7. **PubChem cross-references.** The installed database has no `xrefs` table, so using it needs a rebuild from PubChem's FTP files. *Recommendation:* do this after the Critical fixes, and keep it separate from the vote on the structure.

---

## Changes in this revision

| Finding | Change since revision 2 |
|---|---|
| D-1 | Polymers recognised from the molfile; polymer-only keys and zwitterions added |
| S-2 | Applies to registry queries only; exact structure queries protected by a test |
| S-11 | Fix is now `chembl-structure-pipeline`; the picrate statement corrected; bare metals as parents added |
| P-4 | Cause located |
| P-11 | Autoignition added; second cause added; count raised from 265 to 321 |
| T-1 | Carbon's class name added; exact names checked |
| Order of work | Replaces the priority list; cache removal comes before the parser |
| Part VI, question 1 | Recommendation reversed |

---

## Limits of this review

- The [Neon] items were not checked. Neon also lists minor points in the client and database modules that are not repeated here; see `neon_audit.md`.
- "Consensus" is not truth. The S-2 figures show disagreement with the majority, not proven errors. No independent reference, such as CAS Common Chemistry, was available to settle who is right.
- Samples were random but modest. The two S-1 samples (264 and 144 compounds) gave 77% and 71%.
- The S-2 sample covers only compounds that ChEBI registers. In a sample drawn from CompTox the rate was far lower (2 of 5,664).
- The S-11 comparison counts a known acid returned as the parent. For the random sample, the 79 differences were read by eye, not checked against a reference.
- T-1 was tested on 20 chosen compounds, so it shows which classes go wrong, not how often.
- Some headings were read in part: 6 of 13 boiling point pages, 5 of 6 flash point, 1 of 2 autoignition, 1 of 4 decomposition and 4 of 20 melting point.
- The proposed fixes for D-1, S-11 and P-11 were tried in separate scripts, not in the package.
- The cache test shows that the code works without the cache. It does not measure long batch runs against the live services.
- Live results are from 2026-12-31 and can change.
