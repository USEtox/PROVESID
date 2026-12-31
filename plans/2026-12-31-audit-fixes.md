# Plan: fix the audit findings in `provesid`

**Date:** 2026-12-31
**Author:** Ali A Eftekhari + Claude Code
**Source:** `opus_audit.md` (revision 3)
**Status:** Done 2026-12-31, steps 0 to 6. Nothing is pushed or released

IDs refer to `opus_audit.md`, where the details are. All seven Part VI recommendations are taken as decided.

**How:** one branch, one commit per step, nothing pushed. Each step adds tests that fail before the fix, then docstrings, docs and a changelog entry. The full test suite runs after each step.

0. **Preparation** (done)
   - Record the seven decisions in Part VI of `opus_audit.md`.
   - T-1 data: delete the two `*_element_class_mapping.csv` files in `~/.local/share/provesid/chebifier/data/chebi_v244/` and clear the chebifier cache. Cached classifications must then be computed again.
   - List the `EXProves` and `pKa` compounds to recheck. Those projects are not edited. The list is `plans/2026-12-31-taxonomy-recheck.csv`; see T-1 for why it is not complete.
1. **Structure lookup** (done)
   - D-1: keep a list per InChIKey and InChI, mark polymers from the molfile, rank neutral entries before zwitterions, rebuild the index.
   - Then S-1 and S-4: query every source by InChIKey.
   - S-2 steps 1 and 2, and S-12: add `stereo_agreement` and the competing InChIKeys, and prefer the entry that matches the other sources.
   - Tests: round trip on 500 compounds per database, common solvents and amino acids, exact stereo forms.
2. **Online cache removal** (done)
   - Remove it from the five online clients, and remove duplicates inside batches and `Search.search`.
   - Keep a small chebifier cache: configuration in the key, no stored failures, safe writes (T-2).
3. **Property parser** (done)
   - P-1, P-2 and P-11, then P-3 to P-12, checked against a stored sample of real PubChem statements.
   - A decomposition or sublimation temperature goes in a new `process` field, never in the boiling point.
4. **Clients and databases** (done, in three commits)
   - O-1 to O-4, Z-1, Z-2, D-2, T-1 (exact class names), S-5, S-8 and S-9.
   - S-3: remove the Tanimoto fallback from code, `recall` preset and docs.
   - O-1 changes PubChem SMILES and SDF requests from GET to POST; the returned data stays the same.
5. **Parents and stereo policy** (done)
   - S-11 and S-6: `chembl-structure-pipeline` with ambiguous parents reported; drop `polars`. Then S-7 and `parent_support`.
   - S-2 step 3: return the form set by decision 2.
   - **Stop for you:** I report how many USEtox and EXProves compounds decision 3 would affect before contradictory stereochemistry sets `conflict=True`.
   - Reported and approved 2026-12-31, then switched on. Measured afterwards on CAS queries; the compounds are in `plans/2026-12-31-stereo-conflicts.csv`:
     - USEtox lists of 2026-11-20: 62 of 10,128 CAS numbers are flagged, and `strict` refuses 29 of them.
     - EXProves 0.3.0: 297 of 64,654 are flagged, and `strict` refuses 161, 2 of which were a conflict already.
     - The report said 64 and 304. The other 9 numbers were wrongly `contradictory`: one form only lacked the stereochemistry, drawn as another tautomer.
6. **Infrastructure** (done): I-1 to I-3, including downloads, retries, read-only systems and test markers.
   - Also: `http.py` paces requests by the wall clock (`time.time()`), and so do its tests. Where that clock jumps, as under WSL, pacing is wrong and two tests fail at random. Use `time.monotonic()`.

**Not included:** PubChem cross-references (decision 7; needs a database rebuild, separate plan), the smaller D-3, D-4, O-5 and S-10 items, splitting large modules (I-4), and a release.

**After step 3:** stored PubChem property data in other projects needs re-parsing.
