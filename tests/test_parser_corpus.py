"""
The PUG-View parser on 3,550 real PubChem statements.

``data/pubchem_statements.csv`` was sampled on 2026-12-31 from what PUG-View's
annotations service lists under 16 headings, with more of the statements that
were once misread than chance would give. Each row holds what the parser reads.
After a deliberate change to the parser, look at the differences with
``python scripts/review_parser_corpus.py`` and accept them with ``--update``.
"""

import csv
import re
import sys
from pathlib import Path

import pytest

from provesid.pubchemview_parse import parse_value

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
from review_parser_corpus import CORPUS, FIELDS, reading  # noqa: E402

with open(CORPUS, encoding="utf-8", newline="") as handle:
    ROWS = list(csv.DictReader(handle))

TEMPERATURE_HEADINGS = ("Boiling Point", "Melting Point", "Flash Point",
                        "Autoignition Temperature", "Decomposition")


@pytest.mark.unit
def test_readings_are_unchanged():
    changed = [f"{row['heading']} | {row['text']}" for row in ROWS
               if reading(row["text"], row["heading"]) != {name: row[name] for name in FIELDS}]

    assert not changed, (f"{len(changed)} statements are read differently; run "
                         "scripts/review_parser_corpus.py. First: " + changed[0])


@pytest.mark.unit
def test_no_year_is_a_temperature():
    """Independent of the stored readings: no value equals a year in brackets."""
    for row in ROWS:
        if row["heading"] in TEMPERATURE_HEADINGS:
            years = {float(y) for y in re.findall(r"[A-Za-z],? ((?:19|20)\d\d)[)\]]", row["text"])}
            assert parse_value(row["text"], row["heading"]).value not in years, row["text"]


@pytest.mark.unit
def test_values_are_physically_possible():
    """
    Temperatures above absolute zero, in the right quantity, and a relative
    density that is not simply that of the reference.
    """
    for row in ROWS:
        parsed = parse_value(row["text"], row["heading"])
        if row["heading"] in TEMPERATURE_HEADINGS and parsed.is_numeric:
            assert parsed.unit_si == "K" and parsed.value_min_si > 0, row["text"]
        if row["heading"] == "Viscosity":
            assert parsed.unit_si in (None, "Pa·s", "m²/s"), row["text"]
        if re.fullmatch(r"Relative (?:vapor )?density\s+\((?:water|air) = 1\): [\d.]+", row["text"]):
            assert parsed.value == float(row["text"].split(": ")[1]), row["text"]
