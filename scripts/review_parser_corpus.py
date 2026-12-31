#!/usr/bin/env python
"""
Show what a change to the PUG-View parser does to real PubChem statements.

``tests/data/pubchem_statements.csv`` holds real statements under 16 headings,
each with what ``parse_value`` reads from it. ``tests/test_parser_corpus.py``
fails when any reading changes. This script lists the changes, so that they can
be read before they are accepted:

    python scripts/review_parser_corpus.py            # list the changes
    python scripts/review_parser_corpus.py --update   # accept them

The stored readings are what the parser returns, not what a person checked.
Some are known to be poor, because the statement is.
"""

import argparse
import csv
from pathlib import Path

from provesid import parse_value

CORPUS = Path(__file__).resolve().parent.parent / "tests" / "data" / "pubchem_statements.csv"
FIELDS = ("value_min", "value_max", "unit", "unit_si", "operator", "temperature_c",
          "pressure_pa", "process", "process_min_c", "process_max_c")


def reading(text: str, heading: str) -> dict:
    """
    What the parser reads from a statement, as the strings the corpus stores.

    Args:
        text: The statement.
        heading: The PUG-View heading it was found under.

    Returns:
        One string per name in ``FIELDS``; empty for None, and six significant
        digits for a number.
    """
    parsed = parse_value(text, heading)
    values = {name: getattr(parsed, name) for name in FIELDS}
    return {name: "" if value is None else f"{value:.6g}" if isinstance(value, float) else value
            for name, value in values.items()}


def main() -> None:
    """List the statements that are read differently, and store them on request."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--update", action="store_true", help="store the new readings")
    args = parser.parse_args()

    with open(CORPUS, encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    changed = 0
    for row in rows:
        new = reading(row["text"], row["heading"])
        differences = [f"{name}: {row[name] or '-'} -> {new[name] or '-'}"
                       for name in FIELDS if row[name] != new[name]]
        if differences:
            changed += 1
            print(f"{row['heading']} | {row['text']}\n    " + "; ".join(differences))
            row.update(new)
    print(f"{changed} of {len(rows)} statements are read differently")

    if args.update and changed:
        with open(CORPUS, "w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)


if __name__ == "__main__":
    main()
