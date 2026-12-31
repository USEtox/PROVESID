"""
Tests for the single PUG-View value parser.

Every case here is a string shape PubChem actually returns, so the file doubles
as a record of what the free-text values look like. Nothing touches the network:
the parser takes a string and a heading and returns numbers.
"""

import pytest

from provesid.pubchemview_parse import (
    UNIT_ALIASES,
    UNIT_TO_SI,
    ParsedValue,
    parse_value,
)


# --------------------------------------------------------------------------
# Numbers
# --------------------------------------------------------------------------

@pytest.mark.unit
def test_single_value_with_unit():
    """The base case, and the one the old parser returned as a string."""
    parsed = parse_value("135 °C", "Melting Point")

    assert parsed.value == 135.0
    assert parsed.unit == "°C"
    assert isinstance(parsed.value, float)


@pytest.mark.unit
def test_single_value_fills_both_bounds():
    """
    A single value is a degenerate range.

    Filling both bounds is what lets a caller filter on ``value_min`` and
    ``value_max`` without first asking which shape it got.
    """
    parsed = parse_value("135 °C", "Melting Point")

    assert parsed.value_min == parsed.value_max == 135.0
    assert parsed.is_numeric
    assert not parsed.is_range


@pytest.mark.unit
def test_range():
    """``"138-140"`` is two numbers, and neither of them is "the" value."""
    parsed = parse_value("138-140", "Melting Point")

    assert parsed.value is None
    assert (parsed.value_min, parsed.value_max) == (138.0, 140.0)
    assert parsed.is_range


@pytest.mark.unit
@pytest.mark.parametrize("text", ["20 to 25 °C", "20-25 °C", "20–25 °C", "25-20 °C"])
def test_range_spellings(text):
    """PubChem writes a range with a hyphen, an en dash or the word "to"."""
    parsed = parse_value(text, "Melting Point")

    assert (parsed.value_min, parsed.value_max) == (20.0, 25.0), text


@pytest.mark.unit
def test_x_notation():
    """
    PubChem writes scientific notation as ``8.5X10-5``.

    Rewriting it to ``8.5e-5`` before matching is what keeps the pattern list
    short enough to read.
    """
    parsed = parse_value("8.5X10-5 mm Hg at 25 °C", "Vapor Pressure")

    assert parsed.value == pytest.approx(8.5e-5)
    assert parsed.unit == "mmHg"


@pytest.mark.unit
def test_thousands_separator():
    """
    ``"In water, 4,600 mg/L"`` is one number, not a 4 followed by a unit.

    The comma after "water" must survive, so only a comma between a digit and
    exactly three digits is removed.
    """
    parsed = parse_value("In water, 4,600 mg/L at 25 °C", "Solubility")

    assert parsed.value == 4600.0
    assert parsed.unit == "mg/L"
    assert parsed.temperature_c == 25.0


@pytest.mark.unit
def test_negative_value():
    """LogP is routinely negative, and a leading minus is not a range."""
    parsed = parse_value("-2.6", "LogP")

    assert parsed.value == -2.6
    assert parsed.unit is None


@pytest.mark.unit
def test_no_number_at_all():
    """A string with no number gives None, never a zero."""
    parsed = parse_value("no numeric value here", "Melting Point")

    assert parsed.value is None
    assert parsed.value_min is None
    assert not parsed.is_numeric


@pytest.mark.unit
@pytest.mark.parametrize("text", [None, "", "   "])
def test_empty_input(text):
    """None and empty strings are answered, not raised on."""
    parsed = parse_value(text, "Melting Point")

    assert isinstance(parsed, ParsedValue)
    assert parsed.value is None


@pytest.mark.unit
def test_original_string_is_always_kept():
    """
    Nothing the parser fails to understand is lost.

    ``text`` is the caller's escape hatch: whatever the patterns miss is still
    there to be read by eye or by a better parser later.
    """
    weird = "1.95 mmÂ²/s at 20Â °C /mojibake/"
    assert parse_value(weird, "Viscosity").text == weird


# --------------------------------------------------------------------------
# Units
# --------------------------------------------------------------------------

@pytest.mark.unit
@pytest.mark.parametrize("text,unit", [
    ("760 mm Hg", "mmHg"),
    ("760 mmHg", "mmHg"),
    ("760 MM HG", "mmHg"),
    ("1.5 torr", "mmHg"),
    ("0.79 g/cm3", "g/cm³"),
    ("0.79 G/CM3", "g/cm³"),
    ("0.79 g/cc", "g/cm³"),
])
def test_unit_spellings_are_normalised(text, unit):
    """
    A caller grouping by unit must not see three spellings of one unit.

    Matching is case-insensitive for the known spellings, which is why
    ``MM HG`` resolves.
    """
    assert parse_value(text, "Vapor Pressure").unit == unit


@pytest.mark.unit
def test_a_single_letter_is_a_unit_only_as_a_whole_token():
    """
    The ``c`` of ``cP`` is not Celsius.

    This is the bug that a permissive unit pattern plus a ``'c': '°C'`` alias
    produced: viscosity in centipoise came back as a temperature in kelvin.
    """
    parsed = parse_value("2.47cP at 20 °C", "Viscosity")

    assert parsed.unit == "cP"
    assert parsed.unit_si == "Pa·s"
    assert parsed.value_si == pytest.approx(2.47e-3)


@pytest.mark.unit
def test_molar_m_is_not_guessed():
    """
    A bare ``M`` is left as written rather than read as mol/L.

    It is indistinguishable from metres, from the M of a molecular weight, and
    from a stray capital, so guessing cost more than it fixed.
    """
    assert "m" not in UNIT_ALIASES
    assert parse_value("0.5 mmol/L", "Solubility").unit == "mmol/L"


@pytest.mark.unit
def test_bracketed_unit():
    """PubChem brackets a unit when the depositor's software did."""
    assert parse_value("0.05 [mmHg]", "Vapor Pressure").unit == "mmHg"
    assert parse_value("1.2 [ug/mL] (est)", "Solubility").unit == "µg/mL"


@pytest.mark.unit
def test_unrecognised_unit_is_reported_as_written():
    """
    An unknown unit is kept, not dropped.

    Losing it would make the number meaningless; keeping it lets the caller
    decide.
    """
    parsed = parse_value("5 furlongs", "Some Heading")

    assert parsed.value == 5.0
    assert parsed.unit == "furlongs"
    assert parsed.unit_si is None
    assert parsed.value_si is None


@pytest.mark.unit
def test_english_words_are_not_units():
    """A permissive pattern would capture the next word of the sentence."""
    parsed = parse_value("5 parts water", "Solubility")

    assert parsed.value == 5.0
    assert parsed.unit is None


# --------------------------------------------------------------------------
# SI conversion
# --------------------------------------------------------------------------

@pytest.mark.unit
@pytest.mark.parametrize("text,heading,si,unit_si", [
    ("135 °C", "Melting Point", 408.15, "K"),
    ("275 °F", "Melting Point", 408.15, "K"),
    ("408.15 K", "Melting Point", 408.15, "K"),
    ("760 mmHg", "Vapor Pressure", 101325.0, "Pa"),
    ("1 atm", "Vapor Pressure", 101325.0, "Pa"),
    ("0.79 g/cm³", "Density", 790.0, "kg/m³"),
    ("1 g/L", "Solubility", 1.0, "kg/m³"),
    ("1000 mg/L", "Solubility", 1.0, "kg/m³"),
    ("1 mg/mL", "Solubility", 1.0, "kg/m³"),
    ("2.47 cP", "Viscosity", 2.47e-3, "Pa·s"),
    ("1.95 mm²/s", "Viscosity", 1.95e-6, "m²/s"),
    ("1 mol/L", "Solubility", 1000.0, "mol/m³"),
])
def test_si_conversion(text, heading, si, unit_si):
    """
    The point of the SI columns: two records in different units compare.

    Aspirin's 135 °C and 275 °F entries both land on 408.15 K, which is the
    cross-check that the temperature conversion is right in both directions.
    """
    parsed = parse_value(text, heading)

    assert parsed.value_si == pytest.approx(si, rel=1e-6), text
    assert parsed.unit_si == unit_si, text


@pytest.mark.unit
def test_range_ends_are_converted_separately():
    """
    A temperature conversion is affine, so a range cannot just be scaled.

    138-140 °C is 411.15-413.15 K; scaling by the °C factor alone would give
    nonsense.
    """
    parsed = parse_value("138-140 °C", "Melting Point")

    assert parsed.value_si is None
    assert parsed.value_min_si == pytest.approx(411.15)
    assert parsed.value_max_si == pytest.approx(413.15)
    assert parsed.unit_si == "K"


@pytest.mark.unit
@pytest.mark.parametrize("unit", ["%", "ppm", "ppb"])
def test_composition_units_are_not_converted(unit):
    """
    A percentage is not a concentration without a density.

    Reporting None here is deliberate: a guess would be indistinguishable from
    a real measurement, and wrong.
    """
    parsed = parse_value(f"0.9 {unit}", "Solubility")

    assert parsed.value == 0.9
    assert parsed.unit == unit
    assert parsed.unit_si is None
    assert parsed.value_si is None


@pytest.mark.unit
def test_every_si_target_is_a_real_si_unit():
    """Guards against a typo in the table silently creating a new "unit"."""
    assert {si for si, _, _ in UNIT_TO_SI.values()} == {
        "K", "Pa", "kg/m³", "mol/m³", "Pa·s", "m²/s", "N/m",
        "Pa·m³/mol", "mol/(m³·Pa)"}


@pytest.mark.unit
def test_every_alias_target_is_convertible_or_deliberate():
    """
    An alias should point at a spelling the conversion table knows.

    The exceptions are the composition units, which are normalised for
    grouping but deliberately not converted, and the molality-scale Henry's
    law constant, which equals the molar one only in dilute water.
    """
    unconvertible = {target for target in UNIT_ALIASES.values()
                     if target not in UNIT_TO_SI}
    assert unconvertible <= {"%", "% w/w", "% v/v", "ppm", "ppb",
                             "g/100g", "mg/100g", "hPa", "MPa", "kg/L", "cSt",
                             "mol/(kg·bar)"} | set(UNIT_TO_SI)


# --------------------------------------------------------------------------
# Conditions, operators, qualitative terms
# --------------------------------------------------------------------------

@pytest.mark.unit
def test_measurement_temperature_is_a_condition_not_the_value():
    """
    ``"2.47 cP at 20 °C"`` reports a viscosity, not a temperature.

    Reading the condition's number as the value is the single easiest way to
    get this wrong, so the clause is removed before a value is looked for.
    """
    parsed = parse_value("2.47 cP at 20 °C", "Viscosity")

    assert parsed.value == 2.47
    assert parsed.temperature_c == 20.0


@pytest.mark.unit
def test_melting_point_value_is_not_read_as_a_condition():
    """The converse: 138 °C under "Melting Point" is the value."""
    parsed = parse_value("138 °C", "Melting Point")

    assert parsed.value == 138.0
    assert parsed.temperature_c is None


@pytest.mark.unit
@pytest.mark.parametrize("text,celsius", [
    ("1 g/L at 25 °C", 25.0),
    ("1 g/L @ 25 °C", 25.0),
    ("1 g/L at 77 °F", 25.0),
    ("1 g/L at 298.15 K", 25.0),
])
def test_condition_temperature_is_normalised_to_celsius(text, celsius):
    """So that two records stating the same condition compare equal."""
    assert parse_value(text, "Solubility").temperature_c == pytest.approx(celsius)


@pytest.mark.unit
@pytest.mark.parametrize("text,operator", [
    ("greater than or equal to 100 mg/mL", ">="),
    ("greater than 100 mg/mL", ">"),
    ("less than or equal to 1 mg/mL", "<="),
    ("less than 1 mg/mL", "<"),
    ("≥ 100 mg/mL", ">="),
    ("> 100 mg/mL", ">"),
])
def test_comparison_operators(text, operator):
    """
    A bound is not a measurement, and the difference matters downstream.

    The longest spelling has to win, or "greater than or equal to" reads as
    "greater than".
    """
    parsed = parse_value(text, "Solubility")

    assert parsed.operator == operator, text
    assert parsed.value == pytest.approx(100.0) or parsed.value == pytest.approx(1.0)


@pytest.mark.unit
@pytest.mark.parametrize("text,term", [
    ("Insoluble in water", "insoluble"),
    ("Practically insoluble", "practically insoluble"),
    ("Miscible with ethanol", "miscible"),
    ("Vapor pressure at 20°C: negligible", "negligible"),
])
def test_qualitative_terms(text, term):
    """
    "Insoluble" is a measurement result, so the row is not discarded.

    The longest spelling wins here too: "practically insoluble" must not be
    reported as "soluble".
    """
    assert parse_value(text, "Solubility").qualitative == term



@pytest.mark.unit
@pytest.mark.parametrize("text,term,value", [
    # PubChem's ICSC strings, 2026-09-24 (CIDs 23978, 14917, 2244, 8003,
    # 6344, 6569, 6342).
    ("Solubility in water: none", "none", None),
    ("Solubility in water: very good", "very good", None),
    ("Solubility in water, g/100ml at 15 °C: 0.25 (poor)", "poor", 0.25),
    ("Solubility in water, g/100ml at 20 °C: 0.004 (very poor)", "very poor", 0.004),
    ("Solubility in water, g/100ml at 20 °C: 1.3 (moderate)", "moderate", 1.3),
    ("Solubility in water, g/100ml at 20 °C: 29 (good)", "good", 29.0),
    ("Solubility in water, g/100ml at 20 °C: 1390 (very good)", "very good", 1390.0),
])
def test_icsc_solubility_words(text, term, value):
    """
    The ICSC cards grade water solubility in words. ``"Solubility in water:
    none"`` parsed to nothing at all, and ``"0.25 (poor)"`` lost the word.
    """
    parsed = parse_value(text, "Solubility")

    assert parsed.qualitative == term
    assert parsed.value == value


@pytest.mark.unit
@pytest.mark.parametrize("text", [
    "None reported",
    "Solubility in water: none found in the literature",
    "Good solubility in ethanol",
    "Solubility in ethanol: good",
    "Poor, 0.5 g/L",
])
def test_icsc_words_elsewhere_are_not_qualitative(text):
    """``none``, ``poor`` and ``good`` count only as the whole ICSC value."""
    assert parse_value(text, "Solubility").qualitative is None

@pytest.mark.unit
def test_slash_note_becomes_a_condition():
    """PubChem marks an estimate by wrapping the note in slashes."""
    parsed = parse_value("2.7X10+0 at 25 °C /Estimated/", "Vapor Pressure")

    assert parsed.value == pytest.approx(2.7)
    assert parsed.conditions == "Estimated"


@pytest.mark.unit
def test_pressure_condition_is_recorded():
    """A boiling point is only meaningful with the pressure it was taken at."""
    parsed = parse_value("100 °C at 760 mmHg", "Boiling Point")

    assert parsed.value == 100.0
    assert parsed.conditions is not None
    assert "760" in parsed.conditions


# --------------------------------------------------------------------------
# The heading
# --------------------------------------------------------------------------

@pytest.mark.unit
def test_heading_supplies_celsius_for_a_bare_number():
    """
    A melting point of "135" is 135 °C; depositors often omit the unit.

    Without the heading the number would be unitless and unusable.
    """
    assert parse_value("135", "Melting Point").unit == "°C"
    assert parse_value("135", "Boiling Point").value_si == pytest.approx(408.15)


@pytest.mark.unit
def test_heading_marks_a_dimensionless_quantity():
    """
    A logP of 1.19 is complete as it stands.

    Without the heading, "1.19" under a temperature heading and "1.19" under
    LogP would be indistinguishable, and one of them would get a wrong unit.
    """
    parsed = parse_value("1.19", "LogP")

    assert parsed.value == 1.19
    assert parsed.unit is None
    assert parsed.unit_si is None


@pytest.mark.unit
def test_labelled_value():
    """``"pKa = 3.49 at 25 °C"`` states the value after a label."""
    parsed = parse_value("pKa = 3.49 at 25 °C", "Dissociation Constants")

    assert parsed.value == 3.49
    assert parsed.temperature_c == 25.0
    assert parsed.unit is None


@pytest.mark.unit
def test_unit_stated_in_the_label():
    """
    ``"Vapor pressure, kPa at 20°C: 24"`` puts the unit before the number.

    The value is 24 kPa, and the 20 belongs to the condition — a shape that
    catches a parser reading left to right.
    """
    parsed = parse_value("Vapor pressure, kPa at 20°C: 24", "Vapor Pressure")

    assert parsed.value == 24.0
    assert parsed.unit == "kPa"
    assert parsed.value_si == pytest.approx(24000.0)
    assert parsed.temperature_c == 20.0


@pytest.mark.unit
@pytest.mark.parametrize("text,value,unit,si,celsius", [
    # Benzene's ICSC card: the unit in the label has digits in it.
    ("Solubility in water, g/100ml at 25 °C: 0.18", 0.18, "g/100mL", 1.8, 25.0),
    ("Solubility in water, g/100ml at 20 °C: 0.07 (very poor)", 0.07, "g/100mL", 0.7, 20.0),
    ("Solubility in water, g/100ml: 0.18", 0.18, "g/100mL", 1.8, None),
    ("Solubility in water, mg/100ml at 20 °C: 35", 35.0, "mg/100mL", 0.35, 20.0),
    ("Solubility in water, g/l at 20 °C: 1.8", 1.8, "g/L", 1.8, 20.0),
])
def test_unit_with_digits_stated_in_the_label(text, value, unit, si, celsius):
    """
    The ICSC cards write solubility per 100 mL, with the unit in the label.

    The label's tokens were read without digits, so ``g/100ml`` split into
    ``g/`` and ``ml`` and the value came back with no unit.
    """
    parsed = parse_value(text, "Solubility")

    assert parsed.value == value
    assert parsed.unit == unit
    assert parsed.value_si == pytest.approx(si)
    assert parsed.unit_si == "kg/m³"
    assert parsed.temperature_c == celsius


@pytest.mark.unit
def test_a_formula_in_the_label_is_not_a_unit():
    """Letting digits into label tokens must not make ``C6H6`` a unit."""
    parsed = parse_value("Solubility of C6H6 in water: 1.8", "Solubility")

    assert parsed.value == 1.8
    assert parsed.unit is None


@pytest.mark.unit
def test_heading_is_optional():
    """
    Passing no heading declines the hints rather than failing.

    The parser is usable on a string of unknown provenance.
    """
    parsed = parse_value("0.79 g/cm³")

    assert parsed.value == 0.79
    assert parsed.unit == "g/cm³"
    assert parse_value("135").unit is None


@pytest.mark.unit
def test_parsed_value_is_immutable():
    """It is a record of what a string said, so it does not get edited."""
    parsed = parse_value("135 °C", "Melting Point")

    with pytest.raises(Exception):
        parsed.value = 999


# --------------------------------------------------------------------------
# Henry's law constants (vpmodel F164, 2026-12-09)
# --------------------------------------------------------------------------

HENRY = "Henry's Law Constant"


@pytest.mark.unit
@pytest.mark.parametrize("text, value, unit, si", [
    # HSDB's spellings, each seen under the heading
    ("Henry's Law constant = 2.41X10-3 atm-cu m/mol at 20 °C", 2.41e-3, "atm·m³/mol", 244.19325),
    ("Henry's Law constant = 7.09X10-10 atm-cu m/mole 25 °C", 7.09e-10, "atm·m³/mol", 7.183943e-05),
    ("Henry's Law constant = 2.66X10-7 atm cu-m/mol at 20 °C", 2.66e-7, "atm·m³/mol", 2.695245e-02),
    ("Henry's Law constant = 3.33X10-9 atm-cu-m/mol at 25 °C", 3.33e-9, "atm·m³/mol", 3.374123e-04),
    ("Henry law constant = 3.29X10-23 cu m-atm/mol at 25 °C (estimated)", 3.29e-23, "atm·m³/mol", 3.333593e-18),
    ("Henry's Law constant = 1.61X10-3 atm cu-m\\mol at 25 °C", 1.61e-3, "atm·m³/mol", 163.13325),
    ("Henry's Law constant= 5.39X10-6 (atm-cu m)/mol at 25 °C /Estimated/", 5.39e-6, "atm·m³/mol", 0.546141750),
    ("Henry's Law constant = 1.5X10-7 atm-m cu/mol @ 25 °C /Estimated/", 1.5e-7, "atm·m³/mol", 0.0151987500),
    ("Henry's Law constant = 1.2X10-11 atm-cu m/moleat 25 °C", 1.2e-11, "atm·m³/mol", 1.21590e-06),
    ("Henry's Law constant = 5.1X10-6 Pa cu m/mol (5.03X10-11 atm cu m/mol) at 25 °C", 5.1e-6, "Pa·m³/mol", 5.1e-6),
    ("Henry's Law constant = 2.2X10 Pa-cu m/mole /2.2X10-8 atm-cu m/mol/ at pH 7", 22.0, "Pa·m³/mol", 22.0),
    ("Henry's Law constant: 9.61 mol/L atm (1.04X10-4 cu m atm/mol)", 9.61, "M/atm", 9.61 * 1000 / 101325),
])
def test_henry_units(text, value, unit, si):
    """
    Every spelling of a Henry's law unit, read as one.

    Before the rewrite the unit pattern stopped at the ``atm`` of
    ``atm-cu m/mol`` and reported the constant as a pressure: 653 of the 682
    statements under the heading came back as so many pascals.
    """
    parsed = parse_value(text, HENRY)

    assert parsed.value == pytest.approx(value)
    assert parsed.unit == unit
    assert parsed.value_si == pytest.approx(si, rel=1e-6)


@pytest.mark.unit
@pytest.mark.parametrize("text", [
    "Henry's Law constant = 9.70X10-2 atm-cu cm/mol at 25 °C",
    "Henry's Law constant = 2.8X10-5 Pa /2.1X10-7 atm-cu m/mol/ at 25 °C",
])
def test_henry_constant_is_never_a_pressure(text):
    """A garbled unit under the heading is reported, not converted to pascals."""
    parsed = parse_value(text, HENRY)

    assert parsed.unit_si is None
    assert parsed.value_si is None


@pytest.mark.unit
def test_henry_molality_scale_is_not_converted():
    parsed = parse_value("Henry's Law constant: 9.3X10-3 mol/kg-bar at 298.1 K", HENRY)

    assert parsed.unit == "mol/(kg·bar)"
    assert parsed.value_si is None
    assert parsed.temperature_c == pytest.approx(24.95)


@pytest.mark.unit
def test_unit_slashes_do_not_make_a_note():
    """``/mol (… atm·m³/`` is two units, not a ``/note/``."""
    parsed = parse_value(
        "Henry's Law constant = 5.1X10-6 Pa cu m/mol (5.03X10-11 atm cu m/mol) at 25 °C", HENRY)

    assert parsed.conditions is None


# --------------------------------------------------------------------------
# The pressure a boiling point was taken at
# --------------------------------------------------------------------------

MMHG = 133.322387415


@pytest.mark.unit
@pytest.mark.parametrize("text, value, unit, pressure_pa", [
    ("140 °C (20 mm Hg)", 140.0, "°C", 20 * MMHG),                 # JECFA
    ("-103.77 °C @760 [mm Hg]", -103.77, "°C", 760 * MMHG),         # PAC
    ("BP: 125 °C @ 2 MM HG", 125.0, "°C", 2 * MMHG),                # HSDB
    ("176 °F at 760 mmHg (NTP, 1992)", 176.0, "°F", 760 * MMHG),    # CAMEO
    ("at 101.3kPa: 80 °C", 80.0, "°C", 101300.0),                   # ICSC
    ("(749 mmHg) 217 °F", 217.0, "°F", 749 * MMHG),
    ("81 °C (20-21 mm Hg)", 81.0, "°C", 20.5 * MMHG),
    ("126-127 °C (< 1 mm Hg)", None, "°C", MMHG),
    ("Boiling point of saturated solution at 1.013 bar = 108.6 °C", 108.6, "°C", 101300.0),
    ("80.1 °C", 80.1, "°C", None),
])
def test_boiling_pressure(text, value, unit, pressure_pa):
    """The pressure is read as a condition, and its number is never the value."""
    parsed = parse_value(text, "Boiling Point")

    assert parsed.value == (pytest.approx(value) if value is not None else None)
    assert parsed.unit == unit
    assert parsed.pressure_pa == (pytest.approx(pressure_pa) if pressure_pa else None)


@pytest.mark.unit
def test_pressure_belongs_to_the_clause_of_the_value():
    """The normal boiling point first, then a reduced-pressure one."""
    parsed = parse_value("247 °C; 75 °C (0.5 mm Hg)", "Boiling Point")

    assert parsed.value == 247.0
    assert parsed.pressure_pa is None


@pytest.mark.unit
def test_millipascal_is_not_megapascal():
    assert parse_value("100.8 °C (3.7 mPa)", "Boiling Point").pressure_pa == pytest.approx(3.7e-3)
    assert parse_value("150 °C at 2 MPa", "Boiling Point").pressure_pa == pytest.approx(2e6)


@pytest.mark.unit
def test_a_pressure_heading_keeps_its_value():
    """Under a vapour-pressure heading the pressure is the value."""
    parsed = parse_value("(0.5 mm Hg) at 25 °C", "Vapor Pressure")

    assert parsed.value == 0.5
    assert parsed.unit == "mmHg"


@pytest.mark.unit
@pytest.mark.parametrize("text", ["83º", "83˚C", "83 ° C"])
def test_degree_sign_variants(text):
    parsed = parse_value(text, "Boiling Point")

    assert parsed.value == 83.0
    assert parsed.unit == "°C"


@pytest.mark.parametrize("text, value, pressure", [
    ("64 °C/0.075 mm Hg", 64.0, 0.075 * 133.322387415),
    ("220-270 °C/0.53 kPa", None, 530.0),
    ("181.6 °C 760 MM HG", 181.6, 101325.0),
    ("Decomp at bp 157-158 °C, 742 mm Hg", ..., 742 * 133.322387415),
])
def test_pressure_straight_after_the_temperature(text, value, pressure):
    v = parse_value(text, "Boiling Point")
    if value is not ...:
        assert v.value == value
    assert v.pressure_pa == pytest.approx(pressure)


# --------------------------------------------------------------------------
# Misread statements (opus_audit.md, P-1 to P-12)
# --------------------------------------------------------------------------

@pytest.mark.unit
@pytest.mark.parametrize("text, heading, value", [
    ("Relative density (water = 1): 0.79", "Density", 0.79),
    ("Relative density (water = 1): 1", "Density", 1.0),
    ("Relative vapor density  (air = 1): 5.5", "Vapor Density", 5.5),
    ("11.7 (Air = 1)", "Vapor Density", 11.7),
    ("1.695 (Air = 1.29)", "Vapor Density", 1.695),
    ("(AIR= 1) AT BOILING POINT OF CYCLOPENTADIENE 2.3", "Vapor Density", 2.3),
])
def test_reference_substance_is_not_the_density(text, heading, value):
    """P-1: ``(water = 1)`` says what the density is relative to."""
    assert parse_value(text, heading).value == value


@pytest.mark.unit
@pytest.mark.parametrize("text", ["Relative density (water = 1):", "(Air= 1)"])
def test_reference_substance_alone_is_no_value(text):
    assert not parse_value(text, "Density").is_numeric


@pytest.mark.unit
@pytest.mark.parametrize("text, heading, unit, si, unit_si", [
    ("0.013 mPa at 25 °C", "Vapor Pressure", "mPa", 1.3e-5, "Pa"),
    ("0.079 MPa at 77 °F", "Vapor Pressure", "MPa", 7.9e4, "Pa"),
    ("1.056 mPa-s", "Viscosity", "mPa·s", 1.056e-3, "Pa·s"),
    ("1.074 mPa*s at 20 °C", "Viscosity", "mPa·s", 1.074e-3, "Pa·s"),
    ("38 mPa-sec at 25 °C", "Viscosity", "mPa·s", 0.038, "Pa·s"),
    ("2.09X10-3 Pa-s at 317.65 deg K", "Viscosity", "Pa·s", 2.09e-3, "Pa·s"),
    ("21.29 uPa-sec at 300 K", "Viscosity", "µPa·s", 2.129e-5, "Pa·s"),
    ("Less than 133 Pascals at 20 °C", "Vapor Pressure", "Pa", 133.0, "Pa"),
])
def test_millipascal_value_is_not_megapascal(text, heading, unit, si, unit_si):
    """P-2: only case tells mPa from MPa, and they differ by 10^9."""
    parsed = parse_value(text, heading)

    assert parsed.unit == unit
    assert parsed.value_si == pytest.approx(si)
    assert parsed.unit_si == unit_si


@pytest.mark.unit
@pytest.mark.parametrize("unit", ["mpa", "MPA"])
def test_a_pascal_unit_of_unknown_case_is_not_converted(unit):
    parsed = parse_value(f"3 {unit}", "Vapor Pressure")

    assert parsed.value == 3.0
    assert parsed.value_si is None


@pytest.mark.unit
def test_a_pressure_is_not_a_viscosity():
    """``mPa`` under "Viscosity" is a garbled mPa·s: reported, not converted."""
    parsed = parse_value("0.00782 mPa", "Viscosity")

    assert (parsed.value, parsed.unit, parsed.value_si) == (0.00782, "mPa", None)


@pytest.mark.unit
@pytest.mark.parametrize("text, heading, value", [
    (".802 @ 20°C", "Density", 0.802),                                 # P-3
    ("-.35", "LogP", -0.35),
    ("log Kow = - 0.02", "LogP", -0.02),                               # P-7
    ("- 7 °C", "Flash Point", -7.0),
    ("0,44 mPa*s at 20 °C", "Viscosity", 0.44),                        # P-8
    ("66,4 °C", "Boiling Point", 66.4),
    ("O.44 mPa*s at 20 °C", "Viscosity", 0.44),                        # P-9
    ("2.5 x 10^-5 mm Hg at 25 °C", "Vapor Pressure", 2.5e-5),          # P-10
    ("2.5 × 10⁻⁵ mm Hg at 25 °C", "Vapor Pressure", 2.5e-5),
    ("8.5x10(-3) mmHg", "Vapor Pressure", 8.5e-3),
    ("4.0 x 10 (-2) mol/l, at pH 5.1 and 25 °C.", "Solubility", 4.0e-2),
    ("10^-5 mm Hg", "Vapor Pressure", 1e-5),
    ("Less than 10-5 mbar at 20 °C", "Vapor Pressure", 1e-5),
    ("In water, 4,600 mg/L", "Solubility", 4600.0),
    ("[n]D/20 1,380", "Refractive Index", 1.380),
    ("0.020 75 cP at 25 °C", "Viscosity", 0.02075),
    ("1.822 25 °C/4 °C", "Density", 1.822),
])
def test_number_notations(text, heading, value):
    assert parse_value(text, heading).value == pytest.approx(value)


@pytest.mark.unit
@pytest.mark.parametrize("text, heading, low, high, unit", [
    ("MP: 145-147 °C", "Melting Point", 145.0, 147.0, "°C"),
    ("Melting point: 275-280 °F", "Melting Point", 275.0, 280.0, "°F"),
    ("132 °C to 135 °C", "Melting Point", 132.0, 135.0, "°C"),
    ("BP: 186-8 °C @ 15 mm Hg", "Boiling Point", 186.0, 188.0, "°C"),
    ("Between 146 °C and 150 °C", "Melting Point", 146.0, 150.0, "°C"),
    ("Vapor pressure, kPa at 20 °C: 0.2-0.6", "Vapor Pressure", 0.2, 0.6, "kPa"),
    ("Between 7,0 and 9,0 (1 % aqueous solution)", "pH", 7.0, 9.0, None),
])
def test_labelled_range_keeps_both_ends(text, heading, low, high, unit):
    """P-4: the upper bound was lost, and the unit with it."""
    parsed = parse_value(text, heading)

    assert parsed.value is None
    assert (parsed.value_min, parsed.value_max, parsed.unit) == (low, high, unit)


@pytest.mark.unit
def test_pointer_to_hsdb_is_not_a_statement():
    """P-5."""
    parsed = parse_value("For more Solubility (Complete) data for NITROGLYCERIN (6 total), "
                         "please visit the HSDB record page.", "Solubility")

    assert not parsed.is_numeric
    assert parsed.qualitative is None


@pytest.mark.unit
@pytest.mark.parametrize("text, heading, unit, si", [
    ("28 mg/100 mL", "Solubility", "mg/100mL", 0.28),                  # P-6
    ("5.46 G/100 CC WATER", "Solubility", "g/100mL", 54.6),
    ("234 g/100 g water at 10 °C", "Solubility", "g/100g", None),
    ("1268.6 kg/cu m", "Density", "kg/m³", 1268.6),                    # P-12
    ("0.9941 g/cm cu at 20 °C", "Density", "g/cm³", 994.1),
    ("48.7 lb/cu ft", "Density", "lb/ft³", 780.0992),
    ("8.7 lb/gal", "Density", "lb/gal", 1042.4899),
    ("26.17 dynes/cm at 25 °C", "Surface Tension", "dyn/cm", 0.02617),
    ("0.018 lb/sq in at 210 °F", "Vapor Pressure", "psi", 124.1056),
])
def test_units_of_several_words(text, heading, unit, si):
    parsed = parse_value(text, heading)

    assert parsed.unit == unit
    assert parsed.value_si == (pytest.approx(si, rel=1e-6) if si else None)


@pytest.mark.unit
@pytest.mark.parametrize("text, heading", [
    ("None (EPA, 1998)", "Flash Point"),
    ("Not flammable. (USCG, 1999)", "Autoignition Temperature"),
    ("Decomposes (NTP, 1992)", "Boiling Point"),
    ("Negligible (NTP, 1992)", "Vapor Pressure"),
    ("Heavier than air (EPA, 1998) (Relative to Air)", "Vapor Density"),
])
def test_citation_year_is_not_a_value(text, heading):
    """P-11: "Not flammable" had a flash point near 2000 °C."""
    assert not parse_value(text, heading).is_numeric


@pytest.mark.unit
@pytest.mark.parametrize("text, heading, value, unit", [
    ("[ERG 2016] -14 °C", "Flash Point", -14.0, "°C"),
    ("54 °F (EPA, 1998)", "Flash Point", 54.0, "°F"),
    ("Approx 2000 °C", "Boiling Point", 2000.0, "°C"),
    ("1992 °C", "Melting Point", 1992.0, "°C"),
    ("1100C (2012F)", "Boiling Point", 1100.0, "°C"),
])
def test_values_next_to_or_like_a_year_are_kept(text, heading, value, unit):
    parsed = parse_value(text, heading)

    assert (parsed.value, parsed.unit) == (value, unit)


@pytest.mark.unit
@pytest.mark.parametrize("text, heading, process, low, high", [
    ("Decomposes at 261 °F (NTP, 1992)", "Boiling Point", "decomposition", 127.2222, 127.2222),
    # the same temperature on the other scale must not become the value
    ("Decomposes at 225°C (437°F)", "Melting Point", "decomposition", 225, 225),
    ("Decomposes at 118-119 °C", "Boiling Point", "decomposition", 118, 119),
    ("Decomposes above 482.0 °F (USCG, 1999)", "Boiling Point", "decomposition", 250, None),
    ("Decomposes <680 °F (NTP, 1992)", "Boiling Point", "decomposition", None, 360),
    ("No melting point; decomposes at >345 °C", "Melting Point", "decomposition", 345, None),
    ("Decomposes without melting at 550 °F (NTP, 1992)", "Melting Point", "decomposition", 287.7778, 287.7778),
    ("Decomposes below the boiling point at 260 °C", "Boiling Point", "decomposition", 260, 260),
    ("Decomposes at 75", "Melting Point", "decomposition", 75, 75),
    ("Sublimes at 135 °C", "Boiling Point", "sublimation", 135, 135),
])
def test_another_process_is_never_the_value(text, heading, process, low, high):
    """P-11: a decomposition temperature is not a boiling point."""
    parsed = parse_value(text, heading)

    assert not parsed.is_numeric
    assert parsed.temperature_c is None
    assert parsed.process == process
    assert parsed.process_min_c == (None if low is None else pytest.approx(low))
    assert parsed.process_max_c == (None if high is None else pytest.approx(high))


@pytest.mark.unit
def test_value_and_process_in_one_statement():
    parsed = parse_value("463.1 °F at 760 mmHg (Decomposes at 446 °F) (USCG, 1999)", "Boiling Point")

    assert (parsed.value, parsed.unit) == (463.1, "°F")
    assert (parsed.process, parsed.process_min_c) == ("decomposition", pytest.approx(230.0))


@pytest.mark.unit
@pytest.mark.parametrize("text, heading, value", [
    ("Boils at 100 °C", "Boiling Point", 100.0),
    ("Begins to melt at 183 °C with decomposition", "Melting Point", 183.0),
    ("AT 758 MM HG IT BOILS AT 193 °C WITH DECOMPOSITION", "Boiling Point", 193.0),
    ("Solidifies at -28 °C", "Melting Point", -28.0),
    ("218 °C (decomposes)", "Melting Point", 218.0),
    ("Decomposes at 100 °C", "Decomposition", 100.0),
    ("Melts with decomposition at 190 °C.", "Decomposition", 190.0),
    ("At about 825 °C it decomposes into calcium oxide", "Decomposition", 825.0),
])
def test_at_clause_can_be_the_value(text, heading, value):
    """The temperature after "at" is the value when the verb fits the heading."""
    parsed = parse_value(text, heading)

    assert parsed.value == value
    assert parsed.process is None
    assert parsed.temperature_c is None


@pytest.mark.unit
@pytest.mark.parametrize("text, heading", [
    ("Explodes at 205-215 °C", "Boiling Point"),
    ("When heated to decomposition it emits toxic fumes of Na2O.", "Decomposition"),
    ("DT50 1-7 days (pH 7), <1 hr (pH 9). Aqueous solns degraded by uv light.", "Decomposition"),
    ("May be heated to 200 °C for 72 hr without decomposition.", "Decomposition"),
    ("Miscible in n-hexane, 2-propanol, toluene", "Solubility"),
    ("Soluble in water ... forms sulfurous acid (H2SO3)", "Solubility"),
    ("Solubility in water, g/100ml at 20 °C: none", "Solubility"),
    ("Insoluble in water at 25 deg C", "Solubility"),
    ("No pKa evident in pH range 2-12", "Dissociation Constants"),
])
def test_numbers_that_are_not_the_value(text, heading):
    assert not parse_value(text, heading).is_numeric


@pytest.mark.unit
@pytest.mark.parametrize("text, heading, value", [
    ("MAX ABSORPTION: 260 NM (LOG E= 4.0); INDEX OF REFRACTION: 1.6358 @ 80 °C/D",
     "Refractive Index", 1.6358),
    ("MW: 299. pKa1 8.2; pKa2 11.3", "Dissociation Constants", 8.2),
    ("BP: 293 °C. Specific gravity: 0.950 at 20 °C/20 °C", "Boiling Point", 293.0),
    ("Specific gravity: 0.950 at 20 °C/20 °C. BP: 293 °C. FP: -10 °C", "Boiling Point", 293.0),
    ("pH of 0.5% aqueous solution = 5.3", "pH", 5.3),
    ("Kow = 1600 at 24 °C (log Kow = 3.20)", "LogP", 3.2),
])
def test_number_after_the_name_of_the_property(text, heading, value):
    """In a long statement the first number often belongs to another property."""
    assert parse_value(text, heading).value == value


@pytest.mark.unit
@pytest.mark.parametrize("text", ["135 C", "135C", "135 degrees C", "135 deg. C", "135 °C",
                                  "135 degrees Celsius", "135 Celsius", "275 degrees Fahrenheit"])
def test_celsius_spellings(text):
    assert parse_value(text, "Melting Point").value_si == pytest.approx(408.15)


@pytest.mark.unit
@pytest.mark.parametrize("text, heading, operator", [
    ("140 °C (< 1 mm Hg)", "Boiling Point", None),
    ("306 °F ; 258 °F for concentrations greater than 52%", "Boiling Point", None),
    ("Not less than 5,0 and not more than 8,5 (1 % colloidal solution)", "pH", ">="),
    ("Not more than 200 mPa.s", "Viscosity", "<="),
    (">/= 500 °C", "Autoignition Temperature", ">="),
    ("BELOW 80 °F", "Flash Point", "<"),
    ("Approximately 225 °C (decomposes)", "Boiling Point", "~"),
    ("Sold in America. 5 g/L", "Solubility", None),
])
def test_operator_belongs_to_the_value(text, heading, operator):
    assert parse_value(text, heading).operator == operator


@pytest.mark.unit
def test_measurement_temperature_belongs_to_the_value():
    """Not the first in the string, and not a decomposition temperature."""
    parsed = parse_value("Specific gravity: 1.334 at 25 °C/4 °C; VP: 5.3 mm Hg at 20 °C", "Vapor Pressure")
    assert (parsed.value, parsed.temperature_c) == (5.3, 20.0)

    parsed = parse_value("Density: 1.713; decomposes at 540 °C /Tetrahydrate/", "Density")
    assert (parsed.value, parsed.temperature_c) == (1.713, None)


@pytest.mark.unit
def test_measurement_temperature_range_is_its_midpoint():
    assert parse_value("1.6X10-7 mm Hg at 20-25 °C", "Vapor Pressure").temperature_c == 22.5


@pytest.mark.unit
def test_second_unit_of_a_vapour_pressure_is_not_a_condition():
    parsed = parse_value("0.5 mm Hg (67 Pa) at 25 °C", "Vapor Pressure")

    assert parsed.value == 0.5
    assert parsed.pressure_pa is None
    assert parsed.conditions is None
