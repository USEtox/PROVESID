"""
One parser for the free-text values PubChem's PUG-View returns.

PUG-View reports every experimental property as prose written by whoever
deposited it: ``"138-140 °C"``, ``"8.5X10-5 mm Hg at 25 °C"``,
``"greater than or equal to 100 mg/mL"``, ``"Vapor pressure, kPa at 20°C: 24"``.
A caller that wants to compare two compounds has to turn that back into numbers,
and doing it per call site is how PROVESID ended up with two parsers that
disagreed with each other.

This module holds the only one.
[`parse_value`][provesid.pubchemview_parse.parse_value] takes the string and
the heading it was found under, and returns a
[`ParsedValue`][provesid.pubchemview_parse.ParsedValue] carrying the number (or
the range), the unit as written, the same quantity in SI units, the temperature
the measurement was made at, and any comparison operator or qualitative term
that replaced the number.

Nothing here makes a network request, so it can be tested against real strings
without touching PubChem.

Examples:
    >>> parse_value("138-140 °C", "Melting Point")
    ParsedValue(text='138-140 °C', value=None, value_min=138.0, value_max=140.0, unit='°C', ...)
    >>> round(parse_value("8.5X10-5 mm Hg at 25 °C", "Vapor Pressure").value_si, 7)
    0.0113324
    >>> parse_value("Insoluble in water", "Solubility").qualitative
    'insoluble'
"""

import re
from dataclasses import dataclass
from typing import Dict, NamedTuple, Optional, Tuple


# ---------------------------------------------------------------------------
# Units
# ---------------------------------------------------------------------------

UNIT_ALIASES: Dict[str, str] = {
    # temperature. Single letters are handled by _clean_unit against a
    # whole-token pattern, never by this table: an entry for 'c' would turn the
    # leading letter of 'cP' into a temperature.
    '°c': '°C', 'degc': '°C', 'deg c': '°C', '˚c': '°C',
    '°f': '°F', 'degf': '°F', 'deg f': '°F',
    'kelvin': 'K',
    # pressure
    'mmhg': 'mmHg', 'mm hg': 'mmHg', 'torr': 'mmHg',
    # 'mpa' is deliberately absent: only case tells mPa from MPa, a factor of
    # 10^9, so CASED_UNITS holds them.
    'pa': 'Pa', 'kpa': 'kPa', 'hpa': 'hPa', 'pascal': 'Pa', 'pascals': 'Pa',
    'kilopascal': 'kPa', 'npa': 'nPa', 'upa': 'µPa', 'µpa': 'µPa', 'μpa': 'µPa',
    'atm': 'atm', 'bar': 'bar', 'mbar': 'mbar', 'millibar': 'mbar', 'psi': 'psi', 'psia': 'psi',
    # density
    'g/cm3': 'g/cm³', 'g/cm³': 'g/cm³', 'g/cu cm': 'g/cm³', 'g/cc': 'g/cm³',
    'gm/cm³': 'g/cm³', 'gm/cm3': 'g/cm³', 'gm/cc': 'g/cm³', 'gm/ml': 'g/mL',
    'g/ml': 'g/mL', 'kg/m3': 'kg/m³', 'kg/m³': 'kg/m³', 'kg/l': 'kg/L',
    'g/m³': 'g/m³', 'g/m3': 'g/m³', 'mg/m³': 'mg/m³', 'mg/m3': 'mg/m³',
    'ug/m³': 'µg/m³', 'µg/m³': 'µg/m³', 'μg/m³': 'µg/m³', 'ug/m3': 'µg/m³',
    'lb/ft³': 'lb/ft³', 'lbs/ft³': 'lb/ft³', 'lb/ft3': 'lb/ft³',
    'lb/gal': 'lb/gal', 'lbs/gal': 'lb/gal',
    # dynamic viscosity
    'cp': 'cP', 'mpa.s': 'mPa·s', 'mpa·s': 'mPa·s', 'mpa s': 'mPa·s',
    'pa.s': 'Pa·s', 'pa·s': 'Pa·s', 'pa s': 'Pa·s',
    'µpa·s': 'µPa·s', 'centipoise': 'cP', 'centipoises': 'cP', 'cps': 'cP',
    'poise': 'P', 'poises': 'P',
    # kinematic viscosity
    'cst': 'cSt', 'cs': 'cSt', 'centistoke': 'cSt', 'centistokes': 'cSt', 'mm2/s': 'mm²/s', 'mm²/s': 'mm²/s',
    'cm2/s': 'cm²/s', 'cm²/s': 'cm²/s', 'm2/s': 'm²/s',
    # mass concentration
    'g/l': 'g/L', 'mg/l': 'mg/L', 'ug/l': 'µg/L', 'μg/l': 'µg/L', 'µg/l': 'µg/L',
    'ng/l': 'ng/L', 'mg/ml': 'mg/mL', 'g/ml ': 'g/mL',
    'ug/ml': 'µg/mL', 'μg/ml': 'µg/mL', 'µg/ml': 'µg/mL',
    'ng/ml': 'ng/mL', 'mg/100ml': 'mg/100mL', 'g/100ml': 'g/100mL',
    'g/100g': 'g/100g', 'mg/100g': 'mg/100g',
    # amount concentration
    # 'M' for molar is deliberately absent: it is indistinguishable from
    # metres, from the M of a molecular weight, and from a stray capital in
    # prose, and mapping it cost more wrong answers than it fixed.
    'mol/l': 'mol/L', 'mmol/l': 'mmol/L',
    'µmol/l': 'µmol/L', 'umol/l': 'µmol/L',
    # composition
    '%': '%', '% w/w': '% w/w', '% v/v': '% v/v', 'ppm': 'ppm', 'ppb': 'ppb',
    # surface tension
    'dyn/cm': 'dyn/cm', 'dyne/cm': 'dyn/cm', 'dynes/cm': 'dyn/cm',
    'mn/m': 'mN/m', 'n/m': 'N/m', 'newtons/m': 'N/m', 'newtons/meter': 'N/m',
    # Henry's law constant. PubChem writes these a dozen ways ("atm-cu m/mole",
    # "atm cu-m/mol", "cu m atm/mol", "mol/L atm"); _normalise_text rewrites every
    # spelling to one of these first, because a pattern that met "atm-cu m/mol"
    # unrewritten would stop at "atm" and report a pressure.
    'atm·m³/mol': 'atm·m³/mol', 'pa·m³/mol': 'Pa·m³/mol', 'kpa·m³/mol': 'kPa·m³/mol',
    'm/atm': 'M/atm', 'mol/(kg·bar)': 'mol/(kg·bar)',
    'mol/(m³·pa)': 'mol/(m³·Pa)',
}
"""Spellings that mean the same unit, mapped to the one this module reports.
PubChem's depositors write the same unit half a dozen ways, and a caller
grouping by unit should not see ``mmHg``, ``mm Hg`` and ``torr`` as three
different things.
"""

CASED_UNITS: Dict[str, str] = {'mPa': 'mPa', 'MPa': 'MPa'}
"""Units that only their case tells apart, looked up before
[`UNIT_ALIASES`][provesid.pubchemview_parse.UNIT_ALIASES], which ignores case.
``mpa`` and ``MPA`` are neither: they are reported as written, with no SI value.
"""

UNIT_TO_SI: Dict[str, Tuple[str, float, float]] = {
    # temperature -> kelvin
    '°C': ('K', 1.0, 273.15),
    '°F': ('K', 5.0 / 9.0, 255.3722222222222),
    'K': ('K', 1.0, 0.0),
    # pressure -> pascal
    'Pa': ('Pa', 1.0, 0.0),
    'hPa': ('Pa', 100.0, 0.0),
    'kPa': ('Pa', 1000.0, 0.0),
    'MPa': ('Pa', 1e6, 0.0),
    'mPa': ('Pa', 1e-3, 0.0),
    'µPa': ('Pa', 1e-6, 0.0),
    'nPa': ('Pa', 1e-9, 0.0),
    'mmHg': ('Pa', 133.322387415, 0.0),
    'atm': ('Pa', 101325.0, 0.0),
    'bar': ('Pa', 1e5, 0.0),
    'mbar': ('Pa', 100.0, 0.0),
    'psi': ('Pa', 6894.757293168, 0.0),
    # density and mass concentration -> kg/m³ (1 g/L is exactly 1 kg/m³)
    'g/cm³': ('kg/m³', 1000.0, 0.0),
    'g/mL': ('kg/m³', 1000.0, 0.0),
    'kg/L': ('kg/m³', 1000.0, 0.0),
    'kg/m³': ('kg/m³', 1.0, 0.0),
    'lb/ft³': ('kg/m³', 16.018463373960142, 0.0),
    # the US gallon; HSDB and CAMEO are US sources
    'lb/gal': ('kg/m³', 119.82642731689663, 0.0),
    'g/m³': ('kg/m³', 1e-3, 0.0),
    'mg/m³': ('kg/m³', 1e-6, 0.0),
    'µg/m³': ('kg/m³', 1e-9, 0.0),
    'g/L': ('kg/m³', 1.0, 0.0),
    'mg/L': ('kg/m³', 1e-3, 0.0),
    'µg/L': ('kg/m³', 1e-6, 0.0),
    'ng/L': ('kg/m³', 1e-9, 0.0),
    'mg/mL': ('kg/m³', 1.0, 0.0),
    'µg/mL': ('kg/m³', 1e-3, 0.0),
    'ng/mL': ('kg/m³', 1e-6, 0.0),
    'g/100mL': ('kg/m³', 10.0, 0.0),
    'mg/100mL': ('kg/m³', 1e-2, 0.0),
    # amount concentration -> mol/m³
    'mol/L': ('mol/m³', 1000.0, 0.0),
    'mmol/L': ('mol/m³', 1.0, 0.0),
    'µmol/L': ('mol/m³', 1e-3, 0.0),
    # dynamic viscosity -> pascal second
    'cP': ('Pa·s', 1e-3, 0.0),
    'P': ('Pa·s', 0.1, 0.0),
    'µPa·s': ('Pa·s', 1e-6, 0.0),
    'mPa·s': ('Pa·s', 1e-3, 0.0),
    'Pa·s': ('Pa·s', 1.0, 0.0),
    # kinematic viscosity -> m²/s
    'cSt': ('m²/s', 1e-6, 0.0),
    'mm²/s': ('m²/s', 1e-6, 0.0),
    'cm²/s': ('m²/s', 1e-4, 0.0),
    'm²/s': ('m²/s', 1.0, 0.0),
    # surface tension -> newton per metre
    'dyn/cm': ('N/m', 1e-3, 0.0),
    'mN/m': ('N/m', 1e-3, 0.0),
    'N/m': ('N/m', 1.0, 0.0),
    # Henry's law constant, volatility form (H = p / c) -> Pa·m³/mol
    'atm·m³/mol': ('Pa·m³/mol', 101325.0, 0.0),
    'Pa·m³/mol': ('Pa·m³/mol', 1.0, 0.0),
    'kPa·m³/mol': ('Pa·m³/mol', 1000.0, 0.0),
    # Henry's law constant, solubility form (H_cp = c / p) -> mol/(m³·Pa). The two
    # forms are reciprocal; converting one into the other is the caller's step.
    'M/atm': ('mol/(m³·Pa)', 1000.0 / 101325.0, 0.0),
    'mol/(m³·Pa)': ('mol/(m³·Pa)', 1.0, 0.0),
}
"""Conversion of a reported unit to the SI unit this module reports alongside
it, as ``(si_unit, scale, offset)`` with ``si = value * scale + offset``.
The offset is what makes a temperature range need its ends converted
separately rather than scaled.

Deliberately absent: ``mol/(kg·bar)``, a Henry's law constant on the molality
scale, which equals the molar one only in dilute water; and ``%``, ``ppm``, ``ppb``
and the ``w/w`` and ``v/v`` variants. They are compositions, not concentrations, and turning one into
kg/m³ needs a density this module does not have. A guess there would be
worse than the honest ``None`` a caller can test for.
"""

CELSIUS_HEADINGS = (
    'melting point', 'boiling point', 'flash point', 'autoignition',
    'decomposition', 'freezing point', 'sublimation',
)
"""Headings whose bare numbers are degrees Celsius. PubChem's depositors often
leave the unit off a melting point, and a melting point without a unit is
not ambiguous in practice.
"""

DIMENSIONLESS_HEADINGS = (
    'logp', 'log p', 'kow', 'dissociation constant', 'ph', 'refractive index',
    'relative density', 'specific gravity', 'logs', 'pka',
)
"""Headings whose values are dimensionless, so that a bare number is a complete
answer rather than a value missing its unit.
"""

_HEADING_KINDS = (
    # (words in the heading, kind); the first match wins
    (('henry',), 'henry'),
    (('pressure',), 'pressure'),
    (('density', 'specific gravity'), 'density'),
    (('viscosity',), 'viscosity'),
    (('solubility',), 'solubility'),
    (('surface tension',), 'surface tension'),
    (('refractive index',), 'refractive index'),
    (('dissociation constant', 'pka'), 'pka'),
    (('logp', 'log p', 'kow'), 'logp'),
    (('boiling point',), 'boiling'),
    (('melting point', 'freezing point'), 'melting'),
    (('flash point',), 'flash'),
    (('autoignition',), 'autoignition'),
    (('decomposition',), 'decomposition'),
    (('sublimation',), 'sublimation'),
    (('ph',), 'ph'),
)

_TEMPERATURE_KINDS = ('boiling', 'melting', 'flash', 'autoignition',
                      'decomposition', 'sublimation')

_KIND_SI = {
    'henry': ('Pa·m³/mol', 'mol/(m³·Pa)'),
    'pressure': ('Pa',),
    'density': ('kg/m³', 'mol/m³'),
    'viscosity': ('Pa·s', 'm²/s'),
    'solubility': ('kg/m³', 'mol/m³'),
    'surface tension': ('N/m',),
    'refractive index': (), 'pka': (), 'logp': (), 'ph': (),
    **{kind: ('K',) for kind in _TEMPERATURE_KINDS},
}
"""The SI units a value can have under each kind of heading. A value in another
one is reported as written and not converted: ``0.00782 mPa`` under "Viscosity"
is a garbled mPa·s, and a Henry's law constant is never a pressure.
"""

_KIND_LABELS = {
    'henry': r"henry'?s? law constant",
    'pressure': r'vapou?r pressure|\bv\.?p\b\.?',
    'density': r'(?:relative (?:vapou?r )?|(?<!vapor )(?<!vapour )(?<!bulk ))density'
               r'|specific gravity|\bsp\.? gr\b\.?',
    'viscosity': r'viscosity',
    'surface tension': r'surface tension',
    'refractive index': r'ind(?:ex|ices) of refraction|(?:refractive|refraction) ind(?:ex|ices)'
                        r'|\[n\]\s*d?(?:\s*/?\s*\d+(?![\d.,]))?',
    'pka': r'\bpka?\s?\d?\b',
    'logp': r'\blog\s?(?:k\s?ow|p(?:ow)?)\b',
    'ph': r'\bph\b',
    'boiling': r'\bb\.?p\b\.?|\bboil(?:s|ing (?:point|range|temperature))?\b',
    'melting': r'\bm\.?p\b\.?|\bmelt(?:s|ing (?:point|range|temperature))?\b'
               r'|\bf\.?p\b\.?|\bfreez(?:es?|ing point)\b|\bsolidif\w+',
    'flash': r'\bf\.?p\b\.?|\bflash(?:es|[\s-]?point)',
    'autoignition': r'auto-?\s?ignition(?: temp\w*\.?)?|\bignit(?:es|ion temp\w*\.?)',
    'decomposition': r'\bdecompos\w*|\bdecomp?\b\.?|\bdec\b\.?',
    'sublimation': r'\bsublim\w*|\bsubl\b\.?',
}
"""How a statement names the property of its own heading. In a long statement
the number after the name is the value, not the molecular weight before it."""

_OTHER_TEMPERATURE_LABELS = (
    r'glass transition(?: temp\w*)?|critical temp\w*|transition point|triple point'
    r'|softens|darkens|azeotrope')
"""Temperatures that are not the value under any temperature heading."""

QUALITATIVE_TERMS = (
    'practically insoluble', 'very slightly soluble', 'slightly soluble',
    'sparingly soluble', 'freely soluble', 'very soluble', 'readily soluble',
    'miscible', 'immiscible', 'insoluble', 'soluble', 'negligible',
    'decomposes', 'stable', 'not applicable',
)
"""Words that stand in place of a number. PubChem records "insoluble" as often
as it records a solubility, and dropping the row loses the information that
somebody measured it and found it negligible.
"""

ICSC_SOLUBILITY_TERMS = ('very poor', 'poor', 'moderate', 'very good', 'good', 'none')
"""The International Chemical Safety Cards' words for water solubility, as in
``"Solubility in water: none"`` or ``"…, g/100ml at 20 °C: 0.25 (poor)"``.
``none``, ``poor`` and ``good`` are ordinary English, so unlike
[`QUALITATIVE_TERMS`][provesid.pubchemview_parse.QUALITATIVE_TERMS] they are
matched only in that shape, never anywhere in a string. The cards also use
``miscible`` and the pharmacopoeia's terms, which are in ``QUALITATIVE_TERMS``.
"""

_OPERATORS = (
    ('not less than', '>='), ('not more than', '<='), ('not greater than', '<='),
    ('greater than or equal to', '>='),
    ('less than or equal to', '<='),
    ('greater than', '>'), ('more than', '>'), ('above', '>'), ('over', '>'),
    ('less than', '<'), ('below', '<'),
    ('at least', '>='), ('at most', '<='),
    ('>=', '>='), ('<=', '<='), ('≥', '>='), ('≤', '<='),
    ('>', '>'), ('<', '<'),
    ('approximately', '~'), ('approx.', '~'), ('approx', '~'), ('about', '~'),
    ('circa', '~'), ('ca.', '~'), ('ca', '~'), ('~', '~'),
)
"""Comparison operators, longest spelling first so that "greater than or equal
to" is not read as "greater than".
"""


# ---------------------------------------------------------------------------
# The parsed value
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class ParsedValue:
    """
    A PUG-View value string turned into numbers, with the original kept.

    Attributes:
        text: The string exactly as PubChem returned it. Always populated, so
            nothing this parser fails to understand is ever lost.
        value: The single number the string reports, or None when it reports a
            range, a qualitative term, or nothing numeric at all.
        value_min: Low end of the reported quantity. For a single value this
            equals ``value``, so a numeric filter can use ``value_min`` and
            ``value_max`` without special-casing ranges.
        value_max: High end of the reported quantity.
        unit: The unit as PubChem wrote it, with the spelling normalised
            through [`UNIT_ALIASES`][provesid.pubchemview_parse.UNIT_ALIASES] —
            ``torr`` and ``mm Hg`` both report as ``mmHg``. None when the
            quantity is dimensionless or no unit was found.
        value_si: ``value`` expressed in
            [`unit_si`][provesid.pubchemview_parse.ParsedValue]. None when
            there is no single value, or when the unit has no unambiguous SI
            equivalent.
        value_min_si: ``value_min`` expressed in
            [`unit_si`][provesid.pubchemview_parse.ParsedValue].
        value_max_si: ``value_max`` expressed in
            [`unit_si`][provesid.pubchemview_parse.ParsedValue].
        unit_si: The SI unit the ``*_si`` fields are expressed in: ``K``,
            ``Pa``, ``kg/m³``, ``mol/m³``, ``Pa·s``, ``m²/s`` or ``N/m``. None
            for a dimensionless quantity and for units that cannot be converted
            without information the string does not carry — a percentage or a
            ppm needs a density to become a concentration.
        temperature_c: The temperature the measurement was made at, in degrees
            Celsius, read from an ``at 25 °C`` clause. This is a *condition*,
            not the value: for a melting point of ``138 °C`` the value is 138
            and this field is None, as it always is under a boiling, melting,
            flash or autoignition point. A range (``at 20-25 °C``) is given as
            its midpoint.
        operator: ``'>'``, ``'<'``, ``'>='``, ``'<='`` or ``'~'`` when the
            string bounds the quantity rather than stating it, as in
            ``"greater than 100 mg/mL"``. The bound itself is in ``value``.
            Read from the words right before the value, so the ``<`` of
            ``"140 °C (< 1 mm Hg)"`` is not attached to 140 °C.
        qualitative: The term that stood in place of a number, lowercased —
            ``'insoluble'``, ``'miscible'``, ``'negligible'``, or an ICSC
            word such as ``'poor'`` or ``'none'`` (the string, not None).
            Set whether or not a number was also found.
        conditions: Any remaining qualifying text, such as a pressure the
            measurement was made at or a ``/Estimated/`` note.
        pressure_pa: The pressure the measurement was made at, in pascal, read
            from ``at 10 mm Hg``, ``@760 [mm Hg]``, ``(20 mm Hg)`` or ICSC's
            ``at 101.3kPa: 80 °C``. A *condition*, as ``temperature_c`` is: a
            boiling point means the normal one only at about 101.3 kPa. Taken
            from the ``;``-separated clause that holds the value, so the
            ``0.5 mm Hg`` of ``"247 °C; 75 °C (0.5 mm Hg)"`` is not attached to
            247 °C. None when the clause states none, and under a pressure
            heading, where a pressure is the value.
        process: ``'decomposition'`` or ``'sublimation'`` when the string gives
            the temperature of that process under a heading for another one, as
            ``"Decomposes at 261 °F"`` does under "Boiling Point". That
            temperature is never the ``value``. When a string gives both, the
            decomposition is reported. None for ``"218 °C (decomposes)"``, where the number is still the melting point.
        process_min_c: Low end of the process temperature, in °C. Equal to
            ``process_max_c`` for a single temperature; None when the string
            gives only an upper bound.
        process_max_c: High end of the process temperature, in °C. None when
            the string gives only a lower bound (``"decomposes above 200 °C"``).

    Examples:
        >>> v = parse_value("2.47 cP at 20 °C", "Viscosity")
        >>> v.value, v.unit, round(v.value_si, 5), v.unit_si, v.temperature_c
        (2.47, 'cP', 0.00247, 'Pa·s', 20.0)
        >>> v = parse_value("Decomposes at 261 °C (NTP, 1992)", "Boiling Point")
        >>> v.value, v.process, v.process_min_c
        (None, 'decomposition', 261.0)
    """

    text: str
    value: Optional[float] = None
    value_min: Optional[float] = None
    value_max: Optional[float] = None
    unit: Optional[str] = None
    value_si: Optional[float] = None
    value_min_si: Optional[float] = None
    value_max_si: Optional[float] = None
    unit_si: Optional[str] = None
    temperature_c: Optional[float] = None
    operator: Optional[str] = None
    qualitative: Optional[str] = None
    conditions: Optional[str] = None
    pressure_pa: Optional[float] = None
    process: Optional[str] = None
    process_min_c: Optional[float] = None
    process_max_c: Optional[float] = None

    @property
    def is_numeric(self) -> bool:
        """
        Whether a number was recovered from the string.

        Returns:
            True when either a single value or a range was parsed.

        Examples:
            >>> parse_value("138-140 °C", "Melting Point").is_numeric
            True
            >>> parse_value("Insoluble in water", "Solubility").is_numeric
            False
        """
        return self.value is not None or self.value_min is not None

    @property
    def is_range(self) -> bool:
        """
        Whether the string reported a range rather than a single number.

        Returns:
            True when the two ends differ.

        Examples:
            >>> parse_value("138-140 °C", "Melting Point").is_range
            True
            >>> parse_value("135 °C", "Melting Point").is_range
            False
        """
        return (self.value is None and self.value_min is not None
                and self.value_max is not None)


# ---------------------------------------------------------------------------
# Parsing
# ---------------------------------------------------------------------------

_NUMBER = (r'(?<![A-Za-z0-9.,])(?<![A-Za-z0-9²³]/)(?<![A-Za-z]-)(?<!\d[+-])'
           r'[-+]?\d+(?:\.\d+)?(?:[Ee][+-]?\d+)?'
           r'(?!\d|\.\d|,\d+(?![\d.])|-\(?[A-Za-z]|\'|-\d+-)')
"""A number, including scientific notation. PubChem's ``X10`` notation is
rewritten to ``e`` before this is applied, so it need not be handled here.

A digit inside something else is not a number: the 6 of ``C6H6``, the 100 of
``g/100mL``, the locants of ``1,4-dioxane`` and ``2-chloroethyl``.
"""

_PLAIN_NUMBER = r'[-+]?\d+(?:\.\d+)?(?:[Ee][+-]?\d+)?'
"""A number where the text around it already shows that it is one: after ``at``,
or as the second end of a range."""

_TEMPERATURE_UNIT = r'(?-i:°\s*[CFK]\b|deg(?:rees?)?\s*[CF]\b|[CFK](?![A-Za-zµμ]))'
"""Temperature units, which are the only ones written as a single letter. The
lookahead is what stops the ``c`` of ``cP`` being read as Celsius, and case
counts even inside a pattern that ignores it.
"""

_KNOWN_UNIT_SPELLINGS = sorted(
    set(UNIT_ALIASES) | set(UNIT_ALIASES.values()) | set(UNIT_TO_SI),
    key=len, reverse=True)
"""Every spelling this module recognises, longest first so that ``g/cm³``
wins over ``g`` and ``mm Hg`` over ``mm``. Regex alternation is first-match,
not longest-match, so the ordering is what makes the pattern correct.
"""

_UNIT = (r'(?:' + _TEMPERATURE_UNIT + r'|(?:(?i:'
         + r'|'.join(re.escape(spelling) for spelling in _KNOWN_UNIT_SPELLINGS)
         # A known spelling has to end where the token ends, or the 'pa' of
         # 'parts' is read as pascals.
         + r'))(?![A-Za-zµμ])|[A-Za-zµμ%][A-Za-zµμ%0-9/·²³]{0,11})')
"""A unit token: a known spelling, or — so that an unrecognised unit is
still reported as written rather than dropped — a generic run of
unit-ish characters.
The known spellings match case-insensitively, so ``mm Hg``, ``MM HG`` and
``mmhg`` all resolve; the scoped flag keeps that leniency away from
_TEMPERATURE_UNIT, where a case-insensitive single ``c`` would start reading
stray letters as Celsius.
"""

_RANGE_SEPARATOR = r'\s*(?:\bto\b|\bbut\b|-|–|—)\s*'

_ERROR = r'(?:\s*±\s*\d+(?:\.\d+)?)?'
"""A stated uncertainty, ``135 ± 2 °C``. Skipped, so that the unit after it is
found."""

_KNOWN_UNIT = (r'(?:' + _TEMPERATURE_UNIT + r'|(?:(?i:'
               + r'|'.join(re.escape(spelling) for spelling in _KNOWN_UNIT_SPELLINGS)
               + r'))(?![A-Za-zµμ]))')
"""A unit this module knows, without `_UNIT`'s "any word" alternative."""

_BRACKET = r'\s*(?:\[\s*(?=' + _KNOWN_UNIT + r'))?'
"""The bracket of ``0.05 [mmHg]``, but not that of ``152-153 [malonate salt]``."""

_QUANTITY = (
    r'(?:(?P<low>' + _NUMBER + r')' + _ERROR + r'\s*\[?(?:' + _KNOWN_UNIT + r')?\]?'
    + _RANGE_SEPARATOR + r'(?P<bound>[<>])?\s*(?P<high>' + _PLAIN_NUMBER + r')(?![\d-])' + _ERROR
    + _BRACKET + r'(?P<range_unit>' + _UNIT + r')?'
    + r'|(?P<single>' + _NUMBER + r')' + _ERROR + _BRACKET + r'(?P<unit>' + _UNIT + r')?)')
"""A range or a single number, with its unit. The range comes first, because
``138-140`` also reads as a number followed by a negative one."""

_BETWEEN = re.compile(
    r'\bbetween\s+(?P<low>' + _NUMBER + r')\s*(?:' + _KNOWN_UNIT + r')?\s*(?:to|-)\s*(?P<high>'
    + _PLAIN_NUMBER + r')\s*(?P<range_unit>' + _UNIT + r')?', re.IGNORECASE)
"""``between 5.0 and 7.5``, after `_normalise_numbers` made the "and" a "to"."""

_TEMPERATURE_CLAUSE = re.compile(
    r'(?:(?<![A-Za-z])at|@)\s*(?:about|approx(?:imately|\.)?|ca\.?|[<>~])?\s*(' + _PLAIN_NUMBER
    + r')(?:\s*(?:°?[CFK])?\s*(?:to|-|–)\s*(' + _PLAIN_NUMBER + r'))?\s*°?\s*([CFK])\b',
    re.IGNORECASE)
"""``at 25 °C``, ``@ 25 C``, ``at 20-25 °C``."""

_TEMPERATURE_LABEL = re.compile(
    r'\(\s*(' + _PLAIN_NUMBER + r')()\s*°?\s*([CFK])\s*\)\s*:', re.IGNORECASE)
"""``(77 °F): 0.3%`` — a parenthesised temperature used as a label for the
value that follows. The trailing colon is what distinguishes it from a
parenthesised value such as ``(135 °C)``, so it is required.
"""

_TEMPERATURE_CONDITIONS = (_TEMPERATURE_CLAUSE, _TEMPERATURE_LABEL)
"""Both spellings of a temperature stated as a condition, tried in order."""

_ANY_TEMPERATURE = re.compile(
    r'(?:' + _PLAIN_NUMBER + r'\s*(?:to|-|–)\s*)?(?<![\d.])' + _PLAIN_NUMBER + r'\s*(?:°[CF]|K)\b')
"""Any temperature at all. Under a heading that is not one, it is a condition
however it is written: ``0.795 (20 °C/20 °C)``."""

_PH_CONDITION = re.compile(
    r'\bpH(?:\s+(?:ranges?|values?))?\s*(?:of|from|between|about|=|[<>]=?)?\s*' + _PLAIN_NUMBER
    + r'(?:\s*(?:to|-|–|and)\s*(?:pH\s*)?' + _PLAIN_NUMBER + r')?(?!\.?\d)', re.IGNORECASE)
"""``pH 5``, ``pH range 2-12``: a condition under every heading but "pH"."""

_SOLUTION = re.compile(
    r'(?<![\w.])\d+(?:\.\d+)?(?:\s*(?:-|to)\s*\d+(?:\.\d+)?)?\s*(?:(?:wt\.?\s*)?%|percent\b|(?-i:[NM])\b(?!/)'
    r'|molar\b|in\s+\d{2,}(?![.\d]|\s*%)|:\s?\d+(?![.\d]))'
    r'(?:\s*(?:wt|w|v|vol)/(?:wt|w|v|vol)\b)?', re.IGNORECASE)
"""How strong a solution was: ``1% soln``, ``0.1 N NaOH``, ``1 in 10``,
``66:34``. A condition wherever the value is not itself a composition."""

_SAME_TEMPERATURE = (r'(?:\s*[(/=]+\s*[<>~]?\s*' + _PLAIN_NUMBER + r'(?:\s*(?:to|-|–)\s*' + _PLAIN_NUMBER
                     + r')?\s*°[CF]\s*\)?)?')
"""The same temperature again on the other scale, as in ``261 °F (127 °C)``."""

_CITATION = re.compile(
    r'\(\s*[A-Z][^()\d]*(?:19|20)\d\d[a-z]?(?:\s*;\s*[A-Z][^()\d]*(?:19|20)\d\d[a-z]?)*\s*\)'
    r'|\[\s*[A-Z][^\[\]\d]*(?:19|20)\d\d[a-z]?\s*\]')
"""``(EPA, 1998)``, ``(NTP, 1992)``, ``[ERG 2016]``: a source and its year. The
year alone is not enough, since ``(2012 °F)`` is a temperature."""

_REFERENCE_SUBSTANCE = re.compile(
    r'\(?\s*\b(?:water|air|h2o)\s*=\s*1(?:\.\d+)?(?![\d.])(?:\s*(?=\))\))?', re.IGNORECASE)
"""``(water = 1)``, ``(air = 1.29)``: the reference of a relative density."""

_REDIRECT = re.compile(r'\s*for more\b', re.IGNORECASE)
"""``For more Solubility (Complete) data for … (6 total), please visit …``:
HSDB's pointer to its own page, not a statement."""

_PRESSURE_UNIT = r'mm\s?Hg|torr|[kKhHmM]?Pa|atm|m?bar|psi'
"""A pressure unit as a condition is written. Matched without regard to case
(``MM HG``), except that ``mPa`` and ``MPa`` keep theirs: see
[`_pressure_to_pa`][provesid.pubchemview_parse._pressure_to_pa]."""

_PRESSURE_NUMBER = (r'(?:[<>]=?\s*)?(' + _PLAIN_NUMBER + r')(?:\s*(?:-|–|to)\s*('
                    + _PLAIN_NUMBER + r'))?')
"""A pressure, a bound on one (``< 1 mm Hg``) or a range (``1-2 mm Hg``); a
range is read as its midpoint, a bound as its number."""

_PRESSURE_CLAUSE = re.compile(
    r'(?:\b(?:at|under)\b|@)\s*\(?\s*' + _PRESSURE_NUMBER + r'\s*\[?\s*(' + _PRESSURE_UNIT
    + r')\s*\]?(?![A-Za-z·/²³])', re.IGNORECASE)
"""A pressure stated as a condition rather than as the value: ``at 10 mm Hg``,
``@760 [mm Hg]`` (the PAC database's form), ``at 101.3kPa:`` (ICSC's). The
lookahead keeps the ``atm`` of a Henry's law unit, ``atm·m³/mol``, out."""

_PRESSURE_PAREN = re.compile(
    r'\(\s*' + _PRESSURE_NUMBER + r'\s*(' + _PRESSURE_UNIT + r')\s*\)', re.IGNORECASE)
"""A parenthesised pressure: ``140 °C (20 mm Hg)``, JECFA's form, and
``(749 mmHg) 217 °F``. The closing bracket right after the unit is what keeps
``(1.04e-4 atm·m³/mol)`` out."""

_PRESSURE_AFTER_T = re.compile(
    r'(?<=°[CFK])\s*[/,]?\s*' + _PRESSURE_NUMBER + r'\s*(' + _PRESSURE_UNIT
    + r')(?![A-Za-z·/²³])', re.IGNORECASE)
"""A pressure written straight after the temperature: ``64 °C/0.075 mm Hg``
(HSDB), ``181.6 °C 760 MM HG``, ``157-158 °C, 742 mm Hg``."""

_PRESSURES = (_PRESSURE_CLAUSE, _PRESSURE_PAREN, _PRESSURE_AFTER_T)

_PRESSURE_TO_PA = {
    'mmhg': 133.322387415, 'mm hg': 133.322387415, 'torr': 133.322387415,
    'pa': 1.0, 'hpa': 100.0, 'kpa': 1000.0, 'atm': 101325.0, 'bar': 1e5,
    'mbar': 100.0, 'psi': 6894.757293168,
}

_SLASH_NOTE = re.compile(r'(?:(?<=\s)|^)/([^/]{2,60})/(?=\s|$|[.,;)])')
"""``/Estimated/``, ``/from tables/`` — PubChem's own convention for a note.
The note opens after a space (or at the start) and closes before one, so the
slashes of two units, ``atm·m³/mol (5.03e-11 atm·m³/mol)``, do not make one."""


_VOLUME = r'(?:cu\.?[\s-]*m(?:eter|etre)?|m[\s-]*cu|m3|m³)\)?'
_PER_MOLE = r'\s*[/\\]\s*mol(?:es?)?(?:(?=at\b)|\b)'
_HENRY_SPELLINGS = (
    # atm-cu m/mole, atm cu-m/mol, atm-m3/mol, atm*m3/mol
    (re.compile(r'\(?\batm(?:osphere)?s?[\s\-·*.]*' + _VOLUME + _PER_MOLE, re.I), 'atm·m³/mol'),
    # cu m atm/mol, cu m-atm/mol, m3 atm/mol
    (re.compile(r'\b' + _VOLUME + r'[\s\-·*.]*atm' + _PER_MOLE, re.I), 'atm·m³/mol'),
    # Pa-cu m/mol, Pa m3/mol, kPa·m3/mol (case kept: "mPa" is not "MPa")
    (re.compile(r'\b(k?Pa)[\s\-·*.]*' + _VOLUME + _PER_MOLE), r'\1·m³/mol'),
    (re.compile(r'\b' + _VOLUME + r'[\s\-·*.]*(k?Pa)' + _PER_MOLE), r'\1·m³/mol'),
    # mol/L atm, mol/(L atm), moles/liter-atm, M/atm
    (re.compile(r'\bmol(?:e|es)?\s*/\s*\(?\s*(?:L|l|dm3|dm³|liter|litre)[\s\-·*.]*atm\s*\)?',
                re.I), 'M/atm'),
    (re.compile(r'\bM\s*/\s*atm\b'), 'M/atm'),
    # mol/(m3*Pa), mol/m3 Pa
    (re.compile(r'\bmol(?:e|es)?\s*/\s*\(?\s*(?:m3|m³)[\s\-·*.]*Pa\b\s*\)?'), 'mol/(m³·Pa)'),
    # mol/kg-bar, mol/(kg bar)
    (re.compile(r'\bmol(?:e|es)?\s*/\s*\(?\s*kg[\s\-·*.]*bar\s*\)?', re.I), 'mol/(kg·bar)'),
)
"""Spellings of the Henry's-law units, each rewritten to the one
[`UNIT_ALIASES`][provesid.pubchemview_parse.UNIT_ALIASES] knows. They are
rewritten in the text rather than listed as aliases because the unit pattern
cannot see them whole: given ``atm-cu m/mole`` it stops at ``atm``, which is a
unit too, and a Henry's law constant came out as a pressure (653 of the 682
statements PubChem held under "Henry's Law Constant", 2026-12-09)."""


def _normalise_henry_units(text: str) -> str:
    """
    Rewrite every spelling of a Henry's-law unit to its canonical form.

    Args:
        text: Value string.

    Returns:
        The string with ``atm-cu m/mole`` and its variants as ``atm·m³/mol``,
        the pascal forms as ``Pa·m³/mol`` or ``kPa·m³/mol``, the solubility
        form as ``M/atm`` and the molality form as ``mol/(kg·bar)``.

    Examples:
        >>> _normalise_henry_units("2.41e-3 atm-cu m/mole at 20 °C")
        '2.41e-3 atm·m³/mol at 20 °C'
        >>> _normalise_henry_units("9.61 mol/L atm")
        '9.61 M/atm'
    """
    for pattern, canonical in _HENRY_SPELLINGS:
        text = pattern.sub(canonical, text)
    # "atm-cu m/moleat 25 °C": the unit then needs its space back.
    return re.sub(r'(m³/mol)(?=[A-Za-z])', r'\1 ', text)


def _pressure_to_pa(number: float, unit: str) -> Optional[float]:
    """
    A pressure in pascal.

    Args:
        number: The pressure as written.
        unit: Its unit as written. Case is ignored except between ``mPa``
            (millipascal) and ``MPa`` (megapascal), which only case tells apart.

    Returns:
        The pressure in Pa, or None for a unit not in the table, ``mpa`` and
        ``MPA`` included.
    """
    if unit in CASED_UNITS:
        return _to_si(number, unit)
    scale = _PRESSURE_TO_PA.get(re.sub(r'\s+', ' ', unit.lower()))
    return None if scale is None else number * scale


def _find_pressure_pa(text: str) -> Optional[float]:
    """
    Read the pressure a measurement was made at, in pascal.

    Only the first ``;``-separated clause that holds a number is read, since
    that is the clause the value comes from: ``"247 °C; 75 °C (0.5 mm Hg)"``
    states a normal boiling point, then a reduced-pressure one.

    Args:
        text: Value string, normalised.

    Returns:
        The pressure in Pa, or None when the clause states none.
    """
    clauses = [c for c in text.split(';') if re.search(r'\d', c)]
    if not clauses:
        return None
    clause = clauses[0]
    found = [m for pattern in _PRESSURES for m in [pattern.search(clause)] if m]
    if not found:
        return None
    first = min(found, key=lambda m: m.start())
    low = float(first.group(1))
    high = float(first.group(2)) if first.group(2) else low
    return _pressure_to_pa((low + high) / 2.0, first.group(3))


_SUPERSCRIPTS = str.maketrans('⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻', '0123456789+-')

_UNIT_SPELLINGS = (
    # 25 deg C, 135 degrees C, 135C, 1100 °K. A bare lower-case letter is not one.
    # "def F" and "dec F" are HSDB's typing errors for it.
    (re.compile(r'(?<=\d)\s*(?:°\s*|/?de[gcf](?:rees?)?\.?/?\s*)([CF])(?:elsius|ahrenheit)?\b', re.I),
     lambda m: ' °' + m.group(1).upper()),
    (re.compile(r'(?<=\d)\s*(C)elsius\b|(?<=\d)\s*(F)ahrenheit\b', re.I),
     lambda m: ' °' + (m.group(1) or m.group(2)).upper()),
    (re.compile(r'(?<=\d)\s*(?:°\s*|deg(?:rees?)?\b\.?\s*)K\b', re.I), ' K'),
    (re.compile(r"(?<=\d)\s*([CF])\b(?![-'(])"), r' °\1'),
    # mPa-s, mPa*s, mPa.sec, Pa-sec. No statement means megapascal seconds.
    (re.compile(r'\bmPa[\s.·*-]*s(?:ec)?\b', re.I), 'mPa·s'),
    (re.compile(r'\b[uµμ]Pa[\s.·*-]*s(?:ec)?\b', re.I), 'µPa·s'),
    (re.compile(r'\b(?:Pa[\s.·*-]*|pascal[\s.·*-]+)s(?:ec(?:onds?)?)?\b', re.I), 'Pa·s'),
    # g/100 mL, G/100 CC, g/100 cu cm, g/100 g
    (re.compile(r'/\s*100\s*(?:mls?|cc|cu\.?\s*cm)\b', re.I), '/100mL'),
    (re.compile(r'/\s*100\s*gm?\b', re.I), '/100g'),
    # g/cu cm, kg/cu m, lb/cu ft; "g/cm cu" is the same
    (re.compile(r'/\s*(?:cu\.?[\s-]*cm|cm[\s-]*cu)(?:\b|(?=at\b))', re.I), '/cm³'),
    (re.compile(r'/\s*cu\.?[\s-]*m(?:eter)?\b', re.I), '/m³'),
    (re.compile(r'/\s*cu\.?[\s-]*(?:ft|foot)\b', re.I), '/ft³'),
    (re.compile(r'\blbs?\s*/\s*sq\.?\s*in(?:ch)?\b\.?', re.I), 'psi'),
)
"""Units written with a space, a hyphen or a word inside, each rewritten to a
spelling the unit pattern can see whole. ``kg/cu m`` was cut to ``kg/cu``."""


def _normalise_numbers(text: str) -> str:
    """
    Rewrite the ways PubChem's depositors write a number to one.

    Args:
        text: Value string.

    Returns:
        The string with exponents as ``e-5``, a decimal point in every decimal
        fraction, a digit before it, and no thousands separators.

    Examples:
        >>> _normalise_numbers("2.5 × 10⁻⁵ mm Hg")
        '2.5e-5 mm Hg'
        >>> _normalise_numbers(".802; O.44; 0,44; 4,600; = - 0.02")
        '0.802; 0.44; 0.44; 4600; = -0.02'
        >>> _normalise_numbers("1,4-dioxane")
        '1,4-dioxane'
    """
    text = re.sub(r'(?<=10)[⁺⁻]?[⁰¹²³⁴⁵⁶⁷⁸⁹]+',
                  lambda m: '^' + m.group(0).translate(_SUPERSCRIPTS), text)
    text = re.sub(r'\+\s?(?:/|or)?\s?-(?=\s*\d)', '±', text)
    # O.44, .802, "3 .203", "= - 0.02"
    text = re.sub(r'(?<![A-Za-z0-9])[Oo]\.(?=\d)', '0.', text)
    text = re.sub(r'(?<=\d)\s\.(?=\d)', '.', text)
    text = re.sub(r'(?:(?<=^)|(?<=[\s(\[<>=~:+@/-]))\.(?=\d)', '0.', text)
    text = re.sub(r'((?:^|[=:])\s*)-\s+(?=\d)', r'\1-', text)
    # The SI's digit groups: "0.020 75 cP", "2 500 mg".
    text = re.sub(r'(?<=\d\.\d{3}) (?=\d{1,3}\s(?!\s*°))', '', text)
    text = re.sub(r'(?<![\d.,-])([1-9]\d?) (?=\d{3} ?(?:k?gm?|mg|mPa|cP)\b)', r'\1', text)
    # Thousands separators: "In water, 4,600 mg/L" is one number, not two.
    # Only a comma between a digit and exactly three digits qualifies, so the
    # comma after "water" is left alone.
    text = re.sub(r'(?<![\d.,])0,(?=\d)', '0.', text)
    while re.search(r'\d,\d{3}(?!\d)', text):
        text = re.sub(r'(\d),(\d{3})(?!\d)', r'\1\2', text)
    # A decimal comma, "between 7,0 and 9,0", but not the locants of
    # "2,4-D", "1,3,4-", "1,2 dichloro" or "2,4:20%".
    text = re.sub(r"(?<![\d.,A-Za-z(])(\d{1,3}),(\d{1,2})(?![\d,.:']|\s?-\s?\(?[A-Za-z]|\s*[A-Z]{2}"
                  r"|\s*(?:di|tri|tetra|chlor|brom|methyl))", r'\1.\2', text)
    # 8.5X10-5, 8.5 x 10^-5, 8.5x10(-5), 8.5 x 10 +3 -> 8.5e-5, 8.5e+3
    text = re.sub(r'(\d)\s*[Xx×*·]\s*10\s*(?:\^|\*\*)?\s*(?:\(\s*([+-]?\d+)\s*\)|([+–-]?)\s?(\d+))',
                  lambda m: f"{m.group(1)}e" + (m.group(2) or m.group(3).replace('–', '-') + m.group(4)),
                  text)
    # 2.2X10 with no exponent is 2.2e1.
    text = re.sub(r'(\d)\s*[Xx×]\s*10(?![\d.])', r'\1e1', text)
    # </= and >/=
    text = re.sub(r'([<>])\s*/\s*=', r'\1=', text)
    # "between 500 and 530" is "between 500 to 530"
    text = re.sub(r'(?<=between)(\s+[-+]?\d[\d.eE+-]*\s*(?:°?\s*[CFK]\b)?\s*)(?:and|&)(?=\s*[-+]?\d)', r'\1to', text,
                  flags=re.IGNORECASE)
    # 10^-5 alone; and "10-5 mbar", which no depositor means as a range.
    text = re.sub(r'(?<![\w.])10\s*\^\s*\(?([+-]?\d+)\)?', r'1e\1', text)
    text = re.sub(r'(?<![\w.-])10-(\d)(?=\s*(?:mbar|mm\s?Hg|torr|[mk]?Pa|atm)\b)', r'1e-\1', text)
    return re.sub(r'(\d)\s*[Ee]\s?([+-])\s?(\d)', r'\1e\2\3', text)


def _normalise_text(text: str) -> str:
    """
    Rewrite the notations that would otherwise need their own pattern.

    Numbers go through `_normalise_numbers`; units written with a space or a
    hyphen inside become one token, non-breaking spaces become spaces, and
    unicode minus signs become ASCII hyphens. Doing this once here is what keeps
    the pattern list below short.

    Args:
        text: Raw value string.

    Returns:
        The string with equivalent notations unified.
    """
    text = text.replace('\u00a0', ' ').replace('−', '-').replace('‐', '-').replace('‑', '-')
    # The masculine ordinal and the ring above stand in for the degree sign
    # (JECFA's "80º", "80˚C").
    text = re.sub(r'[º˚]', '°', text)
    # What is left of a paragraph tag in the EU's records: "/p>Not less than 5".
    text = re.sub(r'(?:^|(?<=[\s:<]))/?p>', ' ', text)
    text = _normalise_numbers(text)
    text = re.sub(r'(?<=m)\^(?=[23]\b)', '', text)
    text = _normalise_henry_units(text)
    for pattern, canonical in _UNIT_SPELLINGS:
        text = pattern.sub(canonical, text)
    return text.strip()


def _clean_unit(raw: Optional[str]) -> Optional[str]:
    """
    Normalise a captured unit token, or reject it.

    Args:
        raw: The text captured where a unit was expected.

    Returns:
        The normalised unit, or None when the token was empty or is one of the
        English words that a permissive pattern captures instead of a unit.
    """
    if not raw:
        return None
    whole = re.sub(r'\s+', ' ', raw).strip()
    if whole in CASED_UNITS:
        return CASED_UNITS[whole]
    if whole.lower() in UNIT_ALIASES:
        # Before the brackets are stripped: "mol/(kg·bar)" ends in one.
        return UNIT_ALIASES[whole.lower()]
    token = whole.strip(' .,;:()[]')
    if not token:
        return None

    # A permissive unit pattern will happily capture the next word of a
    # sentence; these are the ones that actually turn up.
    if token.lower() in {
        'at', 'in', 'on', 'to', 'from', 'with', 'and', 'or', 'of', 'per',
        'approx', 'ca', 'about', 'above', 'below', 'water', 'ethanol', 'air',
        'deg', 'degree', 'degrees', 'wt', 'vol', 'parts', 'times',
        'but', 'for', 'ph', 'also', 'by', 'as', 'when', 'is', 'was', 'if',
    }:
        return None

    return CASED_UNITS.get(token) or UNIT_ALIASES.get(token.lower(), token)


def _to_si(value: Optional[float], unit: Optional[str]) -> Optional[float]:
    """
    Convert one number to the SI unit for its quantity.

    Args:
        value: The number, or None.
        unit: The normalised unit, or None.

    Returns:
        The converted number, or None when either input is None or the unit has
        no unambiguous SI equivalent.
    """
    if value is None or unit is None:
        return None
    conversion = UNIT_TO_SI.get(unit)
    if conversion is None:
        return None
    _, scale, offset = conversion
    return value * scale + offset


def _heading_unit(heading: Optional[str]) -> Optional[str]:
    """
    The unit a bare number carries by virtue of the heading it appears under.

    Args:
        heading: The PUG-View section heading, e.g. ``"Melting Point"``.

    Returns:
        ``'°C'`` for the temperature headings, None otherwise — including for
        the dimensionless headings, where None is the correct unit rather than
        a missing one.
    """
    if not heading:
        return None
    lowered = heading.lower()
    if any(name in lowered for name in DIMENSIONLESS_HEADINGS):
        return None
    if any(name in lowered for name in CELSIUS_HEADINGS):
        return '°C'
    return None


def _heading_kind(heading: Optional[str]) -> Optional[str]:
    """
    Which property a heading is about.

    Args:
        heading: The PUG-View section heading, e.g. ``"Vapor Pressure"``.

    Returns:
        A key of ``_KIND_SI``, or None for a heading that is not listed, which
        is then parsed without assuming anything about the value.
    """
    lowered = (heading or '').lower()
    for names, kind in _HEADING_KINDS:
        if any(name in lowered for name in names):
            # "ph" is also part of other words.
            return kind if kind != 'ph' or lowered == 'ph' else None
    return None


_ICSC_SOLUBILITY = re.compile(
    r'solubility in water\b[^:]*:\s*(?:' + _NUMBER + r'\s*)?\(?\s*('
    + '|'.join(re.escape(term) for term in ICSC_SOLUBILITY_TERMS)
    + r')\s*\)?\s*$')
"""An ICSC water-solubility value that is, or ends in, one of its words:
``solubility in water: none`` or ``solubility in water, g/100ml: 0.25
(poor)``, lowercased. Anchored at both ends, so a word inside a longer
sentence is not taken.
"""


def _find_qualitative(text: str) -> Optional[str]:
    """
    Find the qualitative term a value string uses in place of a number.

    Args:
        text: Value string.

    Returns:
        The matched term, lowercased, or None. The longest spelling wins, so
        ``"practically insoluble"`` is not reported as ``"soluble"``. An
        [`ICSC_SOLUBILITY_TERMS`][provesid.pubchemview_parse.ICSC_SOLUBILITY_TERMS]
        word counts only as the whole ICSC value.
    """
    lowered = text.lower()
    for term in QUALITATIVE_TERMS:
        if re.search(r'\b' + re.escape(term) + r'\b', lowered):
            return term
    icsc = _ICSC_SOLUBILITY.match(lowered)
    if icsc:
        return icsc.group(1)
    return None


_OPERATOR_BEFORE = re.compile(
    r'(' + '|'.join((r'(?<![A-Za-z])' if spelling[0].isalpha() else '') + re.escape(spelling)
                    for spelling, _ in _OPERATORS) + r')\s*(?:about\s*)?[(\[]?\s*$', re.IGNORECASE)
"""A comparison operator as the last words before a number."""


def _blank(match: 're.Match') -> str:
    """Replace a match with as many spaces, so that positions stay the same."""
    return ' ' * len(match.group(0))


def _find_operator(before: str, after: str = '') -> Optional[str]:
    """
    Find the comparison operator that bounds a value.

    Args:
        before: The text up to the value. Only its last words are read, so an
            operator on another number in the string is not taken.
        after: The text following the value and its unit, where only
            ``approximately`` is looked for (``"392 °F approximately"``).

    Returns:
        One of ``'>'``, ``'<'``, ``'>='``, ``'<='``, ``'~'``, or None.
    """
    match = _OPERATOR_BEFORE.search(before)
    if match:
        return dict(_OPERATORS)[match.group(1).lower()]
    return '~' if re.match(r'\s*\(?approx', after, re.IGNORECASE) else None


def _to_celsius(number: float, scale: str) -> float:
    """
    Convert a temperature to degrees Celsius.

    Args:
        number: The temperature as written.
        scale: ``'C'``, ``'F'`` or ``'K'``, with or without a degree sign.

    Returns:
        The temperature in °C.
    """
    if scale.endswith('F'):
        return (number - 32.0) * 5.0 / 9.0
    if scale.endswith('K'):
        return number - 273.15
    return number


def _find_temperature_c(text: str) -> Optional[float]:
    """
    Read the temperature a measurement was made at, in degrees Celsius.

    Args:
        text: Value string.

    Returns:
        The temperature in °C, or None when the string states no condition.
        Fahrenheit and kelvin conditions are converted, so the field is
        comparable across records.
    """
    match = None
    for pattern in _TEMPERATURE_CONDITIONS:
        match = pattern.search(text)
        if match:
            break
    if not match:
        return None
    number = float(match.group(1))
    if match.group(2):
        number = (number + float(match.group(2))) / 2.0
    return _to_celsius(number, match.group(3).upper())


def _find_conditions(text: str, kind: Optional[str] = None) -> Optional[str]:
    """
    Collect the qualifying text that is neither the value nor the temperature.

    The temperature is reported separately, in
    [`ParsedValue.temperature_c`][provesid.pubchemview_parse.ParsedValue], so
    it is not repeated here. A pressure is given here as written, besides its
    number in ``pressure_pa``.

    Args:
        text: Value string.
        kind: What the heading is about. Under a pressure heading a pressure is
            the value, or the value in a second unit, and not a condition.

    Returns:
        The conditions joined with ``"; "``, or None when there are none.
    """
    parts = []

    found = [m for pattern in _PRESSURES for m in [pattern.search(text)] if m]
    if found and kind != 'pressure':
        pressure = min(found, key=lambda m: m.start())
        parts.append(pressure.group(0).strip(' ()@/,').removeprefix('at ').strip())

    parts.extend(note.strip() for note in _SLASH_NOTE.findall(text))

    return '; '.join(parts) if parts else None


class _Found(NamedTuple):
    """A number found in a string: its two ends, equal for a single number, its
    unit, the operator that bounds it, and where it stands."""

    low: float
    high: float
    unit: Optional[str]
    operator: Optional[str]
    start: int
    end: int


def _read(match: 're.Match', kind: Optional[str]) -> _Found:
    """
    Turn a match of ``_QUANTITY`` or ``_BETWEEN`` into numbers.

    Args:
        match: The match. The text before it is searched for an operator.
        kind: What the heading is about.

    Returns:
        The number or range. A range written high end first is turned round, and
        the abbreviated ``186-8 °C`` is 186 to 188 under a temperature heading.
    """
    groups = match.groupdict()
    unit = _clean_unit(groups['range_unit'] or groups.get('unit'))
    start, end = match.start('low' if groups['low'] else 'single'), match.end()
    operator = _find_operator(match.string[:start], match.string[end:])
    if not groups['low']:
        number = float(groups['single'])
        return _Found(number, number, unit, operator, start, end)

    low, high = groups['low'], groups['high']
    if kind in _TEMPERATURE_KINDS and float(high) < float(low):
        missing = len(low.split('.')[0]) - len(high.split('.')[0])
        if (low[0].isdigit() and high[0].isdigit() and missing > 0
                and ('.' in low or '.' not in high)):
            completed = low[:missing] + high
            high = completed if float(completed) > float(low) else high
    operator = operator or groups.get('bound')
    ends = sorted((float(low), float(high)))
    return _Found(ends[0], ends[1], unit, operator, start, end)


_STRENGTHS = ('%', 'wt%', 'N', 'M', 'molar', 'MOLAR')
"""The strength of the solution a measurement was made in, ``pH of a 1% solution``
or ``pKa in 0.1 N NaOH``, and the value only under "Solubility"."""


def _fits(found: _Found, kind: Optional[str]) -> bool:
    """
    Whether a number can be a value under this kind of heading.

    Args:
        found: The number.
        kind: What the heading is about, or None when nothing is known.

    Returns:
        False when the unit belongs to another quantity: a pressure under
        "Density", or anything but a temperature under "Boiling Point". A
        number without a unit fits any other heading, and one with a unit this
        module does not know fits those whose values have a unit.
    """
    if kind in _TEMPERATURE_KINDS:
        return found.unit in ('°C', '°F', 'K')
    if kind is None or found.unit is None:
        return True
    if found.unit in _STRENGTHS:
        return kind in ('solubility', 'surface tension')
    if not _KIND_SI[kind]:
        return False
    return found.unit not in UNIT_TO_SI or UNIT_TO_SI[found.unit][0] in _KIND_SI[kind]


_GAP = r'(?P<gap>(?:\([^()]*\)|(?:approx|ca)\.|\s+(?!\s)|[^;\d().\s]|\((?=[^)]*\d)){0,60}?)'
"""What may stand between a word and its number: anything short but another
number, a new clause, or the end of the bracket the word is in. In ``"342 °F
(decomposes), 20 °C"`` the 20 is not the decomposition temperature."""

_AFTER_LABEL = {kind: re.compile(r'(?:' + label + r')' + _GAP + _QUANTITY, re.IGNORECASE)
                for kind, label in _KIND_LABELS.items()}

_PROCESSES = ('decomposition', 'sublimation')

_NOT_MELTING = re.compile(
    r'\b(?:without|before|below|prior to|instead of|not|no)\s+(?:\w+\s+)?(?:melt|boil|flash|ignit)\w*'
    r'(?: point)?', re.IGNORECASE)
"""The heading's own process named only to say that it does not happen."""

_NOT_A_DECOMPOSITION_TEMPERATURE = re.compile(
    r'\bdt\s?50|half-?\s?li[fv]e|\bt\s?1/2|\bt½|\b(?:hrs?|hours?|days?|min|minutes|weeks?|months?|years?|yr)\b'
    r'|\b(?:energy|heat|enthalpy|rate|kinetic\w*)\s+(?:of|constant|data)|\bstable|\bslow'
    r'|without\s+(?:\w+\s+)?decomp', re.IGNORECASE)
"""Under "Decomposition", the signs that a temperature is the condition of a
half-life, a rate or an energy rather than where decomposition happens."""

_LABELLED = re.compile(
    r'([A-Za-z](?:\s+(?!\s)|[A-Za-z0-9,()/·°%µμ²³]){0,60}?)\s*[=:]\s*(?:'
    + '|'.join(re.escape(spelling) for spelling, _ in _OPERATORS) + r')?\s*' + _QUANTITY,
    re.IGNORECASE)
"""``Vapor pressure, kPa at 20 °C: 24``: a number after a label and a colon or
an equals sign, whatever the label is."""

_AT_START = re.compile(
    r'[\s(]*(?:(?:' + '|'.join(re.escape(spelling) for spelling, _ in _OPERATORS) + r')\s*)*\(?\s*'
    + _QUANTITY, re.IGNORECASE)
"""A number at the start of a string, after at most an operator."""


def _label_unit(label: str, kind: Optional[str]) -> Optional[str]:
    """
    The unit stated in a label, as in ``"Vapor pressure, kPa at 20 °C: 24"``.

    Args:
        label: The text before the number.
        kind: What the heading is about.

    Returns:
        The last token that is a unit this module can convert and that a value
        under this kind of heading can have, or None. Digits
        may follow a token's first character, for the ICSC cards' ``g/100ml``;
        a formula such as C6H6 is then a token too, but not a known unit.
    """
    tokens = re.findall(r'[A-Za-zµμ°%][A-Za-z0-9/·°%²³]*', label)
    known = [unit for unit in map(_clean_unit, tokens) if unit in UNIT_TO_SI
             and (kind is None or UNIT_TO_SI[unit][0] in _KIND_SI[kind])]
    return known[-1] if known else None


def _take_process(text: str, kind: str) -> Tuple[str, Optional[str], Optional[float], Optional[float]]:
    """
    Separate the temperature of another process from the value.

    ``"Decomposes at 261 °F"`` under "Boiling Point" is not a boiling point.
    ``"Melts with decomposition at 190 °C"`` and ``"218 °C (decomposes)"`` are
    melting points, and are left alone.

    Args:
        text: Value string, normalised, without citations and pressures.
        kind: Which temperature the heading is about.

    Returns:
        ``(text, process, low, high)``: the string with the process and its
        temperature blanked out, the process, and its temperature in °C with
        None for an end the string does not state. ``(text, None, None, None)`` when there
        is no such statement.
    """
    for process in _PROCESSES:
        if process == kind:
            continue
        for match in _AFTER_LABEL[process].finditer(text):
            found = _read(match, kind)
            gap = _NOT_MELTING.sub(' ', match.group('gap'))
            if found.unit is None:
                # "Decomposes at 1326": a bare number needs its "at".
                if not re.search(r'(?:\bat|@)\W*(?:about|approx\w*|ca)?\W*$', gap, re.IGNORECASE):
                    continue
                if re.match(r'\s*[A-Za-z%/]', text[match.end():]):
                    continue
            elif not _fits(found, kind):
                continue
            clause = re.split(r'[;.]\s', text[:match.start()])[-1]
            joined = re.search(r'(\bwith(?:out)?|\bw/|\band|&)(?:\s+\w+)?\s*$', clause, re.IGNORECASE)
            named = re.search(_KIND_LABELS[kind], _NOT_MELTING.sub(' ', clause), re.IGNORECASE)
            if re.search(r'\b(?:not|never)\b[^;,.]{0,20}$', clause, re.IGNORECASE):
                continue
            if joined and (named or joined.group(1).lower().startswith('w')):
                continue
            if re.search(_KIND_LABELS[kind], gap, re.IGNORECASE):
                continue
            low, high = (_to_celsius(end, found.unit or '°C') for end in (found.low, found.high))
            end = match.end() + re.match(_SAME_TEMPERATURE, text[match.end():]).end()
            text = text[:match.start()] + ';'.ljust(end - match.start()) + text[end:]
            if (found.operator or '').startswith('>'):
                return text, process, low, None
            if (found.operator or '').startswith('<'):
                return text, process, None, high
            return text, process, low, high
    return text, None, None, None


def _find_temperature_value(text: str, kind: str) -> Optional[_Found]:
    """
    Find the value under a heading that is itself a temperature.

    Args:
        text: Value string, normalised, without citations, pressures and the
            temperatures of other processes.
        kind: Which temperature the heading is about.

    Returns:
        The value, or None. A number without a unit counts only at the start of
        the string or right after the property's name; anywhere else it is as
        likely a molecular weight.
    """
    label = _AFTER_LABEL[kind]

    def bare_is_celsius(match: 're.Match') -> Optional[_Found]:
        found = _read(match, kind)
        if found.unit is None and not re.match(r'\s*(?:[A-Za-z%/]|deg)', match.string[match.end():]):
            found = found._replace(unit='°C')
        return found if _fits(found, kind) else None

    if kind == 'decomposition':
        for clause in re.split(r';|\.\s', text):
            if _NOT_A_DECOMPOSITION_TEMPERATURE.search(clause):
                continue
            match = label.search(clause)
            if match and (found := _read(match, kind)) and (
                    _fits(found, kind) or re.search(r'(?:\bat|@)\s*$', match.group('gap'))):
                found = bare_is_celsius(match)
                if found:
                    return found
            # "At about 825 °C it decomposes"
            match = re.search(r'(?:\bat|@|\babove|[<>])\s*[^\d;]{0,15}?' + _QUANTITY, clause, re.IGNORECASE)
            if (match and re.search(_KIND_LABELS[kind], clause[match.end():], re.IGNORECASE)
                    and not re.search(_KIND_LABELS['melting'], clause[:match.start()], re.IGNORECASE)):
                found = _read(match, kind)
                if _fits(found, kind):
                    return found
        match = re.match(r'\s*' + _QUANTITY, text)
        return _read(match, kind) if match and _fits(_read(match, kind), kind) else None

    match = _BETWEEN.search(text)
    if match and _fits(_read(match, kind), kind):
        return _read(match, kind)

    match = _AT_START.match(text)
    if match and (found := bare_is_celsius(match)):
        return found
    for match in label.finditer(text):
        if found := bare_is_celsius(match):
            return found

    # Anywhere else, only a temperature that is neither a condition ("specific
    # gravity 0.9 at 16 °C") nor the value of another property.
    others = '|'.join([_OTHER_TEMPERATURE_LABELS]
                      + [_KIND_LABELS[other] for other in ('boiling', 'melting', 'flash', 'autoignition')
                         if other != kind and not (kind == 'flash' and other == 'melting')])
    rest = re.sub(r'(?:' + others + r')' + _GAP + _QUANTITY, ' ', text, flags=re.IGNORECASE)
    rest = re.sub(_TEMPERATURE_CLAUSE.pattern + _SAME_TEMPERATURE, ' ', rest, flags=re.IGNORECASE)
    for match in re.finditer(_QUANTITY, rest):
        found = _read(match, kind)
        if _fits(found, kind):
            return found
    return None


_UNIT_FOR_A_LIST = re.compile(r'\ball\s+(?:in\s+)?[mµu]?g/|\(\s*(?:in\s+)?[mµu]?g/', re.IGNORECASE)
"""``(all in g/L, 20 °C)``: the unit of every number in a list of solvents."""


def _find_value(text: str, kind: Optional[str], heading: Optional[str]) -> Optional[_Found]:
    """
    Find the value under a heading that is not a temperature.

    The patterns are tried in order of how specific they are: a number at the
    start, a number after the property's name (``INDEX OF REFRACTION: 1.6358``),
    a number after any label, ``between … and …``, and then any number.

    Args:
        text: Value string, normalised, without citations and conditions.
        kind: What the heading is about, or None when nothing is known.
        heading: The heading itself, for the unit of a bare number.

    Returns:
        The value, or None when the string holds no number.
    """
    first = None

    def accept(match: Optional['re.Match'], label: str = '') -> Optional[_Found]:
        nonlocal first
        if not match:
            return None
        found = _read(match, kind)
        if kind and not _KIND_SI[kind] and re.fullmatch(r'[A-Za-z]{5,}', found.unit or ''):
            # A dimensionless number and the next word: "3.5 carboxylic acid".
            found = found._replace(unit=None)
        if found.unit is None:
            found = found._replace(unit=_label_unit(label, kind) or _heading_unit(heading))
        first = first or found
        return found if _fits(found, kind) else None

    def known(found: Optional[_Found]) -> bool:
        # An unknown unit may be the next word of a sentence: "1.28 specific
        # gravity at 15 °C yields viscosity of 0.5 P".
        return found is not None and not (
            kind and found.unit and found.unit.isalpha() and found.unit not in UNIT_TO_SI)

    held = accept(_AT_START.match(text))
    if known(held):
        return held
    if kind in _AFTER_LABEL:
        for match in _AFTER_LABEL[kind].finditer(text):
            named = accept(match, match.group('gap'))
            if named is None and _KIND_SI[kind] and _read(match, kind).unit in UNIT_TO_SI:
                # Named as the property, so it is the value, in a garbled unit.
                named = _read(match, kind)
            if known(named):
                return named
            held = held or named
    if held is None:
        match = _LABELLED.search(text)
        if found := accept(match, match.group(1) if match else ''):
            return found
        if found := accept(_BETWEEN.search(text)):
            return found

    numbers = [_read(match, kind) for match in re.finditer(_QUANTITY, text)]
    # A number in a unit of the right kind is a better guess than the first,
    # unless the first is one of a list of solvents with the unit at the end.
    if kind and (kind != 'solubility' or (numbers and numbers[0].unit in (None, *_STRENGTHS)
                                          and not _UNIT_FOR_A_LIST.search(text))):
        for found in numbers:
            if found.unit in UNIT_TO_SI and _fits(found, kind):
                return found
    if held:
        return held
    if first is None and numbers:
        first = numbers[0]._replace(unit=numbers[0].unit or _heading_unit(heading))
    if first and kind and first.unit in _STRENGTHS and not _fits(first, kind):
        return None
    return first


def _find_measurement_temperature_c(text: str, found: Optional[_Found]) -> Optional[float]:
    """
    Read the temperature the value was measured at, in degrees Celsius.

    Args:
        text: Value string, normalised.
        found: The value, or None.

    Returns:
        The temperature nearest to the value in its own clause, or else the
        first one in the string that no clause ties to something else, such as
        ``decomposes at 160 °C``. None when there is none.
    """
    if found:
        breaks = [m.end() for m in re.finditer(r';|(?<!approx)(?<!ca)\.\s', text)]
        start = max([b for b in breaks if b <= found.start], default=0)
        end = min([b for b in breaks if b >= found.end], default=len(text))
        near = [(max(m.start() - found.end, found.start - m.end()), m)
                for pattern in _TEMPERATURE_CONDITIONS for m in pattern.finditer(text, start, end)]
        if near:
            return _find_temperature_c(min(near, key=lambda pair: pair[0])[1].group(0))
    others = '|'.join([_OTHER_TEMPERATURE_LABELS, *(_KIND_LABELS[kind] for kind in _TEMPERATURE_KINDS)])
    clauses = [c for c in re.split(r';|\.\s', text) if not re.search(others, c, re.IGNORECASE)]
    return _find_temperature_c(';'.join(clauses))


def parse_value(text: Optional[str], heading: Optional[str] = None) -> ParsedValue:
    """
    Parse one PUG-View value string into numbers, units and conditions.

    This is the only parser in the package for these strings. Every PubChemView
    method that reports a value routes through it, so a fix here reaches all of
    them.

    Args:
        text: The value string, as PubChem returned it. None or empty gives a
            [`ParsedValue`][provesid.pubchemview_parse.ParsedValue] carrying
            nothing but the (empty) text.
        heading: The PUG-View heading the value was found under, e.g.
            ``"Melting Point"``. Used for two decisions a string alone cannot
            settle: a bare number under a temperature heading is degrees
            Celsius, and a bare number under a dimensionless heading such as
            ``"LogP"`` or ``"Dissociation Constants"`` is complete as it
            stands. It also rules out numbers that cannot be the value, such as
            a pressure under ``"Boiling Point"``. Passing None is safe and
            simply declines these hints.

    Returns:
        A [`ParsedValue`][provesid.pubchemview_parse.ParsedValue]. It always
        carries ``text``; every other field is None when the string did not
        state it. Nothing is invented: an unrecognised unit is reported as
        written with no SI conversion, and a string with no number gives
        ``value is None`` rather than a zero. HSDB's ``"For more … data"``
        pointers give nothing.

    Examples:
        >>> parse_value("138-140 °C", "Melting Point").value_max_si
        413.15
        >>> parse_value("greater than or equal to 100 mg/mL", "Solubility").operator
        '>='
        >>> parse_value("2.7e+0 at 25 °C /Estimated/", "Vapor Pressure").conditions
        'Estimated'
        >>> parse_value("None (EPA, 1998)", "Flash Point").value is None
        True
        >>> parse_value("Relative density (water = 1): 0.79", "Density").value
        0.79
    """
    if not text or _REDIRECT.match(text):
        return ParsedValue(text=text or '')

    kind = _heading_kind(heading)
    if kind == 'refractive index':
        # Always between 1 and 5, so "1,4630" is a decimal comma, and the unit
        # of "1.3830 °C/D" belongs to a temperature that was left out.
        text_in = re.sub(r'(?<!\d)1,(?=\d{3})', '1.', text)
        normalised = re.sub(r'(?<!\d)(1\.\d{2,6})\s*°C', r'\1', _normalise_text(text_in))
    else:
        normalised = _normalise_text(text)

    # A source's year, the reference of a relative density and the conditions of
    # the measurement all look exactly like a value. Take them out before
    # looking for one.
    searchable = _CITATION.sub(_blank, normalised)
    searchable = _REFERENCE_SUBSTANCE.sub(_blank, searchable)
    if kind != 'pressure':
        for pattern in _PRESSURES:
            searchable = pattern.sub(_blank, searchable)

    process = process_min_c = process_max_c = None
    temperature_c = None
    if kind in _TEMPERATURE_KINDS:
        searchable, process, process_min_c, process_max_c = _take_process(searchable, kind)
        found = _find_temperature_value(searchable, kind)
        if kind == 'decomposition' and found is None and process is None:
            # The temperature of a half-life or a rate, not of decomposition.
            temperature_c = _find_temperature_c(normalised)
    else:
        for pattern in _TEMPERATURE_CONDITIONS:
            searchable = pattern.sub(
                lambda m: _blank(m)[:-1] + ':' if m.group(0).endswith(':') else _blank(m), searchable)
        if kind:
            searchable = _ANY_TEMPERATURE.sub(_blank, searchable)
            if kind != 'ph':
                searchable = _PH_CONDITION.sub(_blank, searchable)
            if kind not in ('solubility', 'surface tension'):
                searchable = _SOLUTION.sub(_blank, searchable)
        found = _find_value(searchable, kind, heading)
        temperature_c = _find_measurement_temperature_c(normalised, found)

    value = value_min = value_max = unit = operator = None
    if found:
        # A single value is also a degenerate range, so a numeric filter can use
        # the bounds without asking which shape it got.
        value_min, value_max, unit, operator = found[:4]
        value = value_min if value_min == value_max else None

    unit_si = UNIT_TO_SI[unit][0] if unit in UNIT_TO_SI else None
    if found and not _fits(found, kind):
        unit_si = None

    return ParsedValue(
        text=text,
        value=value,
        value_min=value_min,
        value_max=value_max,
        unit=unit,
        value_si=_to_si(value, unit) if unit_si else None,
        value_min_si=_to_si(value_min, unit) if unit_si else None,
        value_max_si=_to_si(value_max, unit) if unit_si else None,
        unit_si=unit_si,
        temperature_c=temperature_c,
        operator=operator,
        qualitative=_find_qualitative(normalised),
        conditions=_find_conditions(normalised, kind),
        pressure_pa=None if kind == 'pressure' else _find_pressure_pa(normalised),
        process=process,
        process_min_c=process_min_c,
        process_max_c=process_max_c,
    )
