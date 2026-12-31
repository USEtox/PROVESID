"""
OPSIN, which turns systematic chemical names into structures.

Two ways in. [`OPSIN`][provesid.opsin.OPSIN] calls the hosted web service at
EBI, one request per name, with pacing and retries.
[`PYOPSIN`][provesid.opsin.PYOPSIN] runs the same parser locally through
``py2opsin``, which bundles OPSIN's jar and needs a Java runtime but no
network, and parses a list in one JVM start.

OPSIN reads names; it does not look them up. ``"ethanol"`` and
``"2-acetyloxybenzoic acid"`` parse, while a trade name such as
``"aspirin"`` does not.

Examples:
    >>> from provesid.opsin import OPSIN, PYOPSIN
    >>> PYOPSIN().get_std_inchikey("ethanol")                 # doctest: +SKIP
    'LFQSCWFLJHTTHZ-UHFFFAOYSA-N'
    >>> OPSIN().get_id("ethanol")["smiles"]                   # doctest: +SKIP
    'C(C)O'
"""

import logging
import os
import re
import tempfile
import time
from typing import List, Union
from urllib.parse import quote

import requests
from .http import (
    HTTPClient,
    NotFoundError,
    Outcome,
    ServiceError,
    ServiceTimeoutError,
    default_classify,
)
from py2opsin import py2opsin

OPSIN_MIN_INTERVAL = 0.1
"""Seconds between two requests to OPSIN. The service is a name parser rather
than a database lookup, and EBI publishes no per-IP figure for it, so this is
politeness: ten requests a second. Note that OPSIN and ChEBI are both served
from ``www.ebi.ac.uk``, so they share a pacing clock and ten per second is
the budget for the two of them together --- which is the point of keying the
clock by host.
"""


def _one_line(name: str) -> str:
    """
    A name with its line breaks, and the spaces around them, made one space.

    OPSIN reads one name per line, so a name wrapped over two lines is two
    names to it.

    Args:
        name: The name as the caller wrote it.

    Returns:
        The name on one line, without surrounding whitespace.

    Examples:
        >>> _one_line("ethyl\\r\\n  acetate\\n")
        'ethyl acetate'
        >>> _one_line("butan-2-one")
        'butan-2-one'
    """
    return " ".join(part.strip() for part in name.splitlines()).strip()


class OPSINError(ServiceError):
    """
    Base exception for OPSIN web-service failures.

    The methods of [`OPSIN`][provesid.opsin.OPSIN] do not let it reach the
    caller: they report a failure in the ``status`` key of the dict they
    return. [`PYOPSIN`][provesid.opsin.PYOPSIN] raises it when the local parser
    returns another number of results than it was given names, because no
    result could then be matched to its name.

    Examples:
        >>> issubclass(OPSINTimeoutError, OPSINError)
        True
    """
    pass


class OPSINNotFoundError(OPSINError, NotFoundError):
    """
    Raised for an absence OPSIN reports with no usable body.

    Rare in practice: OPSIN explains an unparseable name in the body of its
    404, and [`opsin_classify`][provesid.opsin.opsin_classify] treats that body
    as the answer rather than as absence.

    Examples:
        >>> issubclass(OPSINNotFoundError, NotFoundError)
        True
    """
    pass


class OPSINTimeoutError(OPSINError, ServiceTimeoutError):
    """
    Every attempt timed out or the connection could not be made.

    Examples:
        >>> issubclass(OPSINTimeoutError, ServiceTimeoutError)
        True
    """
    pass


def opsin_classify(response: requests.Response) -> Outcome:
    """
    Decide what an OPSIN response means, treating its 404 as an answer.

    OPSIN answers a name it cannot parse with HTTP 404 and a complete JSON
    body: ``{"status": "FAILURE", "message": "<name> was uninterpretable due
    to the following section of the name: ..."}``. The 404 is an envelope, not
    the answer --- the answer is in the body, and it is the only place the
    *reason* exists. Verified live on 2026-09-19 against
    ``notachemical12345``.

    Treating that as [`ABSENT`][provesid.http.Outcome] would raise before
    the body was read, which is what the module did by hand before: it mapped
    the status to the string ``"FAILURE"`` and returned, so ``message`` was
    empty for every failure the module ever reported --- including in the
    WARNING that ``get_id_from_list`` logs, which has therefore always said
    "Failed to get ID for x: ".

    Args:
        response: The response to classify.

    Returns:
        [`OK`][provesid.http.Outcome] for a 404, whose body is the answer;
        otherwise whatever [`default_classify`][provesid.http.default_classify] says.

    Examples:
        >>> class R: status_code = 404
        >>> opsin_classify(R()).name
        'OK'
        >>> class R: status_code = 503
        >>> opsin_classify(R()).name
        'RETRY'
    """
    if response.status_code == 404:
        return Outcome.OK
    return default_classify(response)


class OPSIN:
    """
    A Python interface to the OPSIN name-to-structure web service.

    OPSIN turns a systematic IUPAC name into a structure. This class calls the
    hosted service; [`PYOPSIN`][provesid.opsin.PYOPSIN] runs the same parser
    locally through ``py2opsin``, which is faster and works offline, and is the
    better choice for anything but a handful of names.

    Attributes:
        base_url: The OPSIN web service endpoint.

    Examples:
        >>> OPSIN().base_url
        'https://www.ebi.ac.uk/opsin/ws/'
    """

    def __init__(self):
        """
        Initialize the OPSIN web-service client.

        Examples:
            >>> OPSIN().base_url
            'https://www.ebi.ac.uk/opsin/ws/'
        """
        # This module used to name the Cambridge host, opsin.ch.cam.ac.uk,
        # which answers every request with a 301 to here --- so asking here
        # directly saves a redirect per name. Verified live on 2026-09-19.
        self.base_url = "https://www.ebi.ac.uk/opsin/ws/"
        self.logger = logging.getLogger(__name__)

        # One shared transport. Before this the module had no pacing, no retry
        # and no timeout handling: a momentary 503 reached the caller as a raw
        # KeyError out of the status-code table.
        self._http = HTTPClient(
            min_interval=OPSIN_MIN_INTERVAL,
            classify=opsin_classify,
            error_cls=OPSINError,
            not_found_cls=OPSINNotFoundError,
            timeout_cls=OPSINTimeoutError,
            pace_host=self.base_url,
            logger=self.logger,
        )

    def get_id(self, iupac_name: str, timeout=30):
        """
        Return the structure OPSIN parses out of an IUPAC name.

        Adapted from the IUPAC WorldFAIR book:
        https://iupac.github.io/WFChemCookbook/tools/opsin_api_jn.html

        Args:
            iupac_name: The systematic name to parse.
            timeout: Request timeout in seconds.

        Returns:
            A dict in the shape of `_empty_res`. ``status`` is OPSIN's
            own, ``"SUCCESS"`` or ``"FAILURE"``, and on a failure ``message``
            carries OPSIN's explanation of which part of the name it could not
            read. On a transport failure ``status`` is ``"FAILURE"`` and
            ``message`` describes the failure; nothing is raised. Two kinds
            of name are a ``"FAILURE"`` without a request: a blank one, for
            which OPSIN would answer about the name "ws", and one with a ``/``
            or a backslash, which the service's web server refuses.
            [`PYOPSIN`][provesid.opsin.PYOPSIN] has no such limit.

        Examples:
            >>> OPSIN().get_id("ethanol")["smiles"]        # doctest: +SKIP
            'C(C)O'
            >>> OPSIN().get_id("notachemical")["status"]   # doctest: +SKIP
            'FAILURE'
            >>> OPSIN().get_id("  ")["message"]
            'empty name'
            >>> OPSIN().get_id("benzene/toluene")["status"]
            'FAILURE'
        """
        res = self._empty_res()
        res["iupac_name"] = iupac_name
        name = _one_line(iupac_name)
        if not name:
            res["status"] = "FAILURE"
            res["message"] = "empty name"
            return res
        if "/" in name or "\\" in name:
            # Unencoded, OPSIN reads what follows the slash and calls it a
            # success; encoded, EBI's Tomcat answers 400 without asking OPSIN.
            # Verified live on 2026-12-31.
            res["status"] = "FAILURE"
            res["message"] = ("the OPSIN web service cannot take a name with "
                              "'/' or a backslash; PYOPSIN can")
            return res

        apiurl = self.base_url + quote(name, safe="") + '.json'

        try:
            jsondata = self._http.get_json(apiurl, timeout=timeout)
        except OPSINError as e:
            # A parse failure is not an error --- opsin_classify reads that out
            # of the 404 body. Reaching here means the service itself failed.
            res["status"] = "FAILURE"
            res["message"] = str(e)
            self.logger.warning(f"OPSIN request failed for {iupac_name}: {e}")
            return res

        res["status"] = jsondata.get("status", "FAILURE")
        res["message"] = jsondata.get("message", "")
        if res["status"] != "SUCCESS":
            return res

        res["smiles"] = jsondata["smiles"]
        res["stdinchi"] = jsondata["stdinchi"]
        res["stdinchikey"] = jsondata["stdinchikey"]
        res["inchi"] = jsondata["inchi"]
        return res

    @staticmethod
    def _empty_res():
        """
        create an empty response dictionary of the following format:
        {
            "status": "SUCCESS",
            "message": "",
            "inchi": "InChI=1/C2H2Cl4/c3-1(4)2(5)6/h1-2H",
            "stdinchi": "InChI=1S/C2H2Cl4/c3-1(4)2(5)6/h1-2H",
            "stdinchikey": "QPFMBZIOSGYJDE-UHFFFAOYSA-N",
            "smiles": "ClC(C(Cl)Cl)Cl"
        }
        """
        return {
            "iupac_name": "",
            "status": "",
            "message": "",
            "inchi": "",
            "stdinchi": "",
            "stdinchikey": "",
            "smiles": ""
        }

    def get_id_from_list(self, iupac_names: list, timeout=30, pause_time=0.5):
        """
        Parse a list of IUPAC names, one request per distinct name.

        Args:
            iupac_names: The systematic names to parse. A repeated name is
                asked once and answered in every place it appears.
            timeout: Per-request timeout in seconds.
            pause_time: Seconds to sleep after each request, on top of the
                pacing the transport already applies.

        Returns:
            One dict per input name, in order, each in the shape
            [`get_id`][provesid.opsin.OPSIN.get_id] returns. A name OPSIN could
            not parse is a ``"FAILURE"`` entry carrying OPSIN's explanation in
            ``message``, not a missing row.

        Examples:
            >>> records = OPSIN().get_id_from_list(["ethanol", "benzene"])  # doctest: +SKIP
            >>> [(r["iupac_name"], r["status"]) for r in records]           # doctest: +SKIP
            [('ethanol', 'SUCCESS'), ('benzene', 'SUCCESS')]
        """
        answers = {}
        for iupac_name in dict.fromkeys(iupac_names):
            res = self.get_id(iupac_name, timeout)
            if res["status"] != "SUCCESS":
                self.logger.warning(
                    f"Failed to get ID for {iupac_name}: {res['message']}"
                )
            answers[iupac_name] = res
            time.sleep(pause_time)
        # A copy per row, so editing one row leaves its duplicates alone.
        return [dict(answers[iupac_name]) for iupac_name in iupac_names]

class PYOPSIN:
    """
    OPSIN run locally through ``py2opsin``: offline, and faster for many names.

    ``py2opsin`` (https://github.com/JacksonBurns/py2opsin, ``pip install
    py2opsin``) bundles OPSIN's jar and calls it through Java, so a Java
    runtime must be installed. Each method starts the JVM once, about half a
    second, whether it is given one name or a list; pass a list to parse many.

    Every method accepts a name or a list of names and returns a string or a
    list of strings to match. A name OPSIN cannot parse gives ``""`` and a
    ``RuntimeWarning`` from ``py2opsin``. A line break inside a name is read as
    a space.

    Raises:
        OPSINError: From any method, if the parser returns another number of
            results than it was given names.

    Examples:
        >>> opsin = PYOPSIN()
        >>> opsin.get_smiles("ethanol")                            # doctest: +SKIP
        'C(C)O'
        >>> opsin.get_smiles(["ethanol", "benzene"])               # doctest: +SKIP
        ['C(C)O', 'C1=CC=CC=C1']
    """
    def __init__(self, jar_fpath = "default"):
        """
        Initialize the local OPSIN parser.

        Args:
            jar_fpath: Path to an OPSIN jar, or ``"default"`` for the one
                ``py2opsin`` ships.

        Examples:
            >>> PYOPSIN().jar_fpath
            'default'
        """
        self.jar_fpath = jar_fpath

    def _run(self, iupac_name: Union[str, List[str]], output_format: str
             ) -> Union[str, List[str]]:
        """
        Run the parser once, and check that every name got its own result.

        ``py2opsin`` hands the names over in a text file, one per line. A line
        break inside a name would make two of it and shift every later result
        by one, so names are put on one line first. The file gets a unique
        name: ``py2opsin``'s default is one fixed name in the working
        directory, where two processes would read each other's names.

        Args:
            iupac_name: A name, or a list of names.
            output_format: One of ``py2opsin``'s output formats.

        Returns:
            What ``py2opsin`` returns: a string for a name, a list for a list.

        Raises:
            OPSINError: If the number of results is not the number of names.
                CML is not checked here; see `_split_cml`.
        """
        is_one_name = isinstance(iupac_name, str)
        names = (_one_line(iupac_name) if is_one_name
                 else [_one_line(name) for name in iupac_name])
        if not is_one_name and not names:
            return []
        with tempfile.TemporaryDirectory(prefix="provesid_opsin_") as folder:
            results = py2opsin(names, output_format=output_format,
                               jar_fpath=self.jar_fpath,
                               tmp_fpath=os.path.join(folder, "names.txt"))
        if not is_one_name and output_format != "CML" and len(results) != len(names):
            raise OPSINError(
                f"OPSIN returned {len(results)} results for {len(names)} names, "
                f"so they cannot be matched")
        return results

    def get_smiles(self, iupac_name: str):
        """
        Parse a name to SMILES, as OPSIN writes it (not canonicalised).

        Args:
            iupac_name: A name, or a list of names.

        Returns:
            The SMILES, or a list of them; ``""`` for a name OPSIN cannot parse.

        Examples:
            >>> PYOPSIN().get_smiles("ethanol")                    # doctest: +SKIP
            'C(C)O'
            >>> PYOPSIN().get_smiles("notachemical12345")          # doctest: +SKIP
            ''
        """
        return self._run(iupac_name, "SMILES")

    def get_extended_smiles(self, iupac_name: str):
        """
        Parse a name to ChemAxon extended SMILES, which keeps atom labels.

        Args:
            iupac_name: A name, or a list of names.

        Returns:
            The extended SMILES, or a list of them; ``""`` on failure.

        Examples:
            >>> PYOPSIN().get_extended_smiles("ethanol")           # doctest: +SKIP
            'C(C)O |$_AV:1;2;O$|'
        """
        return self._run(iupac_name, "ExtendedSMILES")

    def get_inchi(self, iupac_name: str):
        """
        Parse a name to a non-standard InChI (``InChI=1/...``).

        Args:
            iupac_name: A name, or a list of names.

        Returns:
            The InChI, or a list of them; ``""`` on failure.

        Examples:
            >>> PYOPSIN().get_inchi("ethanol")                     # doctest: +SKIP
            'InChI=1/C2H6O/c1-2-3/h3H,2H2,1H3'
        """
        return self._run(iupac_name, "InChI")

    def get_std_inchi(self, iupac_name: str):
        """
        Parse a name to a standard InChI (``InChI=1S/...``).

        Args:
            iupac_name: A name, or a list of names.

        Returns:
            The standard InChI, or a list of them; ``""`` on failure.

        Examples:
            >>> PYOPSIN().get_std_inchi("ethanol")                 # doctest: +SKIP
            'InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3'
        """
        return self._run(iupac_name, "StdInChI")

    def get_std_inchikey(self, iupac_name: str):
        """
        Parse a name to a standard InChIKey.

        Args:
            iupac_name: A name, or a list of names.

        Returns:
            The InChIKey, or a list of them; ``""`` on failure.

        Examples:
            >>> PYOPSIN().get_std_inchikey("ethanol")              # doctest: +SKIP
            'LFQSCWFLJHTTHZ-UHFFFAOYSA-N'
        """
        return self._run(iupac_name, "StdInChIKey")

    def get_CML(self, iupac_name: str):
        """
        Parse a name to a Chemical Markup Language document.

        Args:
            iupac_name: A name, or a list of names.

        Returns:
            The CML as an XML string. For a list, the lines of one document
            holding a ``<molecule>`` per name; ``get_id_from_list`` cuts it
            into one document per name. A name OPSIN cannot parse still gets
            a molecule, holding only its ``<name>``, not ``""``.

        Examples:
            >>> PYOPSIN().get_CML("ethanol")[:38]                  # doctest: +SKIP
            "<?xml version='1.0' encoding='UTF-8'?>"
        """
        return self._run(iupac_name, "CML")

    def get_id(self, iupac_name: str):
        """
        Parse one name to every representation OPSIN writes.

        Six parser runs, one per representation. For more than one name use
        [`get_id_from_list`][provesid.opsin.PYOPSIN.get_id_from_list], which
        costs the same six runs for the whole list.

        Args:
            iupac_name: The systematic name.

        Returns:
            (dict): ``iupac_name``, ``status`` (``"SUCCESS"`` when a SMILES came
            back, else ``"FAILURE"``), ``message`` (always empty here),
            ``smiles``, ``extended_smiles``, ``inchi``, ``stdinchi``,
            ``stdinchikey`` and ``cml``.

        Examples:
            >>> record = PYOPSIN().get_id("ethanol")               # doctest: +SKIP
            >>> record["status"], record["smiles"], record["stdinchikey"]  # doctest: +SKIP
            ('SUCCESS', 'C(C)O', 'LFQSCWFLJHTTHZ-UHFFFAOYSA-N')
        """
        res = self._empty_res()
        res["iupac_name"] = iupac_name
        res["smiles"] = self.get_smiles(iupac_name)
        res["extended_smiles"] = self.get_extended_smiles(iupac_name)
        res["inchi"] = self.get_inchi(iupac_name)
        res["stdinchi"] = self.get_std_inchi(iupac_name)
        res["stdinchikey"] = self.get_std_inchikey(iupac_name)
        res["cml"] = self.get_CML(iupac_name)
        if res["smiles"] == "":
            res["status"] = "FAILURE"
        else:
            res["status"] = "SUCCESS"
        return res

    def get_id_from_list(self, iupac_names: list):
        """
        Parse many names to every representation, six parser runs in all.

        py2opsin takes the whole list per run, so this does not loop over
        [`get_id`][provesid.opsin.PYOPSIN.get_id].

        Args:
            iupac_names: The systematic names.

        Returns:
            (list): One [`get_id`][provesid.opsin.PYOPSIN.get_id] dict per name,
                in order, each with its own ``status`` and its own ``cml``
                document, the one ``get_id`` gives for that name alone. An
                empty list gives ``[]`` without starting Java.

        Examples:
            >>> records = PYOPSIN().get_id_from_list(["ethanol", "notachemical12345"])  # doctest: +SKIP
            >>> [(r["iupac_name"], r["smiles"], r["status"]) for r in records]           # doctest: +SKIP
            [('ethanol', 'C(C)O', 'SUCCESS'), ('notachemical12345', '', 'FAILURE')]
        """
        if not iupac_names:
            return []
        res = self.get_id(iupac_names)
        cml_per_name = self._split_cml(res["cml"], len(iupac_names))
        # convert to list of dicts
        results = []
        for i, name in enumerate(iupac_names):
            single_res = self._empty_res()
            single_res["iupac_name"] = name
            single_res["smiles"] = res["smiles"][i]
            single_res["extended_smiles"] = res["extended_smiles"][i]
            single_res["inchi"] = res["inchi"][i]
            single_res["stdinchi"] = res["stdinchi"][i]
            single_res["stdinchikey"] = res["stdinchikey"][i]
            single_res["cml"] = cml_per_name[i]
            # get_id gives one status for the whole list; indexing it gave
            # each name a letter of "SUCCESS".
            single_res["status"] = "SUCCESS" if single_res["smiles"] else "FAILURE"
            results.append(single_res)
        return results

    @staticmethod
    def _split_cml(cml_lines: list, n_names: int) -> list:
        """
        Cut the CML document OPSIN writes for a list into one per name.

        For a list, the other formats give one line per name. CML gives a
        single document, which py2opsin splits at its newlines, so indexing
        it gave each name one line of XML. The document holds one top-level
        ``<molecule id="mN">`` per name, in input order. A name OPSIN cannot
        parse keeps its molecule, holding only its ``<name>``. A salt is one
        molecule, too.

        Each piece is the XML declaration and ``<cml>`` root, the name's own
        molecule renumbered ``m1``, and ``</cml>``, joined without newlines.
        That is the string ``get_CML(name)`` returns for the name alone.

        Args:
            cml_lines: What ``get_CML`` returned for the list.
            n_names: How many names were parsed.

        Returns:
            (list): One CML string per name, in order. If the document does
                not hold ``n_names`` molecules, every string is ``""`` and a
                warning is logged, because the pieces could not be matched
                to the names.
        """
        molecule_starts = [
            i for i, line in enumerate(cml_lines) if line.startswith("  <molecule ")
        ]
        if len(molecule_starts) != n_names:
            logging.getLogger(__name__).warning(
                "OPSIN's CML holds %d molecules for %d names; cml left empty.",
                len(molecule_starts), n_names,
            )
            return [""] * n_names

        root = "".join(cml_lines[:molecule_starts[0]])
        molecule_ends = molecule_starts[1:] + [cml_lines.index("</cml>")]
        pieces = []
        for start, end in zip(molecule_starts, molecule_ends):
            first_line = re.sub(r'id="m\d+"', 'id="m1"', cml_lines[start], count=1)
            molecule = first_line + "".join(cml_lines[start + 1:end])
            pieces.append(root + molecule + "</cml>")
        return pieces

    @staticmethod
    def _empty_res():
        """
        “SMILES”, “ExtendedSMILES”,
    “CML”, “InChI”, “StdInChI”, or “StdInChIKey”. Defaults to “SMILES”.
        create an empty response dictionary of the following format:
        {
            "status": "SUCCESS",
            "message": "",
            "inchi": "InChI=1/C2H2Cl4/c3-1(4)2(5)6/h1-2H",
            "stdinchi": "InChI=1S/C2H2Cl4/c3-1(4)2(5)6/h1-2H",
            "stdinchikey": "QPFMBZIOSGYJDE-UHFFFAOYSA-N",
            "smiles": "ClC(C(Cl)Cl)Cl",
            "extended_smiles": "",
            "cml": ""
        }
        """
        return {
            "status": "",
            "message": "",
            "inchi": "",
            "stdinchi": "",
            "stdinchikey": "",
            "smiles": "",
            "extended_smiles": "",
            "cml": ""
        }

