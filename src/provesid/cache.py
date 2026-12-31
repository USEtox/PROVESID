"""
A small on-disk store for results that are expensive to compute locally.

[`ResultStore`][provesid.cache.ResultStore] keeps one JSON file per result,
found by a string key. Its one user is
[`ChebifierClassifier`][provesid.taxonomy.ChebifierClassifier], whose
predictions take seconds each and depend only on the structure and on the
models.

Answers from online services are not stored anywhere: every call of an online
client contacts its service. Save the results a later run has to reproduce.

Examples:
    >>> import tempfile
    >>> store = ResultStore(tempfile.mkdtemp())
    >>> store.set("LFQSCWFLJHTTHZ-UHFFFAOYSA-N", {"30879": 1.0})
    >>> store.get("LFQSCWFLJHTTHZ-UHFFFAOYSA-N")
    (True, {'30879': 1.0})
"""

import contextlib
import hashlib
import json
import logging
import os
import tempfile
from pathlib import Path
from typing import Any, Dict, Tuple, Union

logger = logging.getLogger(__name__)


class ResultStore:
    """
    Results on disk, one JSON file each, found by a string key.

    The caller builds the key, and must put into it everything the result
    depends on: a result is served for as long as its key is asked for.

    Several processes may share a directory. A file is written under a
    temporary name and then moved into place, so a reader sees the old result
    or the new one, never half of one, and an interrupted write leaves the
    previous result as it was. There is no copy in memory either: each
    [`get`][provesid.cache.ResultStore.get] returns a new object, which the
    caller may edit.

    A store that cannot be read or written is not an error. The result is
    computed again, and a warning is logged.

    Args:
        directory: Where the files live. Created on the first write.

    Attributes:
        directory: That directory, as a `pathlib.Path`.

    Examples:
        >>> import tempfile
        >>> store = ResultStore(tempfile.mkdtemp())
        >>> store.get("a key")
        (False, None)
        >>> store.set("a key", {"30879": None})
        >>> store.get("a key")
        (True, {'30879': None})
    """

    def __init__(self, directory: Union[str, Path]) -> None:
        self.directory = Path(directory)

    def _path(self, key: str) -> Path:
        """The file a key's result is kept in, named by the key's hash."""
        return self.directory / f"{hashlib.sha256(key.encode()).hexdigest()}.json"

    def get(self, key: str) -> Tuple[bool, Any]:
        """
        Read the result stored under a key.

        Args:
            key: The key it was stored under.

        Returns:
            ``(True, value)``, or ``(False, None)`` when there is none or its
            file cannot be read. The flag tells a stored None from a miss.

        Examples:
            >>> import tempfile
            >>> store = ResultStore(tempfile.mkdtemp())
            >>> store.set("nothing predicted", None)
            >>> store.get("nothing predicted"), store.get("never asked")
            ((True, None), (False, None))
        """
        path = self._path(key)
        try:
            with open(path, encoding="utf-8") as handle:
                return True, json.load(handle)["value"]
        except FileNotFoundError:
            return False, None
        except (OSError, ValueError, KeyError, TypeError) as exc:
            logger.warning("Ignoring unreadable stored result %s: %s", path, exc)
            return False, None

    def set(self, key: str, value: Any) -> None:
        """
        Store a result, replacing any earlier one under the same key.

        Args:
            key: Everything the result depends on, as one string.
            value: The result. It must be JSON data; a tuple comes back as a
                list and a dict's keys as strings.

        Raises:
            TypeError: If ``value`` is not JSON data.

        Examples:
            >>> import tempfile
            >>> store = ResultStore(tempfile.mkdtemp())
            >>> store.set("key", [1])
            >>> store.set("key", [2])
            >>> store.get("key"), store.info()["entries"]
            ((True, [2]), 1)
        """
        # The key is written too, so that a file can be read by a person.
        text = json.dumps({"key": key, "value": value})
        temporary = None
        try:
            self.directory.mkdir(parents=True, exist_ok=True)
            descriptor, temporary = tempfile.mkstemp(
                dir=self.directory, prefix="unfinished-", suffix=".tmp"
            )
            with open(descriptor, "w", encoding="utf-8") as handle:
                handle.write(text)
            os.replace(temporary, self._path(key))
        except OSError as exc:
            logger.warning("Could not store a result in %s: %s", self.directory, exc)
        finally:
            if temporary is not None:
                # Already moved when the write succeeded.
                with contextlib.suppress(OSError):
                    os.unlink(temporary)

    def clear(self) -> int:
        """
        Delete every stored result.

        Only this class's own files are touched; anything else in the
        directory stays.

        Returns:
            How many results were deleted.

        Examples:
            >>> import tempfile
            >>> store = ResultStore(tempfile.mkdtemp())
            >>> store.set("key", 1)
            >>> store.clear(), store.get("key")
            (1, (False, None))
        """
        deleted = 0
        for path in self._files():
            try:
                path.unlink()
                deleted += 1
            except OSError as exc:
                logger.warning("Could not delete stored result %s: %s", path, exc)
        for path in self.directory.glob("unfinished-*.tmp"):
            with contextlib.suppress(OSError):
                path.unlink()
        return deleted

    def info(self) -> Dict[str, Any]:
        """
        Where the store is and how much it holds.

        Returns:
            ``directory``, ``entries`` (the number of results) and ``bytes``
            (their total size).

        Examples:
            >>> import tempfile
            >>> store = ResultStore(tempfile.mkdtemp())
            >>> store.set("key", 1)
            >>> info = store.info()
            >>> info["entries"], info["bytes"] > 0
            (1, True)
        """
        sizes = []
        for path in self._files():
            with contextlib.suppress(OSError):   # deleted by another process
                sizes.append(path.stat().st_size)
        return {"directory": str(self.directory), "entries": len(sizes), "bytes": sum(sizes)}

    def _files(self):
        """The result files: a SHA-256 in hexadecimal, then ``.json``."""
        return [p for p in self.directory.glob("*.json") if len(p.stem) == 64]
