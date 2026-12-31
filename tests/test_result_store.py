"""Tests for ``provesid.cache.ResultStore`` and for where it keeps its files.

The store replaced a cache whose writes went straight to the final file, whose
in-memory copy could be edited by a caller, and whose keys the callers did not
control. Everything here is offline.
"""

import json
import os
import subprocess
import sys
import tempfile
import threading

import pytest

import provesid
from provesid.cache import ResultStore
from provesid.utils import user_cache_path, user_dataset_path

pytestmark = pytest.mark.unit


@pytest.fixture
def store(tmp_path):
    return ResultStore(tmp_path / "store")


def test_a_result_comes_back_and_a_miss_is_distinguishable(store):
    store.set("scores", {"30879": 0.4936000108718872, "33822": None})
    store.set("nothing", None)
    assert store.get("scores") == (True, {"30879": 0.4936000108718872, "33822": None})
    assert store.get("nothing") == (True, None)
    assert store.get("never stored") == (False, None)


def test_nothing_is_created_until_something_is_stored(store):
    assert store.get("key") == (False, None)
    assert store.info()["entries"] == 0
    assert store.clear() == 0
    assert not store.directory.exists()


def test_editing_a_result_does_not_change_the_stored_one(store):
    """C-2: the old in-memory copy was handed out itself."""
    value = {"30879": 1.0}
    store.set("key", value)
    value["added after"] = 1.0
    store.get("key")[1]["edited"] = 1.0
    assert store.get("key") == (True, {"30879": 1.0})


def test_another_process_finds_the_result(store):
    store.set("key", [1, 2])
    code = ("import sys; from provesid.cache import ResultStore; "
            "print(ResultStore(sys.argv[1]).get('key'))")
    out = subprocess.run([sys.executable, "-c", code, str(store.directory)],
                         capture_output=True, text=True, check=True)
    assert out.stdout.strip() == "(True, [1, 2])"


def test_an_interrupted_write_keeps_the_previous_result(store, monkeypatch):
    """C-3: a write that dies half way must not damage the entry."""
    store.set("key", "old")

    def dies(source, target):
        raise OSError("No space left on device")

    monkeypatch.setattr(os, "replace", dies)
    store.set("key", "new")   # logged, not raised
    monkeypatch.undo()
    assert store.get("key") == (True, "old")
    assert len(list(store.directory.iterdir())) == 1, "the temporary file was left behind"


def test_parallel_writers_and_readers_never_see_half_a_result(store):
    """C-3: every read during the writes is a whole value of one writer."""
    values = [[n] * 20_000 for n in range(4)]
    store.set("key", values[0])
    problems = []

    def write(value):
        for _ in range(15):
            store.set("key", value)

    def read():
        for _ in range(60):
            if store.get("key") not in [(True, value) for value in values]:
                problems.append("damaged read")

    threads = [threading.Thread(target=write, args=(value,)) for value in values]
    threads += [threading.Thread(target=read) for _ in range(2)]
    for thread in threads:
        thread.start()
    for thread in threads:
        thread.join()
    assert problems == []
    assert store.info()["entries"] == 1


@pytest.mark.parametrize("content", ["", "{", "[]", '{"key": "key"}'])
def test_a_damaged_file_is_a_miss_and_is_replaced(store, content, caplog):
    store.set("key", "good")
    path = next(store.directory.iterdir())
    path.write_text(content)
    assert store.get("key") == (False, None)
    assert "unreadable" in caplog.text
    store.set("key", "again")
    assert store.get("key") == (True, "again")


def test_a_directory_that_cannot_be_made_is_logged_not_raised(tmp_path, caplog):
    """A read-only system costs the stored results, not the run."""
    blocker = tmp_path / "file"
    blocker.write_text("")
    store = ResultStore(blocker / "store")
    store.set("key", 1)
    assert "Could not store" in caplog.text


def test_clear_leaves_other_files_alone(store):
    store.set("one", 1)
    store.set("two", 2)
    other = store.directory / "notes.json"
    other.write_text("{}")
    assert store.info()["entries"] == 2
    assert store.clear() == 2
    assert list(store.directory.iterdir()) == [other]


def test_a_file_says_which_key_it_holds(store):
    store.set("LFQSCWFLJHTTHZ-UHFFFAOYSA-N::abc", 1)
    content = json.loads(next(store.directory.iterdir()).read_text())
    assert content == {"key": "LFQSCWFLJHTTHZ-UHFFFAOYSA-N::abc", "value": 1}


def test_the_online_cache_is_gone_from_the_package():
    for name in ("clear_cache", "get_cache_info", "get_all_cache_info", "export_cache",
                 "import_cache", "get_cache_size", "get_service_cache", "CACHE_SERVICES",
                 "CACHE_KEY_VERSION", "set_cache_warning_threshold", "enable_cache_warnings"):
        assert not hasattr(provesid, name)


# --------------------------------------------------------------------------
# Where the files live
# --------------------------------------------------------------------------

def test_default_cache_dir_is_not_the_system_temp_dir(monkeypatch):
    """A cache under /tmp is discarded on reboot; this one is not."""
    monkeypatch.delenv("PROVESID_CACHE_DIR", raising=False)
    default = user_cache_path(ensure_exists=False)
    system_temp = os.path.realpath(tempfile.gettempdir())
    assert not os.path.realpath(default).startswith(system_temp + os.sep)
    assert "provesid" in default.lower()


def test_cache_dir_honours_the_environment_override(monkeypatch, tmp_path):
    monkeypatch.setenv("PROVESID_CACHE_DIR", str(tmp_path / "elsewhere"))
    assert user_cache_path(ensure_exists=False) == str(tmp_path / "elsewhere")
    assert user_cache_path("chebifier", ensure_exists=False) == str(
        tmp_path / "elsewhere" / "chebifier")


def test_cache_dir_is_separate_from_the_dataset_dir(monkeypatch):
    """Predictions and the multi-gigabyte datasets are cleaned independently."""
    monkeypatch.delenv("PROVESID_CACHE_DIR", raising=False)
    monkeypatch.delenv("PROVESID_DATA_DIR", raising=False)
    assert user_cache_path(ensure_exists=False) != user_dataset_path(ensure_exists=False)
