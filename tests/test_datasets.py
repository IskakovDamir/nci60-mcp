import json
import math
import os
import subprocess
import sys
import threading
import time

import numpy as np
import pytest
from mcp.server.mcpserver.exceptions import ToolError

from nci60_mcp import _datasets
from nci60_mcp._datasets import DATASETS, DatasetStore, FetchLock, cell_line_index, status_dict

from .synthetic import CELL_LINES, DRUG_A, GENE_A


def test_install_parses_every_dataset(store):
    for key in DATASETS:
        assert store.is_ready(key), key
        dataset = store.load(key)
        assert dataset.values.shape[1] == 60
        assert dataset.meta["version"] == "9.99"
        assert dataset.meta["cell_lines"] == CELL_LINES


def test_drug_values_and_annotations(store):
    drug = store.load("drug_activity")
    assert drug.column("NSC #") == ["900001", "900002", "900003", "900004"]
    assert drug.column("Drug name")[0] == "Testamycin"
    assert np.allclose(drug.values[0], DRUG_A)
    assert math.isnan(drug.values[1][3])
    assert drug.trailing[0] == ["12", "10"]
    assert drug.column("Mechanism of action")[2] is None


def test_exome_reads_dashes_as_zero_and_other_sets_as_missing(store):
    exome = store.load("exome_variants")
    rna = store.load("transcript")
    rnaseq = store.load("rnaseq")
    assert not np.isnan(exome.values).any()
    assert (exome.values[1] == 0.0).sum() == 59  # VARB: one line with a variant, 59 cells marked "-"
    assert math.isnan(rna.values[0][5])
    assert math.isnan(rnaseq.values[0][5])
    assert np.allclose(np.delete(rna.values[0], 5), np.delete(GENE_A, 5))


def test_pmid_from_footnotes(store):
    assert store.load("transcript").meta["pmid"] == "12345678"
    assert store.load("protein_swath").meta["pmid"] == "25730263"
    assert store.load("drug_activity").meta["pmid"] is None


def test_cell_line_metadata_matches_all_60_names(store):
    metadata = store.cell_lines()
    matched = cell_line_index(CELL_LINES, metadata["lines"])
    assert all(m is not None for m in matched)
    assert matched[CELL_LINES.index("LE:HL-60(TB)")]["cell_line_name"] == "LE:HL_60"
    assert matched[CELL_LINES.index("ME:LOX IMVI")]["cell_line_name"] == "ME:LOXIMVI"
    assert "h ME:LOXIMVI is amelanotic." in metadata["notes"]


def test_fetch_downloads_from_cellminer_and_installs(isolated_cache, cellminer):
    store = DatasetStore(http=cellminer.client())
    meta = store.fetch("drug_activity")
    assert meta["url"] == DATASETS["drug_activity"].url
    assert meta["zip_bytes"] > 0 and len(meta["zip_sha256"]) == 64
    assert store.is_ready("drug_activity")
    assert len(store.cell_lines()["lines"]) == 60
    request = cellminer.requests[-1]
    assert request.headers["user-agent"].startswith("nci60-mcp (")


def test_require_downloads_in_the_background_then_serves(isolated_cache, cellminer):
    store = DatasetStore(http=cellminer.client())
    with pytest.raises(ToolError, match="started downloading"):
        store.require(["drug_activity", "transcript"])
    store._thread.join(timeout=30)
    assert store.status["stage"] == "done", store.status
    drug, rna = store.require(["drug_activity", "transcript"])
    assert drug.spec.key == "drug_activity" and rna.spec.key == "transcript"


def test_require_reports_a_failed_download(isolated_cache, cellminer):
    cellminer.files.clear()
    store = DatasetStore(http=cellminer.client())
    with pytest.raises(ToolError):
        store.require(["almanac"])
    store._thread.join(timeout=30)
    assert store.status["stage"] == "failed"
    with pytest.raises(ToolError, match="previous attempt failed"):
        store.require(["almanac"])
    store._thread.join(timeout=30)


def test_auto_download_can_be_turned_off(monkeypatch):
    monkeypatch.setenv("NCI60_MCP_AUTO_DOWNLOAD", "0")
    with pytest.raises(ToolError, match="nci60-mcp download almanac"):
        DatasetStore().require(["almanac"])


def _pid_of_a_process_that_has_ended() -> int:
    process = subprocess.Popen([sys.executable, "-c", "pass"])
    process.wait()
    return process.pid


def _leave_lock(cache, text: str):
    """Write a lock file that nobody holds and the partial download that a session leaves when it ends mid-download."""
    (cache / "raw").mkdir(parents=True, exist_ok=True)
    partial = cache / "raw" / (DATASETS["almanac"].zip_name + ".partial")
    partial.write_bytes(b"half a file")
    (cache / "download.lock").write_text(text)
    return partial


def _lock_text(pid: int) -> str:
    return json.dumps({"pid": pid, "started_at": "2030-01-02T00:00:00Z"})


def test_lock_names_its_holder_and_is_free_again_afterwards(isolated_cache):
    lock = isolated_cache / "download.lock"
    with FetchLock(isolated_cache):
        assert json.loads(lock.read_text())["pid"] == os.getpid()
    assert lock.read_text() == ""  # the file stays, and nothing in it names a holder
    with FetchLock(isolated_cache):
        pass


def test_lock_of_a_live_process_holds_however_old_its_file_is(isolated_cache, other_download):
    # A download that stalls, or a laptop that sleeps, leaves the file untouched for a long time.
    partial = isolated_cache / "raw" / "being_written.zip.partial"
    partial.parent.mkdir(parents=True)
    partial.write_bytes(b"the other process is writing this")
    hour_ago = time.time() - 3600
    os.utime(isolated_cache / "download.lock", (hour_ago, hour_ago))
    with pytest.raises(ToolError, match=f"Another process is downloading .*process id {other_download.pid},"):
        FetchLock(isolated_cache).__enter__()
    assert partial.exists()
    assert json.loads((isolated_cache / "download.lock").read_text())["pid"] == other_download.pid


def test_lock_of_a_process_that_was_killed_is_free_at_once(isolated_cache, other_download):
    partial = isolated_cache / "raw" / (DATASETS["almanac"].zip_name + ".partial")
    partial.parent.mkdir(parents=True)
    partial.write_bytes(b"half a file")
    other_download.kill()
    other_download.wait()
    with FetchLock(isolated_cache):
        assert json.loads((isolated_cache / "download.lock").read_text())["pid"] == os.getpid()
        assert not partial.exists()


@pytest.mark.parametrize("text", ["", "garbage", "[]", '{"pid": "12"}', "a live process", "a process that has ended"])
def test_lock_file_that_nobody_holds_never_blocks(isolated_cache, text):
    # The file's text is information only: an unreadable text, or the process id of a process that holds no lock (the
    # test's own, or one that has ended), must not keep a download out.
    pids = {"a live process": os.getpid, "a process that has ended": _pid_of_a_process_that_has_ended}
    partial = _leave_lock(isolated_cache, _lock_text(pids[text]()) if text in pids else text)
    with FetchLock(isolated_cache):
        assert json.loads((isolated_cache / "download.lock").read_text())["pid"] == os.getpid()
        assert not partial.exists()


def test_processes_that_start_together_never_hold_the_lock_at_once(isolated_cache, lock_worker):
    rounds, ended = 40, _pid_of_a_process_that_has_ended()
    workers = [lock_worker(seconds=0.02, rounds=rounds) for _ in range(6)]
    for number in range(rounds):
        _leave_lock(isolated_cache, _lock_text(ended))  # each round starts from the lock file of a process that ended
        (isolated_cache.parent / f"go{number}").touch()
        held = []
        for worker in workers:
            line = worker.stdout.readline()
            if line.startswith("entered"):
                line = worker.stdout.readline()
                held.append(tuple(float(moment) for moment in line.split()[1:]))
            else:
                assert line.startswith("refused Another process"), line
        held.sort()
        assert held, number
        assert all(left <= entered for (_, left), (entered, _) in zip(held, held[1:], strict=False)), (number, held)


def test_require_downloads_after_a_session_that_ended_mid_download(isolated_cache, cellminer):
    _leave_lock(isolated_cache, _lock_text(_pid_of_a_process_that_has_ended()))
    store = DatasetStore(http=cellminer.client())
    with pytest.raises(ToolError, match="started downloading"):
        store.require(["almanac"])
    store._thread.join(timeout=30)
    assert store.status["stage"] == "done", store.status
    assert store.require(["almanac"])[0].spec.key == "almanac"


def test_require_says_so_when_another_process_is_downloading(isolated_cache, cellminer, other_download):
    store = DatasetStore(http=cellminer.client())
    with pytest.raises(ToolError, match="Another process") as error:
        store.require(["almanac"])
    assert "started downloading" not in str(error.value) and f"process id {other_download.pid}," in str(error.value)
    assert store._thread is None and store.status == {"stage": "idle"}
    assert cellminer.requests == []


def test_two_tool_calls_at_once_start_one_download(isolated_cache, cellminer, monkeypatch):
    # A slow cache folder widens the moment between the check for a running download and its start, and CellMiner
    # answers only after both calls have theirs, so the download is running while the answers are read.
    plain_cache_dir, plain_handler, answered = _datasets.cache_dir, cellminer.handler, threading.Event()

    def slow_cache_dir():
        time.sleep(0.02)
        return plain_cache_dir()

    def late_handler(request):
        answered.wait(timeout=30)
        return plain_handler(request)

    monkeypatch.setattr(_datasets, "cache_dir", slow_cache_dir)
    cellminer.handler = late_handler
    store = DatasetStore(http=cellminer.client())
    together, messages = threading.Barrier(2), []

    def call():
        together.wait(timeout=30)
        try:
            store.require(["drug_activity"])
        except ToolError as error:
            messages.append(str(error))

    calls = [threading.Thread(target=call) for _ in range(2)]
    for thread in calls:
        thread.start()
    for thread in calls:
        thread.join(timeout=30)
    try:
        first, second = sorted(messages, key=lambda message: "started downloading" not in message)
        assert "started downloading" in first
        assert second.startswith("Still downloading CellMiner data ("), second
        assert "failed" not in second and "process" not in second
        assert store.status["stage"] in ("starting", "downloading"), store.status
        assert status_dict(store)["background"]["stage"] in ("starting", "downloading")
    finally:
        # Let the download finish before the test ends, also when an assertion above failed. A thread still running
        # after the test would find the cache folder once the test's setting is undone, which is the user's own cache.
        answered.set()
        for thread in (store._thread, *calls):
            if thread is not None:
                thread.join(timeout=30)
    assert store.status["stage"] == "done", store.status
    assert len(cellminer.requests) == 1
    assert store.require(["drug_activity"])[0].spec.key == "drug_activity"


def test_require_names_this_server_when_its_own_process_holds_the_lock(isolated_cache, cellminer):
    store = DatasetStore(http=cellminer.client())
    with FetchLock(isolated_cache):  # a download in this process that this store did not start
        with pytest.raises(ToolError, match="This server is already downloading CellMiner data") as error:
            store.require(["almanac"])
    assert "Another process" not in str(error.value) and "process id" not in str(error.value)
    assert store._thread is None and store.status == {"stage": "idle"} and cellminer.requests == []


def test_require_starts_again_while_the_thread_of_a_failed_download_is_ending(isolated_cache, cellminer):
    # The download thread sets the status and ends a moment later. A call in that moment must not read
    # "Still downloading (failed)".
    store = DatasetStore(http=cellminer.client())
    ending = threading.Event()
    store._thread = threading.Thread(target=ending.wait, args=(30,), daemon=True)
    store._thread.start()
    store.status = {"stage": "failed", "error": "CellMiner did not answer"}
    try:
        with pytest.raises(ToolError, match="started downloading .*previous attempt failed: CellMiner did not answer"):
            store.require(["almanac"])
    finally:
        ending.set()
        store._thread.join(timeout=30)
    assert store.status["stage"] == "done", store.status


def test_status_lists_ready_datasets(store):
    status = status_dict(store)
    assert status["datasets"]["drug_activity"]["ready"] is True
    assert status["datasets"]["drug_activity"]["version"] == "9.99"


def test_exome_value_is_described_as_cellminers_variant_percentage():
    text = DATASETS["exome_variants"].values
    assert "summed variant percentage" in text and "percent presence of each variant" in text
    assert "https://discover.nci.nih.gov/cellminer/html/variant_summation.html" in text
    assert "probability that the gene carries" not in text
