import json
import math
import os
import subprocess
import sys
import time

import numpy as np
import pytest
from mcp.server.mcpserver.exceptions import ToolError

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


def test_lock_blocks_a_second_download_and_expires(isolated_cache):
    with FetchLock(isolated_cache):
        with pytest.raises(ToolError, match="Another process"):
            FetchLock(isolated_cache).__enter__()
    lock = isolated_cache / "download.lock"
    lock.write_text(json.dumps({"pid": 1}))
    old = time.time() - 3600
    os.utime(lock, (old, old))
    with FetchLock(isolated_cache):
        pass
    assert not lock.exists()


def _pid_of_a_process_that_has_ended() -> int:
    process = subprocess.Popen([sys.executable, "-c", "pass"])
    process.wait()
    return process.pid


def _leave_lock(cache, pid: int):
    """Write the lock and the partial download that a session leaves behind when it ends mid-download."""
    (cache / "raw").mkdir(parents=True, exist_ok=True)
    partial = cache / "raw" / (DATASETS["almanac"].zip_name + ".partial")
    partial.write_bytes(b"half a file")
    (cache / "download.lock").write_text(json.dumps({"pid": pid, "started_at": "2030-01-02T00:00:00Z"}))
    return partial


def test_lock_of_a_process_that_has_ended_is_taken_over(isolated_cache):
    partial = _leave_lock(isolated_cache, _pid_of_a_process_that_has_ended())
    with FetchLock(isolated_cache):
        assert json.loads((isolated_cache / "download.lock").read_text())["pid"] == os.getpid()
        assert not partial.exists()
    assert not (isolated_cache / "download.lock").exists()


def test_require_downloads_after_a_session_that_ended_mid_download(isolated_cache, cellminer):
    _leave_lock(isolated_cache, _pid_of_a_process_that_has_ended())
    store = DatasetStore(http=cellminer.client())
    with pytest.raises(ToolError, match="started downloading"):
        store.require(["almanac"])
    store._thread.join(timeout=30)
    assert store.status["stage"] == "done", store.status
    assert store.require(["almanac"])[0].spec.key == "almanac"


def test_require_says_so_when_another_process_is_downloading(isolated_cache, cellminer):
    _leave_lock(isolated_cache, os.getpid())  # a process that is alive
    store = DatasetStore(http=cellminer.client())
    with pytest.raises(ToolError, match="Another process") as error:
        store.require(["almanac"])
    assert "started downloading" not in str(error.value) and str(os.getpid()) in str(error.value)
    assert store._thread is None and store.status == {"stage": "idle"}


def test_status_lists_ready_datasets(store):
    status = status_dict(store)
    assert status["datasets"]["drug_activity"]["ready"] is True
    assert status["datasets"]["drug_activity"]["version"] == "9.99"


def test_exome_value_is_described_as_cellminers_variant_percentage():
    text = DATASETS["exome_variants"].values
    assert "summed variant percentage" in text and "percent presence of each variant" in text
    assert "https://discover.nci.nih.gov/cellminer/html/variant_summation.html" in text
    assert "probability that the gene carries" not in text
