"""The CellMiner data sets this server uses: download, parse once, cache, and load.

CellMiner publishes each processed data set as a ZIP holding one workbook (see :mod:`._tables`). The server
downloads a data set the first time a tool needs it, parses it into a NumPy matrix (rows are genes, compounds or
compound pairs, columns are the 60 cell lines) plus a JSON sidecar with the row annotations and the file facts, and
keeps both in the user cache folder. Nothing from CellMiner ships with the package.
"""

from __future__ import annotations

import json
import math
import os
import re
import threading
import time
import zipfile
from dataclasses import dataclass, field
from datetime import UTC, datetime
from pathlib import Path
from typing import Any, Literal

import numpy as np
import platformdirs
from mcp.server.mcpserver.exceptions import ToolError

from nci60_mcp._http import HttpClient
from nci60_mcp._tables import CELL_LINE, as_text, cell_line_key, clean_header, numbers, read_table

BASE_URL = "https://discover.nci.nih.gov/cellminer/download/processeddataset/"
PARSER_VERSION = 1
LOCK_STALE_AFTER = 15 * 60
# Spellings in the cell line metadata sheet that differ from the data tables beyond punctuation.
CELL_LINE_ALIASES = {"LEHL60": "LEHL60TB", "LCA549": "LCA549ATCC"}

Kind = Literal["compound", "gene", "combination"]


@dataclass(frozen=True)
class DatasetSpec:
    """A CellMiner processed data set."""

    key: str
    zip_name: str
    kind: Kind
    title: str
    values: str
    missing_as_zero: bool = False

    @property
    def url(self) -> str:
        """Download address of the ZIP."""
        return BASE_URL + self.zip_name


DATASETS: dict[str, DatasetSpec] = {
    spec.key: spec
    for spec in (
        DatasetSpec(
            "drug_activity",
            "DTP_NCI60_ZSCORE.zip",
            "compound",
            "Compound activity z scores (DTP NCI-60)",
            "z-score of activity, where activity is the 50% growth-inhibitory concentration as -log10 molar (GI50, "
            "48 h, sulforhodamine B assay), averaged over the experiments that pass CellMiner's quality control; a "
            "higher value means the cell line is more sensitive",
        ),
        DatasetSpec(
            "transcript",
            "nci60_RNA__5_Platform_Gene_Transcript_Average_z_scores.zip",
            "gene",
            "RNA: 5 Platform Gene Transcript, average z scores",
            "z-score of transcript level, averaged over the probes of five microarray platforms that pass CellMiner's "
            "quality control",
        ),
        DatasetSpec(
            "rnaseq",
            "nci60_RNA__RNA_seq_composite_expression.zip",
            "gene",
            "RNA: RNA-seq composite expression",
            "log2(FPKM + 1) of the gene's composite transcript",
        ),
        DatasetSpec(
            "exome_variants",
            "nci60_DNA__Exome_Seq_Protein_function_affecting.zip",
            "gene",
            "DNA: Exome Seq, protein function affecting variants",
            "CellMiner's summed variant percentage for the gene over its protein-function-affecting variants, from 0 "
            "to 100 (the file calls it 'Summation of variants'). CellMiner's page on Genetic variant summation "
            "(https://discover.nci.nih.gov/cellminer/html/variant_summation.html) says the gene value is calculated "
            "from the percent presence of each variant in the cell line, and that several variants in one gene are "
            "combined as 1 - (1 - P1) x (1 - P2) ..., which keeps the value at or below 100. Cells marked '-' in "
            "CellMiner's file are read as 0",
            missing_as_zero=True,
        ),
        DatasetSpec(
            "copy_number",
            "nci60_DNA__Combined_aCGH_gene_summary.zip",
            "gene",
            "DNA: Combined aCGH, gene summary",
            "average log2 ratio of the cell line's DNA to normal DNA for the segment holding the gene, combined from "
            "four platforms; neighbouring genes in one segment share a value",
        ),
        DatasetSpec(
            "methylation",
            "nci60_DNA__Illumina_450K_methylation_Gene_average.zip",
            "gene",
            "DNA: Illumina 450K methylation, gene average",
            "beta value from 0 (unmethylated) to 1 (methylated), averaged over the gene's probes",
        ),
        DatasetSpec(
            "protein_swath",
            "nci60_Protein__SWATH_(Mass_spectrometry)_Protein.zip",
            "gene",
            "Protein: SWATH mass spectrometry",
            "log10 peak area of a proteotypic peptide precursor (SWATH); by default the peptide CellMiner selected "
            "as best for the protein",
        ),
        DatasetSpec(
            "almanac",
            "DTP_NCI60_ALMANAC_COMBO_SCORE.zip",
            "combination",
            "NCI-ALMANAC combination scores",
            "ComboScore: generally, a higher score means the pair slowed growth more than expected from each drug "
            "tested alone",
        ),
    )
}


def utc_now() -> str:
    """Return the current UTC time as an ISO 8601 string with seconds precision."""
    return datetime.now(UTC).replace(microsecond=0).isoformat().replace("+00:00", "Z")


def cache_dir() -> Path:
    """Return the cache folder, creating it if needed."""
    override = os.environ.get("NCI60_MCP_CACHE_DIR")
    folder = Path(override) if override else Path(platformdirs.user_cache_dir("nci60-mcp"))
    folder.mkdir(parents=True, exist_ok=True)
    return folder


@dataclass
class Dataset:
    """A parsed data set in memory."""

    spec: DatasetSpec
    meta: dict[str, Any]
    annotation_columns: list[str]
    annotations: list[list[str | None]]
    values: np.ndarray
    trailing_columns: list[str] = field(default_factory=list)
    trailing: list[list[str | None]] = field(default_factory=list)

    def column(self, name: str) -> list[str | None]:
        """Return one annotation column by name."""
        index = self.annotation_columns.index(name)
        return [row[index] for row in self.annotations]


def _footnote_pmid(path: Path) -> str | None:
    """Return the PMID that CellMiner's footnotes give for the platform, if any."""
    try:
        if path.suffix == ".xlsx":
            import openpyxl

            workbook = openpyxl.load_workbook(path, read_only=True)
            rows = [list(r) for r in workbook["footnotes"].iter_rows(values_only=True)]
            workbook.close()
        else:
            import xlrd

            sheet = xlrd.open_workbook(str(path)).sheet_by_name("footnotes")
            rows = [sheet.row_values(i) for i in range(sheet.nrows)]
    except (KeyError, ValueError):
        return None
    for row in rows:
        text = " ".join(str(c) for c in row if c not in (None, ""))
        match = re.search(r"PMID:\s*(\d+)", text)
        if match:
            return match.group(1)
    return None


def parse_dataset(spec: DatasetSpec, workbook: Path) -> Dataset:
    """Parse one CellMiner workbook into a :class:`Dataset`."""
    table = read_table(workbook)
    missing = 0.0 if spec.missing_as_zero else math.nan
    values = np.array([numbers(row[1], missing_as=missing) for row in table.rows], dtype=np.float64)
    if spec.missing_as_zero:
        nan_tokens = [[str(v).strip().lower() == "na" for v in row[1]] for row in table.rows]
        values[np.array(nan_tokens, dtype=bool)] = np.nan
    meta = {
        **table.meta,
        "cell_lines": table.cell_lines,
        "rows": len(table.rows),
        "pmid": _footnote_pmid(workbook),
        "workbook": workbook.name,
    }
    return Dataset(
        spec=spec,
        meta=meta,
        annotation_columns=table.annotation_columns,
        annotations=[[as_text(v) for v in row[0]] for row in table.rows],
        values=values,
        trailing_columns=table.trailing_columns,
        trailing=[[as_text(v) for v in row[2]] for row in table.rows],
    )


def parse_cell_lines(workbook: Path) -> dict[str, Any]:
    """Read CellMiner's NCI-60 cell line metadata sheet (``NCI60_CELL_LINE_METADATA.xls``)."""
    import xlrd

    sheet = xlrd.open_workbook(str(workbook)).sheet_by_index(0)
    header: list[str] | None = None
    lines: list[dict[str, Any]] = []
    notes: list[str] = []
    for index in range(sheet.nrows):
        row = sheet.row_values(index)
        first = str(row[0]).strip()
        if header is None:
            if first == "Cell Line Name":
                header = [clean_header(c).lower().replace(" ", "_") for c in row]
            continue
        if CELL_LINE.match(first):
            entry = {header[i]: as_text(v) for i, v in enumerate(row) if i < len(header) and header[i]}
            entry["cell_line_name"] = clean_header(first)
            lines.append(entry)
        elif first and first != "Footnotes":
            notes.append(first)
    if header is None:
        raise ToolError(f"{workbook.name} has no 'Cell Line Name' header.")
    return {"lines": lines, "notes": notes}


class DatasetStore:
    """Downloads, parses and serves the data sets, in the background when a tool needs one that is missing."""

    def __init__(self, http: HttpClient | None = None) -> None:
        self.http = http
        self._loaded: dict[str, Dataset] = {}
        self._lock = threading.Lock()
        self._thread: threading.Thread | None = None
        self.status: dict[str, Any] = {"stage": "idle"}

    # Paths -------------------------------------------------------------------------------------------------------
    @staticmethod
    def _paths(key: str) -> tuple[Path, Path]:
        folder = cache_dir() / "parsed"
        return folder / f"{key}.npz", folder / f"{key}.json"

    def is_ready(self, key: str) -> bool:
        """Whether the parsed data set is in the cache."""
        npz, sidecar = self._paths(key)
        if not (npz.exists() and sidecar.exists()):
            return False
        try:
            return json.loads(sidecar.read_text()).get("parser_version") == PARSER_VERSION
        except ValueError:
            return False

    # Download and parse ------------------------------------------------------------------------------------------
    def fetch(self, key: str, *, progress: Any = None) -> dict[str, Any]:
        """Download one data set from CellMiner, parse it and write it to the cache. Returns its metadata."""
        spec = DATASETS[key]
        http = self.http or HttpClient(timeout=300.0)
        raw = cache_dir() / "raw" / spec.zip_name
        download = http.download(spec.url, raw, progress)
        meta = self.install(
            key,
            raw,
            source={
                "url": download.url,
                "zip_sha256": download.sha256,
                "zip_bytes": download.size,
                "download_seconds": download.seconds,
                "downloaded_at": utc_now(),
            },
        )
        if key == "drug_activity":
            self._install_cell_lines(raw)
        return meta

    def install(self, key: str, zip_path: Path, *, source: dict[str, Any]) -> dict[str, Any]:
        """Parse a downloaded ZIP and store the result in the cache."""
        spec = DATASETS[key]
        with zipfile.ZipFile(zip_path) as archive:
            members = [
                n for n in archive.namelist() if n.lower().endswith((".xls", ".xlsx")) and "/documentation/" not in n
            ]
            if len(members) != 1:
                raise ToolError(f"{spec.zip_name} holds {members}, expected one data workbook.")
            target = cache_dir() / "work" / Path(members[0]).name
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(archive.read(members[0]))
        try:
            dataset = parse_dataset(spec, target)
        finally:
            target.unlink(missing_ok=True)
        npz, sidecar = self._paths(key)
        npz.parent.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(npz, values=dataset.values)
        meta = {**dataset.meta, **source, "parser_version": PARSER_VERSION, "parsed_at": utc_now(), "dataset": key}
        sidecar.write_text(
            json.dumps(
                {
                    **meta,
                    "annotation_columns": dataset.annotation_columns,
                    "annotations": dataset.annotations,
                    "trailing_columns": dataset.trailing_columns,
                    "trailing": dataset.trailing,
                }
            )
        )
        with self._lock:
            self._loaded.pop(key, None)
        return meta

    def _install_cell_lines(self, zip_path: Path) -> None:
        with zipfile.ZipFile(zip_path) as archive:
            members = [n for n in archive.namelist() if n.endswith("NCI60_CELL_LINE_METADATA.xls")]
            if not members:
                return
            target = cache_dir() / "work" / "NCI60_CELL_LINE_METADATA.xls"
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(archive.read(members[0]))
        try:
            lines = parse_cell_lines(target)
        finally:
            target.unlink(missing_ok=True)
        (cache_dir() / "parsed" / "cell_lines.json").write_text(json.dumps(lines))

    # Loading -----------------------------------------------------------------------------------------------------
    def load(self, key: str) -> Dataset:
        """Return a parsed data set from memory or the cache (it must be ready)."""
        with self._lock:
            if key in self._loaded:
                return self._loaded[key]
        npz, sidecar = self._paths(key)
        data = json.loads(sidecar.read_text())
        with np.load(npz) as arrays:
            values = arrays["values"]
        dataset = Dataset(
            spec=DATASETS[key],
            meta={
                k: v
                for k, v in data.items()
                if k not in ("annotations", "annotation_columns", "trailing", "trailing_columns")
            },
            annotation_columns=data["annotation_columns"],
            annotations=data["annotations"],
            values=values,
            trailing_columns=data["trailing_columns"],
            trailing=data["trailing"],
        )
        with self._lock:
            self._loaded[key] = dataset
        return dataset

    def cell_lines(self) -> dict[str, Any]:
        """Return CellMiner's cell line metadata (``lines`` and footnote ``notes``), empty before the first download."""
        path = cache_dir() / "parsed" / "cell_lines.json"
        if not path.exists():
            return {"lines": [], "notes": []}
        return json.loads(path.read_text())

    # Background work ---------------------------------------------------------------------------------------------
    def _run(self, keys: list[str]) -> None:
        try:
            with FetchLock(cache_dir()) as lock:
                for number, key in enumerate(keys, 1):
                    if self.is_ready(key):
                        continue
                    self.status = {"stage": "downloading", "dataset": key, "received": 0, "total": None}
                    self.status["position"] = f"{number} of {len(keys)}"

                    def progress(received: int, total: int | None) -> None:
                        self.status.update(received=received, total=total)
                        lock.heartbeat()

                    self.fetch(key, progress=progress)
            self.status = {"stage": "done", "finished_at": utc_now()}
        except Exception as exc:  # noqa: BLE001 - reported to the agent through the status
            self.status = {"stage": "failed", "error": str(exc), "finished_at": utc_now()}

    def require(self, keys: list[str]) -> list[Dataset]:
        """Return the data sets, or start downloading the missing ones in the background and explain the wait."""
        missing = [k for k in keys if not self.is_ready(k)]
        if not missing:
            return [self.load(k) for k in keys]
        if os.environ.get("NCI60_MCP_AUTO_DOWNLOAD", "1") == "0":
            raise ToolError(
                f"The CellMiner data sets {missing} are not on this machine. Run `nci60-mcp download "
                f"{' '.join(missing)}` in a terminal first."
            )
        running = self._thread is not None and self._thread.is_alive()
        if running:
            raise ToolError(
                f"Still downloading CellMiner data ({self.describe()}). Call the tool again in a minute or two."
            )
        lock = FetchLock(cache_dir())
        holder = lock.holder()
        if holder is not None:
            raise ToolError(
                f"This tool needs CellMiner data that is not on this machine yet ({', '.join(missing)}). "
                f"{lock.busy_message(holder)} Call the tool again in a few minutes."
            )
        previous = self.status
        self._thread = threading.Thread(target=self._run, args=(missing,), name="nci60-download", daemon=True)
        self.status = {"stage": "starting", "datasets": missing}
        self._thread.start()
        sizes = ", ".join(f"{k}" for k in missing)
        retry = f" The previous attempt failed: {previous.get('error')}." if previous.get("stage") == "failed" else ""
        raise ToolError(
            f"This tool needs CellMiner data that is not on this machine yet ({sizes}). The server has started "
            "downloading it from CellMiner, whose server is slow (often 100 to 200 KB/s), so this can take a few "
            "minutes. Call the tool again shortly, or run `nci60-mcp download --all` in a terminal ahead of time."
            + retry
        )

    def describe(self) -> str:
        """Summarise the background work in one sentence."""
        s = self.status
        if s.get("stage") == "downloading":
            total = f" of {s['total'] / 1e6:.1f} MB" if s.get("total") else ""
            return f"{s.get('dataset')}, {s.get('received', 0) / 1e6:.1f} MB{total}, data set {s.get('position')}"
        return str(s.get("stage"))


def _process_has_ended(pid: Any) -> bool:
    """Whether the process that wrote a lock is gone. False where that cannot be told (Windows, a lock without a pid)."""
    if os.name != "posix" or not isinstance(pid, int) or pid <= 0:
        return False
    try:
        os.kill(pid, 0)  # signal 0 checks that the process exists and sends nothing
    except ProcessLookupError:
        return True
    except PermissionError:  # the process exists and belongs to another user
        return False
    return False


class FetchLock:
    """A lock file that keeps two processes from downloading into one cache at once.

    The file records the process id of its owner. A lock is abandoned, and taken over by the next download, when its
    owner has ended (a session that closed during a download) or when it has been idle for 15 minutes.
    """

    def __init__(self, folder: Path) -> None:
        folder.mkdir(parents=True, exist_ok=True)
        self.path = folder / "download.lock"

    def holder(self) -> dict[str, Any] | None:
        """Return the lock's content while another download is running, or ``None`` when it is free or abandoned."""
        try:
            idle = time.time() - self.path.stat().st_mtime
            text = self.path.read_text()
        except FileNotFoundError:
            return None
        try:
            info = json.loads(text)
        except ValueError:
            info = None
        info = info if isinstance(info, dict) else {}
        if idle > LOCK_STALE_AFTER or _process_has_ended(info.get("pid")):
            return None
        return info

    def busy_message(self, holder: dict[str, Any]) -> str:
        """Describe the download that holds the lock."""
        owner = f" (process id {holder['pid']}, started {holder.get('started_at')})" if holder.get("pid") else ""
        return f"Another process is downloading CellMiner data into this cache{owner}. Lock file: {self.path}."

    def __enter__(self) -> FetchLock:
        for _ in range(2):
            try:
                fd = os.open(self.path, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o644)
            except FileExistsError:
                holder = self.holder()
                if holder is not None:
                    raise ToolError(self.busy_message(holder)) from None
                # Abandoned: remove the lock and the partial downloads its owner left behind, then try again.
                self.path.unlink(missing_ok=True)
                for partial in (self.path.parent / "raw").glob("*.partial"):
                    partial.unlink(missing_ok=True)
                continue
            with os.fdopen(fd, "w") as handle:
                json.dump({"pid": os.getpid(), "started_at": utc_now()}, handle)
            return self
        raise ToolError(f"Could not take the download lock {self.path}.")

    def heartbeat(self) -> None:
        """Mark the download as still alive."""
        if self.path.exists():
            os.utime(self.path)

    def __exit__(self, *exc: object) -> None:
        self.path.unlink(missing_ok=True)


def cell_line_index(names: list[str], metadata: list[dict[str, Any]]) -> list[dict[str, Any] | None]:
    """Match each data-table cell line name to its metadata entry."""
    by_key = {}
    for entry in metadata:
        key = cell_line_key(entry["cell_line_name"])
        by_key[CELL_LINE_ALIASES.get(key, key)] = entry
    return [by_key.get(cell_line_key(n)) for n in names]


_store: DatasetStore | None = None


def get_store() -> DatasetStore:
    """Return the shared store."""
    global _store
    if _store is None:
        _store = DatasetStore()
    return _store


def use_store(store: DatasetStore | None) -> None:
    """Replace the shared store (used by tests)."""
    global _store
    _store = store


def status_dict(store: DatasetStore) -> dict[str, Any]:
    """Describe which data sets are in the cache and what the background work is doing."""
    datasets = {}
    for key, spec in DATASETS.items():
        entry: dict[str, Any] = {"title": spec.title, "ready": store.is_ready(key)}
        if entry["ready"]:
            sidecar = DatasetStore._paths(key)[1]
            data = json.loads(sidecar.read_text())
            entry.update({k: data.get(k) for k in ("version", "date", "rows", "downloaded_at", "zip_bytes")})
        datasets[key] = entry
    return {"cache": str(cache_dir()), "datasets": datasets, "background": dict(store.status)}
