"""Read CellMiner's processed data workbooks (.xls and .xlsx).

Every processed data set comes as a workbook whose first sheet starts with a few lines about the file (CellMiner
address, data set title, CellMiner database version, genome version, date), then a table title, then one header row:
some annotation columns (gene or compound), one column per NCI-60 cell line named like ``BR:MCF7``, and sometimes a
few trailing columns. Header names carry footnote letters (``Gene name d``), which are removed here. Missing values
are written ``-``, ``na``, ``NA`` or left empty.
"""

from __future__ import annotations

import math
import re
from collections.abc import Iterable, Iterator
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

CELL_LINE = re.compile(r"^[A-Z]{2,3}:\S")
_FOOTNOTE = re.compile(r"\s+[a-z](?:\s*,\s*[a-z])*$")
MISSING = {"", "-", "na", "NA", "n/a", "N/A"}
META_KEYS = {
    "cellminer database version:": "version",
    "date:": "date",
    "human genome version:": "genome",
    "download normalized data set:": "title",
    "download normalized data:": "title",
    "download genomic data:": "title",
}


class TableFormatError(ValueError):
    """The workbook does not have the layout this reader expects."""


def clean_header(text: Any) -> str:
    """Strip whitespace and a trailing footnote letter from a header cell, for example ``Gene name d``."""
    value = "" if text is None else str(text).strip()
    return _FOOTNOTE.sub("", value).strip()


def cell_line_key(name: str) -> str:
    """Return a key that matches the spellings CellMiner uses for one cell line (``BR:MDA-MB-231``, ``BR:MDA_MB_231``)."""
    return re.sub(r"[^A-Z0-9]", "", name.upper())


@dataclass
class Table:
    """One CellMiner table: file facts, column names and rows."""

    meta: dict[str, str]
    annotation_columns: list[str]
    cell_lines: list[str]
    trailing_columns: list[str]
    rows: list[tuple[list[Any], list[Any], list[Any]]] = field(default_factory=list)


def _rows(path: Path) -> Iterator[list[Any]]:
    if path.suffix.lower() == ".xlsx":
        import openpyxl

        workbook = openpyxl.load_workbook(path, read_only=True, data_only=True)
        try:
            sheet = workbook[workbook.sheetnames[0]]
            for row in sheet.iter_rows(values_only=True):
                yield list(row)
        finally:
            workbook.close()
    elif path.suffix.lower() == ".xls":
        import xlrd

        book = xlrd.open_workbook(str(path), on_demand=True)
        try:
            sheet = book.sheet_by_index(0)
            for index in range(sheet.nrows):
                yield sheet.row_values(index)
        finally:
            book.release_resources()
    else:
        raise TableFormatError(f"{path.name} is neither .xls nor .xlsx.")


def read_table(path: Path) -> Table:
    """Read the first sheet of a CellMiner workbook."""
    meta: dict[str, str] = {}
    table: Table | None = None
    first = last = 0
    for raw in _rows(Path(path)):
        if table is None:
            cells = [clean_header(c) for c in raw]
            key = cells[0].lower() if cells else ""
            if key in META_KEYS and len(cells) > 1 and cells[1]:
                meta[META_KEYS[key]] = cells[1]
                continue
            positions = [i for i, c in enumerate(cells) if CELL_LINE.match(c)]
            if len(positions) >= 50:
                first, last = positions[0], positions[-1] + 1
                table = Table(
                    meta=meta,
                    annotation_columns=cells[:first],
                    cell_lines=cells[first:last],
                    trailing_columns=[c for c in cells[last:] if c],
                )
            continue
        if not raw or all(c in (None, "") for c in raw):
            continue
        row = list(raw) + [None] * (last + len(table.trailing_columns) - len(raw))
        table.rows.append((row[:first], row[first:last], row[last : last + len(table.trailing_columns)]))
    if table is None:
        raise TableFormatError(f"{Path(path).name} has no header row with NCI-60 cell line columns.")
    return table


def to_number(value: Any, *, missing_as: float = math.nan) -> float:
    """Convert a cell to a float; CellMiner's missing markers become ``missing_as``."""
    if value is None:
        return missing_as
    if isinstance(value, int | float):
        return float(value)
    text = str(value).strip()
    if text in MISSING:
        return missing_as
    try:
        return float(text)
    except ValueError as exc:
        raise TableFormatError(f"Unexpected value {value!r} in a numeric column.") from exc


def as_text(value: Any) -> str | None:
    """Convert an annotation cell to text, turning CellMiner's placeholders into ``None``."""
    if value is None:
        return None
    if isinstance(value, float) and value.is_integer():
        value = int(value)
    text = str(value).strip()
    return None if text in MISSING else text


def numbers(values: Iterable[Any], *, missing_as: float = math.nan) -> list[float]:
    """Convert a row of cells to floats."""
    return [to_number(v, missing_as=missing_as) for v in values]
