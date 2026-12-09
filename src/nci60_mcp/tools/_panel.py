"""The NCI-60 panel itself and the state of the local data."""

from __future__ import annotations

from typing import Any

from nci60_mcp._datasets import get_store, status_dict
from nci60_mcp.mcp import READS_CELLMINER, READS_LOCAL_CACHE, mcp
from nci60_mcp.tools._common import cell_line_facts, require, source


@mcp.tool(annotations=READS_CELLMINER)
def list_cell_lines() -> dict[str, Any]:
    """List the 60 NCI-60 cell lines with tissue of origin, histology, age, sex, p53 status and doubling time.

    Returns
    -------
    dict
        The cell lines as CellMiner names them in its data tables, CellMiner's metadata for each, its footnotes
        (for example that ME:MDA-MB-435 behaves as a melanoma line) and the source block.
    """
    (drugs,) = require("drug_activity")
    names = drugs.meta["cell_lines"]
    lines = []
    for name, fact in zip(names, cell_line_facts(names), strict=True):
        entry = {"cell_line": name}
        if fact:
            entry.update({k: v for k, v in fact.items() if k != "cell_line_name" and v is not None})
        lines.append(entry)
    return {
        "cell_lines": lines,
        "tissues": sorted({line.get("tissue_of_origin") for line in lines if line.get("tissue_of_origin")}),
        "metadata_notes": get_store().cell_lines().get("notes", []),
        "source": source(drugs),
    }


@mcp.tool(annotations=READS_LOCAL_CACHE)
def dataset_status() -> dict[str, Any]:
    """Show which CellMiner data sets are on this machine, their CellMiner version and any download in progress.

    Returns
    -------
    dict
        For each data set: whether it is ready, the CellMiner version and file date, row count and download date;
        plus the cache folder, the state of the background download and the source block for the data sets that
        are on this machine.
    """
    store = get_store()
    status = status_dict(store)
    ready = [store.load(key) for key, entry in status["datasets"].items() if entry["ready"]]
    return {**status, "source": source(*ready)}
