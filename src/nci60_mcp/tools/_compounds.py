"""Compound tools: search, activity across the panel, NCI-ALMANAC combinations."""

from __future__ import annotations

import re
from typing import Any

import numpy as np
from mcp.server.mcpserver.exceptions import ToolError

from nci60_mcp.mcp import READS_CELLMINER, mcp
from nci60_mcp.tools._common import (
    CLINICAL_STATUSES,
    ClinicalStatus,
    choice,
    compound_label,
    find_cell_line,
    find_compound,
    normalise_nsc,
    per_line,
    require,
    source,
)


def _as_count(value: Any) -> int:
    return value if isinstance(value, int) else 0


@mcp.tool(annotations=READS_CELLMINER)
def search_compounds(
    query: str | int, limit: int = 20, clinical_status: ClinicalStatus | None = None
) -> dict[str, Any]:
    """Find NCI-60 compounds by NSC number, name or mechanism of action code, among those with activity z-scores.

    Parameters
    ----------
    query : str | int
        An NSC number (609699, "609699" or "NSC 609699"), part of a name ("topotecan") or a mechanism code ("TOP1",
        "EGFR").
    limit : int
        Number of compounds to return, 1 to 100.
    clinical_status : str | None
        'FDA approved' or 'Clinical trial' to keep only those compounds.

    Returns
    -------
    dict
        Matching compounds with NSC, name, clinical status, mechanism of action and the number of experiments
        behind the z-scores, plus notes and the source block. An exact NSC match comes first, then names that start
        with the query, names that contain it and mechanism codes; within each group the compound with more
        experiments after quality control comes first.
    """
    text = str(query).strip()
    if len(text) < 2:
        raise ToolError("Give at least two characters.")
    if not 1 <= limit <= 100:
        raise ToolError("limit must be between 1 and 100.")
    status = None if clinical_status is None else choice("clinical_status", clinical_status, CLINICAL_STATUSES)
    (drugs,) = require("drug_activity")
    nscs = drugs.column("NSC #")
    names = drugs.column("Drug name")
    moas = drugs.column("Mechanism of action")
    statuses = drugs.column("Clinical status")
    lowered = text.lower()
    exact_nsc = None
    try:
        exact_nsc = normalise_nsc(text)
    except ToolError:
        pass
    hits: list[tuple[int, int]] = []
    for i, (nsc, name, moa) in enumerate(zip(nscs, names, moas, strict=True)):
        if status is not None and statuses[i] != status:
            continue
        if exact_nsc and nsc == exact_nsc:
            hits.append((0, i))
        elif name and lowered in name.lower():
            hits.append((1 if name.lower().startswith(lowered) else 2, i))
        elif moa and lowered in {part.strip() for part in re.split(r"[|:,]", moa.lower())}:
            hits.append((3, i))
    found = [(rank, compound_label(drugs, i)) for rank, i in hits]
    # Within a relevance rank the entry that rests on more experiments comes first.
    found.sort(key=lambda f: (f[0], -_as_count(f[1].get("experiments_after_qc")), str(f[1].get("name", "")).lower()))
    hint = (
        [
            "No compound matched. CellMiner's name for a compound can differ from its common name, a compound "
            "without an experiment that passed CellMiner's quality control is absent from the activity data, and "
            "a search by NSC number is exact."
        ]
        if not found
        else []
    )
    return {
        "query": text,
        "matches": len(found),
        "compounds": [label for _, label in found[:limit]],
        "notes": [
            *hint,
            f"Searched the {len(nscs):,} compounds that have activity z-scores in CellMiner (compounds whose NCI-60 "
            "experiments pass CellMiner's quality control).",
            "Mechanism of action codes are CellMiner's (for example TOP1 for topoisomerase 1 inhibitors, or "
            "PK:EGFR,ERBB2 for a protein kinase inhibitor). A compound matches when the query equals one of the "
            "parts of its code, which CellMiner separates with '|', ':' and ','.",
        ],
        "source": source(drugs),
    }


@mcp.tool(annotations=READS_CELLMINER)
def get_drug_activity(nsc: str | int, cell_line: str | None = None) -> dict[str, Any]:
    """Return a compound's activity z-scores across the 60 NCI-60 cell lines, with the most and least sensitive lines.

    A higher z-score means the cell line is more sensitive (activity is the GI50 as -log10 molar).

    Parameters
    ----------
    nsc : str | int
        The compound's NSC number, for example 609699 or "NSC 609699" for topotecan.
    cell_line : str | None
        Return the value for this cell line only, for example "SF-268", "SF268" or "CNS:SF_268". The line has to be
        one of the 60; `list_cell_lines` gives their names.

    Returns
    -------
    dict
        The compound, the z-score for each cell line with its tissue, the number of lines with data, the five most
        and least sensitive lines, and the source block. With `cell_line`, the z-score for that line alone.
    """
    (drugs,) = require("drug_activity")
    row = find_compound(drugs, nsc)
    values = drugs.values[row]
    lines = per_line(drugs, values)
    measured = [entry for entry in lines if entry["value"] is not None]
    ranked = sorted(measured, key=lambda e: -e["value"])
    notes = [
        "Values are z-scores across the cell lines with data. They compare the lines with each other for this "
        "compound and carry no concentration: CellMiner's z-score file holds no GI50 values.",
    ]
    if cell_line is not None:
        entry = lines[find_cell_line(drugs.meta["cell_lines"], cell_line)]
        if entry["value"] is None:
            notes.append(f"CellMiner has no activity value for this compound in {entry['cell_line']}.")
        return {
            "compound": compound_label(drugs, row),
            "cell_line": entry["cell_line"],
            "cell_lines_with_data": len(measured),
            "activity": [entry],
            "notes": notes,
            "source": source(drugs),
        }
    return {
        "compound": compound_label(drugs, row),
        "cell_lines_with_data": len(measured),
        "most_sensitive": ranked[:5],
        "least_sensitive": ranked[-5:][::-1],
        "activity": lines,
        "notes": notes,
        "source": source(drugs),
    }


@mcp.tool(annotations=READS_CELLMINER)
def get_almanac_combination(nsc_a: str | int, nsc_b: str | int) -> dict[str, Any]:
    """Return NCI-ALMANAC combination scores for a pair of compounds across the NCI-60 cell lines.

    Parameters
    ----------
    nsc_a, nsc_b : str | int
        The two compounds' NSC numbers, in any order.

    Returns
    -------
    dict
        One record for each row of CellMiner's file that holds the pair, in file order, with the two compounds, the
        ComboScore for each cell line and summary counts, plus notes and the source block. CellMiner's file lists
        some pairs twice, once for each order of the two compounds, with different scores; both rows are returned.
    """
    (almanac,) = require("almanac")
    a, b = normalise_nsc(nsc_a), normalise_nsc(nsc_b)
    first, second = almanac.column("NSC #1"), almanac.column("NSC #2")
    rows = [i for i, (x, y) in enumerate(zip(first, second, strict=True)) if {x, y} == {a, b}]
    if not rows:
        partners = sorted(
            {y for x, y in zip(first, second, strict=True) if x == a}
            | {x for x, y in zip(first, second, strict=True) if y == a}
        )
        raise ToolError(
            f"NCI-ALMANAC has no combination of NSC {a} and NSC {b}."
            + (
                f" NSC {a} was combined with {len(partners)} compounds, for example {partners[:10]}."
                if partners
                else ""
            )
        )
    records = []
    for row in rows:
        annotation = almanac.annotations[row]
        values = almanac.values[row]
        measured = values[~np.isnan(values)]
        lines = per_line(almanac, values)
        ranked = sorted((e for e in lines if e["value"] is not None), key=lambda e: -e["value"])
        records.append(
            {
                "table_row": row + 1,
                "pair": [
                    {
                        "nsc": annotation[0],
                        "name": annotation[1],
                        "clinical_status": annotation[2],
                        "mechanism_of_action": annotation[3],
                    },
                    {
                        "nsc": annotation[4],
                        "name": annotation[5],
                        "clinical_status": annotation[6],
                        "mechanism_of_action": annotation[7],
                    },
                ],
                "cell_lines_with_data": int(measured.size),
                "mean_score": round(float(measured.mean()), 2) if measured.size else None,
                "lines_with_positive_score": int((measured > 0).sum()),
                "highest_scores": ranked[:5],
                "scores": lines,
            }
        )
    notes = [
        "ComboScore: generally, a higher score means the pair slowed growth more than expected from each "
        "compound tested alone (CellMiner's definition).",
    ]
    if len(rows) > 1:
        both_orders = len({(first[row], second[row]) for row in rows}) > 1
        same = all(np.array_equal(almanac.values[rows[0]], almanac.values[row], equal_nan=True) for row in rows[1:])
        notes.append(
            f"CellMiner's NCI-ALMANAC file has {len(rows)} rows for this pair"
            + (", one for each order of the two compounds" if both_orders else "")
            + f", and their scores {'are the same' if same else 'differ'}. Each row is returned as its own record "
            "in file order. `table_row` is the row's position among the data rows of CellMiner's table, and `pair` "
            "gives the order of the two compounds in that row."
        )
    return {"rows_for_pair": len(rows), "records": records, "notes": notes, "source": source(almanac)}
