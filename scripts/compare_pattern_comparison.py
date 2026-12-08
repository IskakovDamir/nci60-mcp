"""Compare the server's correlations with the output of CellMiner's Pattern comparison tool.

Usage: python scripts/compare_pattern_comparison.py FOLDER

FOLDER holds the unpacked ``PatternComparison`` folder that CellMiner e-mails (one ``<NSC>_PatternComparison.xls``
per compound). The server's data come from the user cache (``nci60-mcp download``). The script prints a JSON summary
for docs/acceptance.md and changes nothing.

Two comparisons are made for each compound, against the gene transcript (microarray) block of CellMiner's "All" sheet:

- registered: the server's compound activity (its own files) against its transcript data, as the acceptance
  criteria fixed on 2026-12-08 describe;
- same_input: CellMiner's own input pattern (the "Input pattern" sheet) against the server's transcript data. This
  check was added after the reference arrived, because the reference turned out to use an older CellMiner database
  than the server's files; it separates the calculation from changes in the compound data.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import xlrd

from nci60_mcp._datasets import DatasetStore
from nci60_mcp._stats import correlate_rows

TOLERANCE = 0.005
TRANSCRIPT_R, TRANSCRIPT_P, TRANSCRIPT_GENE = 23, 24, 25
FIRST_ROW = 13


def read_reference(path: Path) -> dict:
    """Read the file facts, the transcript correlations and the input pattern from one workbook."""
    book = xlrd.open_workbook(str(path), on_demand=True)
    sheet = book.sheet_by_name("All")
    meta = {sheet.cell_value(i, 0).strip().rstrip(":"): str(sheet.cell_value(i, 1)).strip() for i in range(0, 9)}
    genes: dict[str, tuple[float, float]] = {}
    for i in range(FIRST_ROW, sheet.nrows):
        row = sheet.row_values(i)
        gene, r, p = row[TRANSCRIPT_GENE], row[TRANSCRIPT_R], row[TRANSCRIPT_P]
        if gene not in ("", None) and r not in ("", None):
            genes[str(gene)] = (float(r), float(p))
    pattern_sheet = book.sheet_by_name("Input pattern")
    pattern = {}
    for i in range(12, pattern_sheet.nrows):
        name, value = pattern_sheet.row_values(i)[:2]
        if name:
            pattern[str(name)] = np.nan if value in ("", "na", "-") else float(value)
    return {"meta": meta, "genes": genes, "pattern": pattern}


def compare(r_server: dict[str, float], reference: dict[str, tuple[float, float]]) -> dict:
    """Summarise the absolute differences in r between the server and CellMiner."""
    common = [g for g in reference if g in r_server and not np.isnan(r_server[g])]
    diffs = np.array([abs(r_server[g] - reference[g][0]) for g in common])
    outside = sorted(
        ((g, round(r_server[g], 4), reference[g][0]) for g, d in zip(common, diffs, strict=True) if d > TOLERANCE),
        key=lambda t: -abs(t[1] - t[2]),
    )
    return {
        "genes_compared": len(common),
        "within_tolerance": int((diffs <= TOLERANCE).sum()),
        "share_within": round(float((diffs <= TOLERANCE).mean()), 4) if len(common) else None,
        "max_abs_difference": round(float(diffs.max()), 4) if len(common) else None,
        "median_abs_difference": round(float(np.median(diffs)), 5) if len(common) else None,
        "largest_deviations": outside[:10],
    }


def main(folder: Path) -> None:
    """Run both comparisons for every workbook in ``folder`` and print the summary."""
    store = DatasetStore()
    drugs, transcript = store.load("drug_activity"), store.load("transcript")
    names = transcript.column("Gene name")
    lines = drugs.meta["cell_lines"]
    out = {
        "server": {
            "drug_activity": {k: drugs.meta.get(k) for k in ("version", "date")},
            "transcript": {k: transcript.meta.get(k) for k in ("version", "date")},
        }
    }
    for path in sorted(folder.glob("*_PatternComparison.xls")):
        nsc = path.name.split("_")[0]
        ref = read_reference(path)
        row = drugs.column("NSC #").index(nsc)
        server_pattern = drugs.values[row]
        ref_pattern = np.array([ref["pattern"].get(name, np.nan) for name in lines])
        r_reg, n_reg = correlate_rows(server_pattern, transcript.values)
        r_same, n_same = correlate_rows(ref_pattern, transcript.values)
        registered = {g: float(r) for g, r in zip(names, r_reg, strict=True)}
        same_input = {g: float(r) for g, r in zip(names, r_same, strict=True)}
        both = ~np.isnan(server_pattern) & ~np.isnan(ref_pattern)
        entry = {
            "reference_database_version": ref["meta"].get("CellMiner Database Version"),
            "reference_date": ref["meta"].get("Date"),
            "input_pattern_lines_matched": int(sum(1 for name in lines if name in ref["pattern"])),
            "input_pattern_max_abs_difference_vs_server_activity": round(
                float(np.abs(server_pattern[both] - ref_pattern[both]).max()), 3
            ),
            "input_pattern_correlation_with_server_activity": round(
                float(np.corrcoef(server_pattern[both], ref_pattern[both])[0, 1]), 4
            ),
            "registered": compare(registered, ref["genes"]),
            "same_input": compare(same_input, ref["genes"]),
        }
        if nsc == "609699":
            i = names.index("SLFN11")
            entry["SLFN11"] = {
                "cellminer_r": ref["genes"]["SLFN11"][0],
                "cellminer_p": ref["genes"]["SLFN11"][1],
                "server_registered_r": round(float(r_reg[i]), 4),
                "server_registered_n": int(n_reg[i]),
                "server_same_input_r": round(float(r_same[i]), 4),
                "server_same_input_n": int(n_same[i]),
            }
        out[nsc] = entry
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
