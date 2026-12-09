"""Compare the server's correlations with the output of CellMiner's Pattern comparison tool.

Usage: python scripts/compare_pattern_comparison.py FOLDER [--json]

FOLDER holds the unpacked ``PatternComparison`` folder that CellMiner e-mails (one ``<NSC>_PatternComparison.xls``
per compound). The server's data come from the user cache (``nci60-mcp download --all``). The script prints the
Markdown tables of docs/acceptance.md, or the full summary as JSON with ``--json``, and changes nothing.

Every block of CellMiner's "All" sheet that the server has data for is compared: the six molecular data sets and
the compound activity block. A gene (or compound) is compared when it has exactly one row on each side. Four values
of r are computed for each one:

- with the server's own compound activity (the comparison registered in docs/acceptance.md on 2026-12-08) and with
  CellMiner's own input pattern (the "Input pattern" sheet), which separates the calculation from changes in the
  compound data between CellMiner's database 2.14.1 and the 2.16 files;
- with the server's rule for missing values (a cell line with a missing value is left out) and with every missing
  value counted as 0.
"""

from __future__ import annotations

import argparse
import json
from collections import defaultdict
from pathlib import Path

import numpy as np
import xlrd

from nci60_mcp._datasets import Dataset, DatasetStore
from nci60_mcp._stats import correlate_rows

TOLERANCE = 0.005
FIRST_ROW = 13
# Data set -> title of its block in row 12 of CellMiner's "All" sheet.
BLOCKS = {
    "transcript": "Gene transcript levels (microarrays)",
    "rnaseq": "Gene composite transcript levels (RNA-seq)",
    "exome_variants": "Genetic variants: Protein function affecting",
    "methylation": "DNA Methylation",
    "copy_number": "DNA gene copy number",
    "protein_swath": "Protein: SWATH levels",
    "drug_activity": "Drug activities",
}
ROUNDING_SEED = 20261209


def read_reference(path: Path) -> dict:
    """Read the file facts, every block's correlations and the input pattern from one workbook."""
    book = xlrd.open_workbook(str(path), on_demand=True)
    sheet = book.sheet_by_name("All")
    meta = {sheet.cell_value(i, 0).strip().rstrip(":"): str(sheet.cell_value(i, 1)).strip() for i in range(0, 9)}
    titles, headers = sheet.row_values(FIRST_ROW - 2), sheet.row_values(FIRST_ROW - 1)
    columns = {}
    for key, title in BLOCKS.items():
        at = next(i for i, text in enumerate(titles) if str(text).startswith(title))
        # The block's correlation column is the nearest "Correlations" header at or left of its title.
        columns[key] = max(i for i in range(at + 1) if str(headers[i]).startswith("Correlations"))
    blocks: dict[str, dict[str, list[float]]] = {key: defaultdict(list) for key in BLOCKS}
    for i in range(FIRST_ROW, sheet.nrows):
        row = sheet.row_values(i)
        for key, column in columns.items():
            r, name = row[column], row[column + 2]
            if name not in ("", None) and r not in ("", None):
                blocks[key][str(name)].append(float(r))
    pattern_sheet = book.sheet_by_name("Input pattern")
    pattern = {}
    for i in range(12, pattern_sheet.nrows):
        name, value = pattern_sheet.row_values(i)[:2]
        if name:
            pattern[str(name)] = np.nan if value in ("", "na", "-") else float(value)
    return {"meta": meta, "blocks": blocks, "pattern": pattern}


def summarise(r_server: np.ndarray, r_cellminer: np.ndarray, names: list[str]) -> dict:
    """Summarise the absolute differences in r between the server and CellMiner."""
    defined = ~np.isnan(r_server)
    diffs = np.abs(r_server[defined] - r_cellminer[defined])
    if diffs.size == 0:
        return {"compared": 0}
    kept = [name for name, ok in zip(names, defined, strict=True) if ok]
    worst = np.argsort(-diffs)[:10]
    return {
        "compared": int(diffs.size),
        "within_tolerance": int((diffs <= TOLERANCE).sum()),
        "share_within": round(float((diffs <= TOLERANCE).mean()), 4),
        "max_abs_difference": round(float(diffs.max()), 4),
        "median_abs_difference": round(float(np.median(diffs)), 5),
        "largest_deviations": [
            (kept[i], round(float(r_server[defined][i]), 4), float(r_cellminer[defined][i]))
            for i in worst
            if diffs[i] > TOLERANCE
        ],
    }


def compare_block(dataset: Dataset, reference: dict[str, list[float]], patterns: dict[str, np.ndarray]) -> dict:
    """Compare one block of CellMiner's output with the server's data set, under both rules for missing values."""
    name_column = "NSC #" if dataset.spec.kind == "compound" else "Gene name"
    rows: dict[str, list[int]] = defaultdict(list)
    for index, name in enumerate(dataset.column(name_column)):
        if name:
            rows[name].append(index)
    names = [name for name in reference if len(reference[name]) == 1 and len(rows.get(name, [])) == 1]
    values = dataset.values[[rows[name][0] for name in names]]
    r_cellminer = np.array([reference[name][0] for name in names])
    has_missing = np.isnan(values).any(axis=1)
    out: dict = {
        "cellminer_rows": sum(len(v) for v in reference.values()),
        "server_named_rows": sum(len(v) for v in rows.values()),
        "in_both_with_one_row_each": len(names),
        "with_a_missing_value": int(has_missing.sum()),
    }
    missing_names = [name for name, missing in zip(names, has_missing, strict=True) if missing]
    for label, pattern in patterns.items():
        r_left_out = correlate_rows(pattern, values)[0]
        r_as_zero = correlate_rows(pattern, np.where(np.isnan(values), 0.0, values))[0]
        out[label] = {
            "lines_left_out": summarise(r_left_out, r_cellminer, names),
            "missing_as_zero": summarise(r_as_zero, r_cellminer, names),
            "with_a_missing_value": {
                "lines_left_out": summarise(r_left_out[has_missing], r_cellminer[has_missing], missing_names),
                "missing_as_zero": summarise(r_as_zero[has_missing], r_cellminer[has_missing], missing_names),
            },
        }
    if dataset.spec.key == "methylation":
        out["rounding"] = rounding_check(values, r_cellminer, patterns["same_input"])
    return out


def rounding_check(values: np.ndarray, r_cellminer: np.ndarray, pattern: np.ndarray) -> dict:
    """Relate the methylation differences to the three-decimal rounding of beta values in the download file.

    The differences are set against each gene's standard deviation across the panel, and against a simulation that
    adds uniform noise of the size of the rounding (plus or minus 0.0005) to every beta value and rounds r to three
    decimals as CellMiner's output does.
    """
    r_file = correlate_rows(pattern, values)[0]
    outside = np.abs(r_file - r_cellminer) > TOLERANCE
    spread = np.nanstd(values, axis=1)
    noisy = values + np.random.default_rng(ROUNDING_SEED).uniform(-0.0005, 0.0005, size=values.shape)
    r_noisy = np.round(correlate_rows(pattern, noisy)[0], 3)
    wide = spread >= 0.03
    return {
        "genes_outside_tolerance": int(outside.sum()),
        "largest_sd_of_a_gene_outside": round(float(spread[outside].max()), 4) if outside.any() else None,
        "genes_with_sd_at_least_0.03": int(wide.sum()),
        "share_within_for_sd_at_least_0.03": round(float((~outside[wide]).mean()), 4),
        "share_within_for_sd_below_0.03": round(float((~outside[~wide]).mean()), 4),
        "simulated_share_within": round(float((np.abs(r_noisy - r_file) <= TOLERANCE).mean()), 4),
        "simulation_seed": ROUNDING_SEED,
    }


def run(folder: Path) -> dict:
    """Compare every block of every workbook in ``folder`` with the server's data."""
    store = DatasetStore()
    data = {key: store.load(key) for key in BLOCKS}
    drugs = data["drug_activity"]
    lines = drugs.meta["cell_lines"]
    for key, dataset in data.items():
        if dataset.meta["cell_lines"] != lines:
            raise SystemExit(f"{key} lists the cell lines in another order than drug_activity.")
    out: dict = {
        "server": {key: {k: dataset.meta.get(k) for k in ("version", "date")} for key, dataset in data.items()}
    }
    for path in sorted(folder.glob("*_PatternComparison.xls")):
        nsc = path.name.split("_")[0]
        ref = read_reference(path)
        server_pattern = drugs.values[drugs.column("NSC #").index(nsc)]
        ref_pattern = np.array([ref["pattern"].get(name, np.nan) for name in lines])
        both = ~np.isnan(server_pattern) & ~np.isnan(ref_pattern)
        patterns = {"registered": server_pattern, "same_input": ref_pattern}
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
            "blocks": {key: compare_block(data[key], ref["blocks"][key], patterns) for key in BLOCKS},
        }
        if nsc == "609699":
            transcript = data["transcript"]
            row = transcript.values[transcript.column("Gene name").index("SLFN11")]
            entry["SLFN11"] = {"cellminer_r": ref["blocks"]["transcript"]["SLFN11"][0]}
            for label, pattern in patterns.items():
                r, n = correlate_rows(pattern, row)
                entry["SLFN11"][f"server_{label}_r"] = round(float(r[0]), 4)
                entry["SLFN11"][f"server_{label}_n"] = int(n[0])
        out[nsc] = entry
    return out


def _percent(within: int, compared: int) -> str:
    """Format a share so that only a complete match reads as 100 %."""
    if not compared:
        return "none"
    if within == compared:
        return "100 %"
    share = 100 * within / compared
    return f"{share:.1f} %" if share < 99.95 else f"{share:.2f} %"


def _share(summary: dict) -> str:
    return _percent(summary.get("within_tolerance", 0), summary.get("compared", 0))


def tables(out: dict) -> str:
    """Render the two tables of docs/acceptance.md."""
    compounds = [key for key in out if key != "server"]
    main = [
        "| Data set | NSC | Compared | Within 0.005, server | Largest difference | "
        "Within 0.005, same input | Within 0.005, same input and missing as 0 | Largest difference, missing as 0 |",
        "|---|---|---|---|---|---|---|---|",
    ]
    missing = [
        "| Data set | With a missing value | Within 0.005, line left out | Within 0.005, missing as 0 |",
        "|---|---|---|---|",
    ]
    for key in BLOCKS:
        pooled = {"compared": 0, "lines_left_out": 0, "missing_as_zero": 0}
        for nsc in compounds:
            block = out[nsc]["blocks"][key]
            registered, same = block["registered"], block["same_input"]
            main.append(
                f"| {key} | {nsc} | {block['in_both_with_one_row_each']:,} | {_share(registered['lines_left_out'])} "
                f"| {registered['lines_left_out']['max_abs_difference']:.4f} | {_share(same['lines_left_out'])} "
                f"| {_share(same['missing_as_zero'])} | {same['missing_as_zero']['max_abs_difference']:.4f} |"
            )
            with_missing = same["with_a_missing_value"]
            pooled["compared"] += with_missing["lines_left_out"]["compared"]
            for rule in ("lines_left_out", "missing_as_zero"):
                pooled[rule] += with_missing[rule].get("within_tolerance", 0)
        shares = [_percent(pooled[rule], pooled["compared"]) for rule in ("lines_left_out", "missing_as_zero")]
        missing.append(f"| {key} | {pooled['compared']:,} | {shares[0]} | {shares[1]} |")
    return "\n".join([*main, "", *missing])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("folder", type=Path, help="the unpacked PatternComparison folder")
    parser.add_argument("--json", action="store_true", help="print the full summary as JSON")
    arguments = parser.parse_args()
    summary = run(arguments.folder)
    print(json.dumps(summary, indent=2) if arguments.json else tables(summary))
