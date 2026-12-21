"""Molecular profiles and drug-gene correlations across the NCI-60 panel."""

from __future__ import annotations

from collections import Counter
from typing import Any

import numpy as np
from mcp.server.mcpserver.exceptions import ToolError

from nci60_mcp._datasets import Dataset
from nci60_mcp._stats import bh_q_values, correlate_rows, p_values
from nci60_mcp._tables import cell_line_key
from nci60_mcp.mcp import READS_CELLMINER, mcp
from nci60_mcp.tools._common import (
    CLINICAL_STATUSES,
    GENE_DATASETS,
    METHODS,
    ClinicalStatus,
    GeneDataset,
    Method,
    choice,
    compound_label,
    enumeration,
    find_cell_line,
    find_compound,
    find_gene_rows,
    per_line,
    require,
    row_label,
    several_rows_note,
    source,
)

DIRECTIONS = ("both", "positive", "negative")
Direction = enumeration(*DIRECTIONS)
CORRELATION_NOTES = [
    "Correlations use the cell lines where both values exist: a cell line with a missing value is left out, and n "
    "counts the lines used. P-values are two-sided from the t distribution with n - 2 degrees of freedom.",
    "A positive correlation with drug activity means lines with higher values tend to be more sensitive, since "
    "a higher activity z-score means more sensitive.",
]
EXOME_NOTE = (
    "In the exome data most genes have a variant in one or two cell lines and 0 in all the others. `variant_lines` "
    "counts the cell lines used in the correlation that carry a variant. P-values come from the t distribution, "
    "which assumes roughly normal values, so they are unreliable for a gene with few variant lines."
)
# Data sets in which CellMiner's Pattern comparison web tool counts a missing value as 0 (docs/acceptance.md).
COUNTED_AS_ZERO_BY_CELLMINER = {"copy_number": "copy number", "protein_swath": "SWATH protein"}


def _zero_rule_note(dataset: str, lines_left_out: int | None = None) -> list[str]:
    """Say where CellMiner's web tool treats a missing value differently from this server."""
    if dataset not in COUNTED_AS_ZERO_BY_CELLMINER or lines_left_out == 0:
        return []
    subject = (
        "for genes with missing values"
        if lines_left_out is None
        else f"for this gene, which has no value in {lines_left_out} of the cell lines,"
    )
    return [
        f"CellMiner's Pattern comparison web tool counts a missing {COUNTED_AS_ZERO_BY_CELLMINER[dataset]} value "
        f"as 0 and this server leaves a cell line with a missing value out of the correlation, so {subject} the two "
        "values of r can differ. The measured agreement is in docs/acceptance.md of the nci60-mcp repository."
    ]


def _in_activity_order(drugs: Dataset, data: Dataset) -> np.ndarray:
    """Return the molecular values with their columns in the cell line order of the compound activity table.

    The two tables come from different CellMiner files. Their cell lines are matched by name, so a line is always
    paired with itself, whatever the order of the columns in each file.
    """
    wanted, found = drugs.meta["cell_lines"], data.meta["cell_lines"]
    if wanted == found:
        return data.values
    position = {cell_line_key(name): index for index, name in enumerate(found)}
    keys = [cell_line_key(name) for name in wanted]
    if len(position) != len(found) or sorted(position) != sorted(keys):
        unmatched = sorted(set(wanted) ^ set(found))
        raise ToolError(
            f"The cell lines of {data.spec.title} and of the compound activity data differ ({unmatched}), so their "
            "values cannot be paired. Download both data sets again with `nci60-mcp download --all --force`."
        )
    return data.values[:, [position[key] for key in keys]]


def _round(value: float, digits: int = 4) -> float | None:
    return None if value is None or np.isnan(value) else round(float(value), digits)


@mcp.tool(annotations=READS_CELLMINER)
def get_molecular_profile(
    gene: str, dataset: GeneDataset = "transcript", cell_line: str | None = None
) -> dict[str, Any]:
    """Return one gene's values across the NCI-60 cell lines from a CellMiner molecular data set.

    Parameters
    ----------
    gene : str
        HUGO gene symbol, for example "SLFN11".
    dataset : str
        'transcript' (5-platform microarray z-scores, default), 'rnaseq' (log2 FPKM + 1), 'exome_variants'
        (CellMiner's summed variant percentage for the gene over its protein-function-affecting variants, 0 to
        100), 'copy_number' (log2 ratio), 'methylation' (beta value) or 'protein_swath' (SWATH log10 peak area).
    cell_line : str | None
        Return the value for this cell line only, for example "SF-268", "SF268" or "CNS:SF_268". The line has to be
        one of the 60; `list_cell_lines` gives their names.

    Returns
    -------
    dict
        One profile per matching row, each with the value for every cell line and its tissue, plus notes and the
        source block. Exome profiles also give `variant_lines`, the number of cell lines that carry a variant. CellMiner lists a few genes more than once; their rows are told apart by `table_row`.
    """
    dataset = choice("dataset", dataset, GENE_DATASETS)
    (data,) = require(dataset)
    rows = find_gene_rows(data, gene)
    line = None if cell_line is None else find_cell_line(data.meta["cell_lines"], cell_line)
    notes = several_rows_note(data, gene, rows)
    profiles = []
    for row in rows:
        values = data.values[row]
        lines = per_line(data, values)
        if line is not None and lines[line]["value"] is None:
            notes.append(
                f"CellMiner's table for {data.spec.title} has no value for {gene.strip().upper()} in "
                f"{lines[line]['cell_line']}."
            )
        profiles.append(
            {
                **row_label(data, row, numbered=len(rows) > 1),
                "cell_lines_with_data": int((~np.isnan(values)).sum()),
                **({"variant_lines": int((values > 0).sum())} if dataset == "exome_variants" else {}),
                "values": lines if line is None else [lines[line]],
            }
        )
    answer = {
        "gene": gene.strip().upper(),
        "dataset": dataset,
        "value_description": data.spec.values,
        "profiles": profiles,
        "notes": notes,
        "source": source(data),
    }
    if line is not None:
        answer = {"cell_line": data.meta["cell_lines"][line], **answer}
    return answer


@mcp.tool(annotations=READS_CELLMINER)
def correlate_drug_gene(
    nsc: str | int, gene: str, dataset: GeneDataset = "transcript", method: Method = "pearson"
) -> dict[str, Any]:
    """Correlate a compound's activity with a gene's molecular profile across the NCI-60 cell lines.

    The classic example is SLFN11 expression against topotecan (NSC 609699). The answer gives r, the number of cell
    lines used, the method and a two-sided p-value.

    Parameters
    ----------
    nsc : str | int
        The compound's NSC number.
    gene : str
        HUGO gene symbol.
    dataset : str
        Molecular data set, as in `get_molecular_profile` (default 'transcript').
    method : str
        'pearson' (default) or 'spearman'.

    Returns
    -------
    dict
        The compound, the gene row(s) and for each the correlation, n and p-value, plus notes and the source block.
        For exome data each result also gives `variant_lines`, the number of cell lines used that carry a variant.
    """
    dataset = choice("dataset", dataset, GENE_DATASETS)
    method = choice("method", method, METHODS)
    drugs, data = require("drug_activity", dataset)
    drug_row = find_compound(drugs, nsc)
    gene_rows = find_gene_rows(data, gene)
    activity, values = drugs.values[drug_row], _in_activity_order(drugs, data)
    exome = dataset == "exome_variants"
    r, n = correlate_rows(activity, values[gene_rows], method)
    p = p_values(r, n)
    results = [
        {
            **row_label(data, row, numbered=len(gene_rows) > 1),
            "r": _round(r[i]),
            "n": int(n[i]),
            "p_value": None if np.isnan(p[i]) else float(f"{p[i]:.3g}"),
            **({"variant_lines": int(((values[row] > 0) & ~np.isnan(activity)).sum())} if exome else {}),
        }
        for i, row in enumerate(gene_rows)
    ]
    left_out = max(int((np.isnan(values[row]) & ~np.isnan(activity)).sum()) for row in gene_rows)
    notes = [*CORRELATION_NOTES, *several_rows_note(data, gene, gene_rows), *_zero_rule_note(dataset, left_out)]
    if exome:
        notes.append(EXOME_NOTE)
    if any(res["r"] is None for res in results):
        notes.append("r is missing where fewer than three lines have both values or one profile is constant.")
    return {
        "compound": compound_label(drugs, drug_row),
        "dataset": dataset,
        "method": method,
        "correlations": results,
        "notes": notes,
        "source": source(drugs, data),
    }


@mcp.tool(annotations=READS_CELLMINER)
def top_correlates(
    nsc: str | int | None = None,
    gene: str | None = None,
    dataset: GeneDataset = "transcript",
    method: Method = "pearson",
    direction: Direction = "both",
    limit: int = 20,
    min_lines: int = 30,
    clinical_status: ClinicalStatus | None = None,
    min_variant_lines: int = 3,
) -> dict[str, Any]:
    """Rank the genes most correlated with a compound's activity, or the compounds most correlated with a gene.

    Give `nsc` to rank the genes of `dataset` against that compound, or `gene` to rank all compounds against that
    gene's profile in `dataset`. Every feature with at least `min_lines` paired cell lines is tested, and each result
    carries its p-value and a Benjamini-Hochberg q-value computed over all features tested.

    Parameters
    ----------
    nsc : str | int | None
        Compound NSC number (rank genes).
    gene : str | None
        HUGO gene symbol (rank compounds).
    dataset : str
        Molecular data set for the genes, as in `get_molecular_profile` (default 'transcript').
    method : str
        'pearson' (default) or 'spearman'.
    direction : str
        'both' ranks by absolute r (default), 'positive' or 'negative' keeps one sign.
    limit : int
        Number of results, 1 to 100.
    min_lines : int
        Minimum number of cell lines with both values, 10 to 60 (default 30).
    clinical_status : str | None
        When ranking compounds, 'FDA approved' or 'Clinical trial' keeps only those (before testing).
    min_variant_lines : int
        For 'exome_variants' only: the minimum number of cell lines, among those with both values, that carry a
        variant of the gene, 1 to 60 (default 3). Most exome genes have a variant in one or two cell lines, and a
        correlation with such a gene rests on those one or two values.

    Returns
    -------
    dict
        The query, how many features were tested, the ranked results with r, n, p-value and q-value (and
        `variant_lines` for exome data), notes and the source block. An exome ranking of compounds also gives
        `gene_variant_lines`, the number of cell lines in which the gene carries a variant.
    """
    if (nsc is None) == (gene is None):
        raise ToolError("Give exactly one of nsc (to rank genes) and gene (to rank compounds).")
    if not 1 <= limit <= 100:
        raise ToolError("limit must be between 1 and 100.")
    if not 10 <= min_lines <= 60:
        raise ToolError("min_lines must be between 10 and 60.")
    if not 1 <= min_variant_lines <= 60:
        raise ToolError("min_variant_lines must be between 1 and 60.")
    dataset = choice("dataset", dataset, GENE_DATASETS)
    method = choice("method", method, METHODS)
    direction = choice("direction", direction, DIRECTIONS)
    status = None if clinical_status is None else choice("clinical_status", clinical_status, CLINICAL_STATUSES)
    drugs, data = require("drug_activity", dataset)
    values = _in_activity_order(drugs, data)
    exome = dataset == "exome_variants"
    extra_notes: list[str] = []
    gene_variant_lines = 0
    if nsc is not None:
        query_row = find_compound(drugs, nsc)
        names = data.column("Gene name")
        named = [i for i, name in enumerate(names) if name]
        unnamed = len(names) - len(named)
        if unnamed:
            extra_notes.append(
                f"{unnamed} row{'s' if unnamed > 1 else ''} of CellMiner's table for {data.spec.title} "
                f"{'have' if unnamed > 1 else 'has'} no gene name and {'were' if unnamed > 1 else 'was'} left out "
                "of the ranking."
            )
        if "Selected?" in data.annotation_columns:  # SWATH: rank the peptide CellMiner selected for each protein
            selected = data.column("Selected?")
            named = [i for i in named if (selected[i] or "").lower() == "yes"]
        keep = np.array(named, dtype=int)
        doubled = {name for name, count in Counter(names[i] for i in named).items() if count > 1}
        if doubled:
            extra_notes.append(
                f"CellMiner lists {len(doubled)} gene{'s' if len(doubled) > 1 else ''} of this data set more than "
                "once. Each row is ranked separately, and `table_row` gives its position among the data rows of "
                "CellMiner's table, counted from 1."
            )
        x, candidates, labels = drugs.values[query_row], values[keep], "gene"
        query = {
            "compound": compound_label(drugs, query_row),
            "ranking": f"genes in {dataset}",
            "unnamed_rows_left_out": unnamed,
        }
    else:
        gene_rows = find_gene_rows(data, gene)
        gene_row = gene_rows[0]
        if len(gene_rows) > 1:
            extra_notes.append(
                f"{several_rows_note(data, gene, gene_rows)[0]} This ranking uses the first of them, table_row "
                f"{gene_row + 1}. correlate_drug_gene reports every row for one compound."
            )
        x = values[gene_row]
        gene_variant_lines = int((x > 0).sum())
        statuses = drugs.column("Clinical status")
        keep = np.array([i for i, s in enumerate(statuses) if status is None or s == status], dtype=int)
        candidates, labels = drugs.values[keep], "compound"
        query = {
            "gene": row_label(data, gene_row, numbered=len(gene_rows) > 1),
            "dataset": dataset,
            "ranking": "compounds",
            **({"gene_variant_lines": gene_variant_lines} if exome else {}),
        }
    r, n = correlate_rows(x, candidates, method)
    tested = (n >= min_lines) & ~np.isnan(r)
    if exome:  # count the lines used that carry a variant, and test only genes with enough of them
        carries = candidates > 0 if labels == "gene" else (x > 0)[None, :]
        variant_lines = (carries & ~np.isnan(candidates) & ~np.isnan(x)[None, :]).sum(axis=1)
        tested &= variant_lines >= min_variant_lines
        if labels == "compound" and gene_variant_lines == 0:
            # A profile of 0 in every line is constant, so no minimum of 1 or more can rank compounds against it.
            extra_notes.append(
                f"{gene.strip().upper()} carries no variant in any of the {x.size} cell lines, so its profile is "
                "constant and no compound can be ranked against it, whatever the value of min_variant_lines."
            )
        elif labels == "compound" and gene_variant_lines < min_variant_lines:
            # Every compound is paired with this one gene, so a gene with too few variant lines empties the ranking.
            extra_notes.append(
                f"{gene.strip().upper()} carries a variant in {gene_variant_lines} of the {x.size} cell lines, "
                f"fewer than min_variant_lines ({min_variant_lines}), so every compound was skipped and the "
                "ranking is empty. Call again with a lower min_variant_lines to rank the compounds on those "
                "cell lines, and read the p-values as unreliable for so few variant lines."
            )
    p = np.where(tested, p_values(r, n), np.nan)
    q = bh_q_values(p)
    order_key = {"both": -np.abs(r), "positive": -r, "negative": r}[direction]
    order = [i for i in np.argsort(np.where(tested, order_key, np.inf), kind="stable") if tested[i]]
    if direction == "positive":
        order = [i for i in order if r[i] > 0]
    elif direction == "negative":
        order = [i for i in order if r[i] < 0]
    name_column = data.annotation_columns.index("Gene name")
    results = []
    for i in order[:limit]:
        row = int(keep[i])
        if labels == "gene":
            label = row_label(data, row, numbered=data.annotations[row][name_column] in doubled)
        else:
            label = compound_label(drugs, row)
        results.append(
            {
                **label,
                "r": _round(r[i]),
                "n": int(n[i]),
                "p_value": float(f"{p[i]:.3g}"),
                "q_value": float(f"{q[i]:.3g}"),
                **({"variant_lines": int(variant_lines[i])} if exome else {}),
            }
        )
    return {
        **query,
        "method": method,
        "direction": direction,
        "min_lines": min_lines,
        **({"min_variant_lines": min_variant_lines} if exome else {}),
        "features_tested": int(tested.sum()),
        "features_skipped": int((~tested).sum()),
        "results": results,
        "notes": [
            *CORRELATION_NOTES,
            "q-values are Benjamini-Hochberg adjusted over all features tested in this call (`features_tested`). "
            "With many features tested, small p-values are expected by chance; use the q-values to screen.",
            "Features were skipped when fewer than min_lines cell lines had both values or a profile was constant.",
            *(
                [
                    "A feature was also skipped when fewer than min_variant_lines of the cell lines used carry a "
                    "variant of the gene.",
                    EXOME_NOTE,
                ]
                if exome
                else []
            ),
            *extra_notes,
            *_zero_rule_note(dataset),
        ],
        "source": source(drugs, data),
    }
