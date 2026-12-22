"""Shared pieces of the tools: data access, identifier lookup, cell line facts and the source block."""

from __future__ import annotations

import re
from typing import Annotated, Any

import numpy as np
from mcp.server.mcpserver.exceptions import ToolError
from pydantic import Field

from nci60_mcp._datasets import CELL_LINE_ALIASES, CELL_LINE_NAME_ALIASES, Dataset, cell_line_index, get_store
from nci60_mcp._tables import cell_line_key


def enumeration(*values: str) -> Any:
    """Type of a text argument whose valid values go into the tool's input schema and are checked by ``choice``.

    The check is left to ``choice`` so that a wrong value gets one plain message that lists the valid ones, whether
    the tool is called over MCP or as a Python function.
    """
    return Annotated[str, Field(json_schema_extra={"enum": list(values)})]


GENE_DATASETS = ("transcript", "rnaseq", "exome_variants", "copy_number", "methylation", "protein_swath")
CLINICAL_STATUSES = ("FDA approved", "Clinical trial")
METHODS = ("pearson", "spearman")
GeneDataset = enumeration(*GENE_DATASETS)
ClinicalStatus = enumeration(*CLINICAL_STATUSES)
Method = enumeration(*METHODS)

CELLMINER_CITATIONS = [
    "Shankavaram UT, Varma S, Kane D, et al. CellMiner: a relational database and query tool for the NCI-60 cancer "
    "cell lines. BMC Genomics. 2009;10:277. doi:10.1186/1471-2164-10-277",
    "Reinhold WC, Sunshine M, Liu H, et al. CellMiner: a web-based suite of genomic and pharmacologic tools to explore "
    "transcript and drug patterns in the NCI-60 cell line set. Cancer Res. 2012;72(14):3499-3511. "
    "doi:10.1158/0008-5472.CAN-12-1370",
]
TERMS = (
    "CellMiner's data set metadata names NCI's copyright and reuse policy (https://www.cancer.gov/policies/copyright-reuse) "
    "as its licence, and its site disclaimer says permission to reproduce may be required. This server downloads "
    "CellMiner's files on your machine, uses them there and never redistributes them. Credit the National Cancer "
    "Institute and cite the two references in `citations`, which CellMiner names for citing the tool."
)
CAVEAT = (
    "NCI-60 data describe 60 cancer cell lines grown in culture. A correlation across these lines is an association "
    "within this panel, often shaped by tissue of origin (for example the leukemia lines), and says nothing by itself "
    "about cause or about response in patients."
)


def require(*keys: str) -> list[Dataset]:
    """Return data sets, starting their download in the background if needed."""
    return get_store().require(list(keys))


def source(*datasets: Dataset) -> dict[str, Any]:
    """Build the ``source`` block for answers computed from ``datasets``."""
    sets = []
    for dataset in datasets:
        meta = dataset.meta
        entry = {
            "dataset": dataset.spec.key,
            "title": dataset.spec.title,
            "values": dataset.spec.values,
            "cellminer_version": meta.get("version"),
            "file_date": meta.get("date"),
            "url": meta.get("url", dataset.spec.url),
            "downloaded_at": meta.get("downloaded_at"),
        }
        if meta.get("pmid"):
            entry["platform_reference"] = f"https://pubmed.ncbi.nlm.nih.gov/{meta['pmid']}/"
        sets.append(entry)
    return {
        "publisher": "CellMiner, Genomics and Pharmacology Facility, Developmental Therapeutics Branch, "
        "Center for Cancer Research, National Cancer Institute",
        "site": "https://discover.nci.nih.gov/cellminer/",
        "datasets": sets,
        "citations": CELLMINER_CITATIONS,
        "terms": TERMS,
        "caveat": CAVEAT,
    }


def normalise_nsc(nsc: str | int) -> str:
    """Accept 609699, '609699' or 'NSC 609699' and return '609699'."""
    text = re.sub(r"(?i)^\s*nsc[\s#:-]*", "", str(nsc)).strip()
    if not text.isdigit():
        raise ToolError(f"{nsc!r} is not an NSC number; use search_compounds to find one by name.")
    return str(int(text))


def find_compound(drugs: Dataset, nsc: str | int) -> int:
    """Return the row of a compound in the activity data, or explain why it is missing."""
    wanted = normalise_nsc(nsc)
    nscs = drugs.column("NSC #")
    if wanted not in nscs:
        raise ToolError(
            f"NSC {wanted} is not among the {len(nscs):,} compounds with activity z-scores in CellMiner "
            f"{drugs.meta.get('version')} (only compounds whose experiments pass CellMiner's quality control are "
            "included). Use search_compounds to look it up by name."
        )
    return nscs.index(wanted)


def find_gene_rows(dataset: Dataset, gene: str) -> list[int]:
    """Return the rows for a gene symbol (case does not matter); SWATH keeps the peptide CellMiner selected."""
    names = dataset.column("Gene name")
    wanted = gene.strip().upper()
    rows = [i for i, name in enumerate(names) if name and name.upper() == wanted]
    if not rows:
        close = sorted({n for n in names if n and n.upper().startswith(wanted[:3])})[:10]
        raise ToolError(
            f"{gene!r} is not in {dataset.spec.title} (CellMiner {dataset.meta.get('version')}). "
            "Gene names are HUGO symbols." + (f" Names that start the same way: {close}." if close else "")
        )
    if dataset.spec.key == "protein_swath" and "Selected?" in dataset.annotation_columns:
        selected = [i for i in rows if (dataset.column("Selected?")[i] or "").lower() == "yes"]
        rows = selected or rows
    return rows


def row_label(dataset: Dataset, row: int, *, numbered: bool = False) -> dict[str, Any]:
    """Describe one row of a data set (gene symbol, Entrez id, location, peptide identifier).

    With ``numbered`` the label also carries ``table_row``, the row's position among the data rows of CellMiner's
    table counted from 1, which tells apart the rows of a gene that CellMiner lists more than once.
    """
    annotation = dict(zip(dataset.annotation_columns, dataset.annotations[row], strict=False))
    keys = {
        "Gene name": "gene",
        "Entrez gene id": "entrez_id",
        "Chromosome": "chromosome",
        "Cytoband": "cytoband",
        "Identifier": "peptide",
        "Selected?": "selected_peptide",
    }
    label = {new: annotation[old] for old, new in keys.items() if annotation.get(old) is not None}
    if numbered:
        label["table_row"] = row + 1
    return label


def several_rows_note(dataset: Dataset, gene: str, rows: list[int]) -> list[str]:
    """Say that CellMiner lists a gene more than once and how its rows are told apart."""
    if len(rows) < 2:
        return []
    peptides = " The rows are different peptides, named in `peptide`." if dataset.spec.key == "protein_swath" else ""
    return [
        f"CellMiner's table for {dataset.spec.title} has {len(rows)} rows named {gene.strip().upper()}. Each row is "
        "reported separately, and `table_row` gives its position among the data rows of CellMiner's table, counted "
        f"from 1.{peptides}"
    ]


def compound_label(drugs: Dataset, row: int) -> dict[str, Any]:
    """Describe one compound row."""
    annotation = dict(zip(drugs.annotation_columns, drugs.annotations[row], strict=False))
    label = {
        "nsc": annotation.get("NSC #"),
        "name": annotation.get("Drug name"),
        "clinical_status": annotation.get("Clinical status"),
        "mechanism_of_action": annotation.get("Mechanism of action"),
    }
    trailing = dict(zip(drugs.trailing_columns, drugs.trailing[row], strict=False)) if drugs.trailing else {}
    for column, key in (("Total experiments", "experiments"), ("Total after quality control", "experiments_after_qc")):
        value = trailing.get(column)
        if value is not None:
            label[key] = int(value) if value.isdigit() else value
    return {k: v for k, v in label.items() if v is not None}


def cell_line_facts(names: list[str]) -> list[dict[str, Any] | None]:
    """Return CellMiner's metadata for each cell line name, matched across spellings."""
    return cell_line_index(names, get_store().cell_lines().get("lines", []))


def find_cell_line(names: list[str], cell_line: str) -> int:
    """Return the position of a cell line given in a common spelling ("SF-268", "SF268", "CNS:SF_268", "H460")."""
    lookup: dict[str, int] = {}
    for index, name in enumerate(names):
        full, short = cell_line_key(name), cell_line_key(name.partition(":")[2])
        spellings = [full, *(alias for alias, target in CELL_LINE_ALIASES.items() if target == full)]
        for spelling in spellings:  # with the tissue prefix, then without it
            lookup.setdefault(spelling, index)
            lookup.setdefault(spelling[len(full) - len(short) :], index)
    # The other names of the same lines come last, so that CellMiner's own names always win.
    for alias, target in CELL_LINE_NAME_ALIASES.items():
        index = lookup.get(cell_line_key(target))
        if index is not None:
            lookup.setdefault(alias, index)
    wanted = cell_line_key(cell_line)
    if wanted not in lookup:
        raise ToolError(
            f"{cell_line!r} is not one of the {len(names)} NCI-60 cell lines in CellMiner's data. list_cell_lines "
            f"gives their names, for example {names[min(5, len(names) - 1)]!r}; the tissue prefix and the "
            "punctuation can be left out."
        )
    return lookup[wanted]


def per_line(dataset: Dataset, values: np.ndarray) -> list[dict[str, Any]]:
    """Pair each value with its cell line and tissue of origin."""
    names = dataset.meta["cell_lines"]
    facts = cell_line_facts(names)
    out = []
    for name, value, fact in zip(names, values, facts, strict=True):
        entry: dict[str, Any] = {"cell_line": name, "value": None if np.isnan(value) else round(float(value), 4)}
        if fact and fact.get("tissue_of_origin"):
            entry["tissue"] = fact["tissue_of_origin"]
        out.append(entry)
    return out


def choice(name: str, value: str, valid: tuple[str, ...]) -> str:
    """Return the valid value that ``value`` spells (case does not matter), or list the valid values."""
    wanted = str(value).strip().lower()
    for option in valid:
        if wanted == option.lower():
            return option
    raise ToolError(f"{value!r} is not a valid {name}. Valid values: {', '.join(valid)}.")
