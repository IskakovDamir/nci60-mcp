"""Synthetic CellMiner-shaped workbooks and ZIPs for the offline tests.

The layout copies CellMiner's processed data files (a few lines about the file, a table title, one header row with
annotation columns and the 60 NCI-60 cell line columns, missing values written '-' or 'na'). Every gene, compound and
value is invented, because CellMiner's terms for redistributing its data have not been confirmed.
"""

from __future__ import annotations

import io
import zipfile
from pathlib import Path

import numpy as np
import openpyxl
import xlwt

CELL_LINES = [
    "BR:MCF7", "BR:MDA-MB-231", "BR:HS 578T", "BR:BT-549", "BR:T-47D", "CNS:SF-268", "CNS:SF-295", "CNS:SF-539",
    "CNS:SNB-19", "CNS:SNB-75", "CNS:U251", "CO:COLO 205", "CO:HCC-2998", "CO:HCT-116", "CO:HCT-15", "CO:HT29",
    "CO:KM12", "CO:SW-620", "LE:CCRF-CEM", "LE:HL-60(TB)", "LE:K-562", "LE:MOLT-4", "LE:RPMI-8226", "LE:SR",
    "ME:LOX IMVI", "ME:MALME-3M", "ME:M14", "ME:SK-MEL-2", "ME:SK-MEL-28", "ME:SK-MEL-5", "ME:UACC-257",
    "ME:UACC-62", "ME:MDA-MB-435", "ME:MDA-N", "LC:A549/ATCC", "LC:EKVX", "LC:HOP-62", "LC:HOP-92", "LC:NCI-H226",
    "LC:NCI-H23", "LC:NCI-H322M", "LC:NCI-H460", "LC:NCI-H522", "OV:IGROV1", "OV:OVCAR-3", "OV:OVCAR-4",
    "OV:OVCAR-5", "OV:OVCAR-8", "OV:SK-OV-3", "OV:NCI/ADR-RES", "PR:PC-3", "PR:DU-145", "RE:786-0", "RE:A498",
    "RE:ACHN", "RE:CAKI-1", "RE:RXF 393", "RE:SN12C", "RE:TK-10", "RE:UO-31",
]  # fmt: skip
# The metadata sheet spells some lines differently and adds footnote letters, as CellMiner's does.
METADATA_NAMES = {"LE:HL-60(TB)": "LE:HL_60", "ME:LOX IMVI": "ME:LOXIMVI h", "LC:A549/ATCC": "LC:A549"}

rng = np.random.default_rng(20261208)
BASE = rng.normal(size=60)
# A compound and a gene built to correlate strongly, and a gene unrelated to both.
DRUG_A = np.round(BASE + rng.normal(scale=0.4, size=60), 2)
GENE_A = np.round(BASE + rng.normal(scale=0.5, size=60), 3)
GENE_B = np.round(rng.normal(size=60), 3)
DRUG_B = np.round(-BASE + rng.normal(scale=0.6, size=60), 2)
# Two different rows under one gene name, and a row without a name, as CellMiner's copy number file has.
GENE_D1 = np.round(BASE * 0.5 + rng.normal(size=60), 3)
GENE_D2 = np.round(rng.normal(size=60), 3)
UNNAMED = np.round(BASE + rng.normal(scale=0.1, size=60), 3)


def _preamble(title: str) -> list[list[object]]:
    return [
        ["CellMiner Address:", "https://discover.nci.nih.gov/cellminer/"],
        ["Download Normalized Data:", f"{title} a"],
        ["CellMiner Database Version:", "9.99"],
        ["Human Genome Version:", "HG-19"],
        ["Date:", "01-02-2030"],
        ["Input data:", "All data"],
        [],
        [],
        [f"Table 1: {title} b"],
    ]


def _write_xls(path: Path, rows: list[list[object]], footnotes: list[str]) -> None:
    book = xlwt.Workbook()
    sheet = book.add_sheet("Results")
    for r, row in enumerate(rows):
        for c, value in enumerate(row):
            if value is not None:
                sheet.write(r, c, value)
    notes = book.add_sheet("footnotes")
    for r, text in enumerate(footnotes):
        notes.write(r, 0, text)
    book.save(str(path))


def _write_xlsx(path: Path, rows: list[list[object]], footnotes: list[str]) -> None:
    book = openpyxl.Workbook()
    sheet = book.active
    sheet.title = "all"
    for row in rows:
        sheet.append(row)
    notes = book.create_sheet("footnotes")
    for text in footnotes:
        notes.append([text])
    book.save(path)


def _fmt(values: np.ndarray, missing: dict[int, str] | None = None) -> list[object]:
    out: list[object] = [float(v) for v in values]
    for index, token in (missing or {}).items():
        out[index] = token
    return out


def drug_workbook(path: Path) -> None:
    rows = _preamble("Compound activity z scores")
    rows.append(["NSC # b", "Drug name", "Clinical status g", "Mechanism of action c", "PubChem SID", "SMILES d",
                 *CELL_LINES, "Total experiments e", "Total after quality control f"])  # fmt: skip
    rows.append(["900001", "Testamycin", "FDA approved", "TOP1", 1001.0, "CCO", *[str(v) for v in DRUG_A], "12", "10"])
    rows.append(["900002", "Fakeplatin", "Clinical trial", "A7|AlkAg", 1002.0, "C", *_fmt(DRUG_B, {3: "na"}), "4", "3"])
    rows.append(["900003", "Placebonil", "-", "-", 1003.0, "-", *["na"] * 30, *[0.1] * 30, "1", "1"])
    # A protein kinase code in CellMiner's format (class, colon, targets separated by commas) and many experiments.
    rows.append(["900004", "Fakeplatin hydrate", "-", "PK:EGFR,ERBB2", 1004.0, "CO", *["na"] * 40,
                 *[float(v) for v in DRUG_B[:20]], "30", "25"])  # fmt: skip
    _write_xlsx(path, rows, ["Footnotes:", "a Compound activity z scores"])


def gene_workbook(
    path: Path, title: str, missing_token: str = "-", pmid: str = "12345678", order: list[int] | None = None
) -> None:
    """Write a gene table. ``order`` gives the positions of CELL_LINES in the order of the file's columns."""
    order = list(range(60)) if order is None else order

    def columns(values: list[object]) -> list[object]:
        return [values[i] for i in order]

    rows = _preamble(title)
    rows.append(["", "", "", "", "", "", "Values c"])
    rows.append(
        ["Gene name d", "Entrez gene id e", "Chromosome f", "Start f", "End f", "Cytoband f", *columns(CELL_LINES)]
    )
    rows.append(["GENEA", 101.0, "1", 100.0, 200.0, "1p36", *columns(_fmt(GENE_A, {5: missing_token}))])
    rows.append(["GENEB", 102.0, "2", 300.0, 400.0, "2q11", *columns(_fmt(GENE_B))])
    half_missing = _fmt(np.zeros(60), dict.fromkeys(range(0, 60, 2), missing_token))
    rows.append(["GENEC", 103.0, "X", -1.0, -1.0, "Xq28", *columns(half_missing)])
    rows.append(["GENED", 104.0, "3", 500.0, 600.0, "3p21", *columns(_fmt(GENE_D1))])
    rows.append(["GENED", 104.0, "3", 500.0, 600.0, "3p21", *columns(_fmt(GENE_D2))])
    rows.append(["-", 0.0, "Un", -1.0, -1.0, "-", *columns(_fmt(UNNAMED))])
    _write_xls(path, rows, ["Footnotes:", f"PMID: {pmid}", "a platform"])


# Lines that carry a variant in the invented exome genes: the 12 lines most sensitive to DRUG_A, then 1, 2 and 3 lines.
# VARD's first line is the fourth, where Fakeplatin has no value, so only two of its variant lines pair with Fakeplatin.
EXOME_VARIANT_LINES = {
    "VARA": [int(i) for i in np.argsort(-DRUG_A)[:12]],
    "VARB": [int(np.argmax(DRUG_A))],
    "VARC": [0, 30],
    "VARD": [3, 20, 40],
}
assert 3 not in EXOME_VARIANT_LINES["VARA"]


def exome_workbook(path: Path) -> None:
    """Write an exome table shaped like CellMiner's: a percentage where a line carries a variant, '-' elsewhere."""
    rows = _preamble("DNA: Exome Seq/Protein function affecting")
    rows.append(["", "", "", "", "", "", "Summation of variants c"])
    rows.append(["Gene name d", "Entrez gene id e", "Chromosome f", "Start f", "End f", "Cytoband f", *CELL_LINES])
    for number, (gene, lines) in enumerate(EXOME_VARIANT_LINES.items()):
        values: list[object] = ["-"] * 60
        for position, line in enumerate(lines):
            values[line] = 100.0 if position % 2 == 0 else 50.0
        rows.append([gene, 201.0 + number, "1", 100.0, 200.0, "1p36", *values])
    _write_xls(path, rows, ["Footnotes:", "PMID: 23856246"])


def swath_workbook(path: Path) -> None:
    rows = _preamble("Protein: SWATH (Mass spectrometry)/Protein")
    rows.append(["", "", "", "", "", "", "", "", "", "SWATH values b"])
    rows.append(["Identifier c", "Gene name d", "Entrez gene id e", "Chromosome f", "Start f", "End f", "Cytoband f",
                 "Selected? g", "M score h", *CELL_LINES])  # fmt: skip
    rows.append(["1_PEPTIDEA_2", "GENEA", 101.0, "1", 100.0, 200.0, "1p36", "yes", "1E-8", *_fmt(GENE_A + 5)])
    rows.append(["2_PEPTIDEB_3", "GENEA", 101.0, "1", 100.0, 200.0, "1p36", "no", "2E-3", *_fmt(GENE_B + 5)])
    rows.append(["3_PEPTIDEC_2", "GENEB", 102.0, "2", 300.0, 400.0, "2q11", "yes", "1E-6", *_fmt(GENE_B + 4, {0: "-"})])
    _write_xls(path, rows, ["Footnotes:", "PMID: 25730263"])


def almanac_workbook(path: Path) -> None:
    rows = _preamble("Compound activity almanac combo scores")
    rows.append(["NSC #1 b", "Drug name", "Clinical status d", "Mechanism of action c", "NSC #2 b", "Drug name",
                 "Clinical status d", "Mechanism of action c", *CELL_LINES])  # fmt: skip
    rows.append(["900001", "Testamycin", "FDA approved", "TOP1", "900002", "Fakeplatin", "Clinical trial", "A7|AlkAg",
                 *[float(i % 7 * 10 - 30) for i in range(59)], "NA"])  # fmt: skip
    rows.append(["900001", "Testamycin", "FDA approved", "TOP1", "900003", "Placebonil", "-", "-",
                 *[float(i % 3 * 5) for i in range(60)]])  # fmt: skip
    # CellMiner's file lists some pairs a second time with the two compounds swapped and other scores.
    rows.append(["900002", "Fakeplatin", "Clinical trial", "A7|AlkAg", "900001", "Testamycin", "FDA approved", "TOP1",
                 *[float(i % 5 * 10 - 20) for i in range(60)]])  # fmt: skip
    _write_xlsx(path, rows, ["Footnotes:"])


def metadata_workbook(path: Path) -> None:
    rows: list[list[object]] = [
        ["CellMiner address:", "http://discover.nci.nih.gov/cellminer/"],
        [],
        [],
        [],
        [],
        [],
        [],
    ]
    rows.append(["Table 1: Metadata on the NCI-60 panel of cancer cell lines"])
    rows.append(["Cell Line Name", "tissue of origin a", "age a", "sex a", "histology a,c", "p53 e"])
    for name in CELL_LINES:
        shown = METADATA_NAMES.get(name, name.replace("-", "_").replace(" ", ""))
        tissue = {"BR": "Breast", "LE": "Leukemia", "ME": "Melanoma"}.get(name.split(":")[0], "Other")
        rows.append([shown, tissue, 50.0, "F", "Carcinoma", "WT"])
    rows.append(["Footnotes"])
    rows.append(["h ME:LOXIMVI is amelanotic."])
    _write_xls(path, rows, [])


def dataset_zip(target: Path, workbook_name: str, build, with_metadata: bool = False) -> Path:
    """Write a ZIP laid out like CellMiner's (output/<workbook>, output/documentation/...)."""
    work = target.parent / f"_{workbook_name}"
    build(work)
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w", zipfile.ZIP_DEFLATED) as archive:
        archive.write(work, f"output/{workbook_name}")
        if with_metadata:
            meta = target.parent / "_meta.xls"
            metadata_workbook(meta)
            archive.write(meta, "output/documentation/NCI60_CELL_LINE_METADATA.xls")
            meta.unlink()
    work.unlink()
    target.write_bytes(buffer.getvalue())
    return target


def all_zips(folder: Path) -> dict[str, Path]:
    """Build one synthetic ZIP for each data set the server knows."""
    folder.mkdir(parents=True, exist_ok=True)
    gene = lambda title, token="-": lambda p: gene_workbook(p, title, token)
    return {
        "drug_activity": dataset_zip(folder / "DTP_NCI60_ZSCORE.zip", "DTP_NCI60_ZSCORE.xlsx", drug_workbook, True),
        "transcript": dataset_zip(folder / "t.zip", "RNA__5_Platform.xls", gene("RNA: 5 Platform Gene Transcript")),
        "rnaseq": dataset_zip(folder / "r.zip", "RNA__RNA_seq.xls", gene("RNA: RNA-seq/composite expression", "na")),
        "exome_variants": dataset_zip(folder / "e.zip", "DNA__Exome.xls", exome_workbook),
        "copy_number": dataset_zip(folder / "c.zip", "DNA__aCGH.xls", gene("DNA: Combined aCGH")),
        "methylation": dataset_zip(folder / "m.zip", "DNA__450K.xls", gene("DNA: Illumina 450K methylation")),
        "protein_swath": dataset_zip(folder / "s.zip", "Protein__SWATH.xls", swath_workbook),
        "almanac": dataset_zip(folder / "a.zip", "DTP_NCI60_ALMANAC_COMBO_SCORE.xlsx", almanac_workbook),
    }
