import math

import pytest

from nci60_mcp._tables import TableFormatError, cell_line_key, clean_header, read_table, to_number

from .synthetic import CELL_LINES, DRUG_A, drug_workbook, gene_workbook


def test_clean_header_removes_footnote_letters():
    assert clean_header("Gene name d") == "Gene name"
    assert clean_header("prior treatment a,b") == "prior treatment"
    assert clean_header("Selected? g") == "Selected?"
    assert clean_header("BR:MCF7") == "BR:MCF7"
    assert clean_header(None) == ""


def test_cell_line_key_matches_cellminer_spellings():
    assert cell_line_key("BR:MDA-MB-231") == cell_line_key("BR:MDA_MB_231")
    assert cell_line_key("BR:HS 578T") == cell_line_key("BR:HS578T")
    assert cell_line_key("OV:NCI/ADR-RES") == cell_line_key("OV:NCI_ADR_RES")


def test_to_number_reads_missing_markers():
    assert math.isnan(to_number("na"))
    assert math.isnan(to_number("-"))
    assert math.isnan(to_number(None))
    assert to_number("-", missing_as=0.0) == 0.0
    assert to_number("-0.27") == -0.27
    assert to_number(3) == 3.0
    with pytest.raises(TableFormatError):
        to_number("abc")


def test_read_xlsx_drug_table(tmp_path):
    path = tmp_path / "drugs.xlsx"
    drug_workbook(path)
    table = read_table(path)
    assert table.meta == {
        "title": "Compound activity z scores",
        "version": "9.99",
        "genome": "HG-19",
        "date": "01-02-2030",
    }
    assert table.annotation_columns == [
        "NSC #",
        "Drug name",
        "Clinical status",
        "Mechanism of action",
        "PubChem SID",
        "SMILES",
    ]
    assert table.cell_lines == CELL_LINES
    assert table.trailing_columns == ["Total experiments", "Total after quality control"]
    assert len(table.rows) == 4
    assert [float(v) for v in table.rows[0][1]] == list(DRUG_A)
    assert table.rows[0][2] == ["12", "10"]


def test_read_xls_gene_table(tmp_path):
    path = tmp_path / "genes.xls"
    gene_workbook(path, "RNA: test")
    table = read_table(path)
    assert table.meta["title"] == "RNA: test"
    assert table.annotation_columns[:2] == ["Gene name", "Entrez gene id"]
    assert [r[0][0] for r in table.rows] == ["GENEA", "GENEB", "GENEC", "GENED", "GENED", "-"]
    assert table.rows[0][1][5] == "-"


def test_rejects_a_workbook_without_cell_line_columns(tmp_path):
    import openpyxl

    path = tmp_path / "empty.xlsx"
    book = openpyxl.Workbook()
    book.active.append(["nothing", "here"])
    book.save(path)
    with pytest.raises(TableFormatError, match="no header row"):
        read_table(path)
