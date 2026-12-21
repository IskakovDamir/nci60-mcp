import numpy as np
import pytest
from mcp.client import Client
from mcp.server.mcpserver.exceptions import ToolError
from scipy import stats

import nci60_mcp
from nci60_mcp._datasets import DATASETS
from nci60_mcp.tools import (
    correlate_drug_gene,
    dataset_status,
    get_almanac_combination,
    get_drug_activity,
    get_molecular_profile,
    list_cell_lines,
    search_compounds,
    top_correlates,
)

from .synthetic import CELL_LINES, DRUG_A, DRUG_B, EXOME_VARIANT_LINES, GENE_A, dataset_zip, gene_workbook


def _assert_source(result, *datasets):
    source = result["source"]
    assert [d["dataset"] for d in source["datasets"]] == list(datasets)
    assert source["datasets"][0]["cellminer_version"] == "9.99"
    assert any("Shankavaram" in c for c in source["citations"])
    assert "never redistributes" in source["terms"]
    assert "association" in source["caveat"]


def test_search_compounds_by_name_nsc_and_mechanism(store):
    assert [c["nsc"] for c in search_compounds("testa")["compounds"]] == ["900001"]
    assert search_compounds("NSC 900002")["compounds"][0]["name"] == "Fakeplatin"
    assert [c["nsc"] for c in search_compounds("AlkAg")["compounds"]] == ["900002"]
    approved = search_compounds("in", clinical_status="FDA approved")
    assert {c["clinical_status"] for c in approved["compounds"]} == {"FDA approved"}
    first = search_compounds("Testamycin")["compounds"][0]
    assert first["experiments"] == 12 and first["experiments_after_qc"] == 10
    _assert_source(search_compounds("testa"), "drug_activity")


def test_search_compounds_matches_every_part_of_a_mechanism_code(store):
    # CellMiner writes protein kinase mechanisms as "PK:EGFR,ERBB2": a class, a colon, targets separated by commas.
    for query in ("EGFR", "erbb2", "PK"):
        assert [c["nsc"] for c in search_compounds(query)["compounds"]] == ["900004"], query
    assert [c["nsc"] for c in search_compounds("A7")["compounds"]] == ["900002"]
    assert search_compounds("EGF")["matches"] == 0  # a part of a code has to match in full


def test_search_compounds_puts_the_entry_with_more_experiments_first(store):
    found = search_compounds("fakeplatin")["compounds"]
    assert [(c["nsc"], c["experiments_after_qc"]) for c in found] == [("900004", 25), ("900002", 3)]
    assert len(search_compounds("fakeplatin")["notes"]) == 2


def test_search_compounds_explains_an_empty_result(store):
    result = search_compounds("bortezomib")
    assert result["matches"] == 0 and result["compounds"] == []
    hint = result["notes"][0]
    assert "can differ from its common name" in hint and "quality control" in hint and "NSC number is exact" in hint


def test_get_drug_activity_orders_lines_by_sensitivity(store):
    result = get_drug_activity("NSC 900001")
    assert result["compound"]["name"] == "Testamycin"
    assert result["cell_lines_with_data"] == 60
    values = [e["value"] for e in result["activity"]]
    assert values == pytest.approx(list(DRUG_A))
    top = result["most_sensitive"]
    assert top[0]["value"] == max(values)
    assert [e["value"] for e in top] == sorted((e["value"] for e in top), reverse=True)
    assert result["activity"][CELL_LINES.index("LE:HL-60(TB)")]["tissue"] == "Leukemia"


def test_unknown_or_malformed_nsc(store):
    with pytest.raises(ToolError, match="NSC 123 is not among"):
        get_drug_activity("123")
    with pytest.raises(ToolError, match="not an NSC number"):
        get_drug_activity("topotecan")


def test_get_molecular_profile_and_peptides(store):
    answer = get_molecular_profile("genea")
    assert answer["value_description"].startswith("z-score of transcript level") and "values_mean" not in answer
    profile = answer["profiles"][0]
    assert profile["gene"] == "GENEA" and profile["cell_lines_with_data"] == 59
    assert profile["values"][5]["value"] is None
    exome = get_molecular_profile("VARC", dataset="exome_variants")["profiles"][0]
    assert [v["value"] for v in exome["values"][:3]] == [100.0, 0.0, 0.0]
    swath = get_molecular_profile("GENEA", dataset="protein_swath")
    assert [p["peptide"] for p in swath["profiles"]] == ["1_PEPTIDEA_2"]  # the row CellMiner did not select is left out
    with pytest.raises(ToolError, match="not in RNA: 5 Platform"):
        get_molecular_profile("NOSUCHGENE")
    with pytest.raises(ToolError, match="'proteome' is not a valid dataset. Valid values: transcript, rnaseq,"):
        get_molecular_profile("GENEA", dataset="proteome")


@pytest.mark.parametrize("method", ["pearson", "spearman"])
def test_correlate_drug_gene_matches_scipy(store, method):
    result = correlate_drug_gene("900001", "GENEA", method=method)
    mask = np.ones(60, dtype=bool)
    mask[5] = False
    reference = (stats.pearsonr if method == "pearson" else stats.spearmanr)(DRUG_A[mask], GENE_A[mask])
    found = result["correlations"][0]
    assert found["n"] == 59
    assert found["r"] == pytest.approx(reference[0], abs=5e-5)
    assert found["p_value"] == pytest.approx(reference[1], rel=1e-2)
    _assert_source(result, "drug_activity", "transcript")


def test_top_correlates_ranks_genes_for_a_compound(store):
    result = top_correlates(nsc="900001", min_lines=30)
    assert result["results"][0]["gene"] == "GENEA"
    assert result["features_tested"] == 4 and result["features_skipped"] == 1
    assert all(0 <= r["q_value"] <= 1 for r in result["results"])
    assert result["results"][0]["q_value"] >= result["results"][0]["p_value"]


def test_top_correlates_ranks_compounds_for_a_gene(store):
    result = top_correlates(gene="GENEA")
    names = [r["name"] for r in result["results"]]
    assert names[0] in {"Testamycin", "Fakeplatin"}
    assert "Placebonil" not in names
    negative = top_correlates(gene="GENEA", direction="negative")
    assert [r["name"] for r in negative["results"]] == ["Fakeplatin"]
    assert negative["results"][0]["r"] == pytest.approx(
        stats.pearsonr(np.delete(DRUG_B, [3, 5]), np.delete(GENE_A, [3, 5]))[0], abs=5e-5
    )
    approved = top_correlates(gene="GENEA", clinical_status="FDA approved")
    assert [r["name"] for r in approved["results"]] == ["Testamycin"]


def test_top_correlates_input_checks(store):
    with pytest.raises(ToolError, match="exactly one of nsc"):
        top_correlates(nsc="900001", gene="GENEA")
    with pytest.raises(ToolError, match="exactly one of nsc"):
        top_correlates()
    with pytest.raises(ToolError, match="min_lines"):
        top_correlates(nsc="900001", min_lines=5)


def test_almanac_pair_listed_once(store):
    result = get_almanac_combination("900003", "900001")
    assert result["rows_for_pair"] == 1
    (record,) = result["records"]
    assert [p["name"] for p in record["pair"]] == ["Testamycin", "Placebonil"]
    assert record["cell_lines_with_data"] == 60 and record["mean_score"] == 5.0
    assert len(result["notes"]) == 1
    with pytest.raises(ToolError, match="combined with 1 compounds"):
        get_almanac_combination("900002", "900003")
    _assert_source(result, "almanac")


def test_almanac_pair_listed_in_both_orders_returns_both_rows(store):
    result = get_almanac_combination("900002", "900001")
    assert result["rows_for_pair"] == 2
    first, second = result["records"]
    assert (first["table_row"], second["table_row"]) == (1, 3)  # file order
    assert [p["name"] for p in first["pair"]] == ["Testamycin", "Fakeplatin"]
    assert [p["name"] for p in second["pair"]] == ["Fakeplatin", "Testamycin"]
    assert first["cell_lines_with_data"] == 59 and first["scores"][-1]["value"] is None
    assert second["cell_lines_with_data"] == 60 and second["scores"][0]["value"] == -20.0
    assert first["mean_score"] != second["mean_score"]
    assert any("2 rows" in note and "each order" in note and "differ" in note for note in result["notes"])
    _assert_source(result, "almanac")


def test_list_cell_lines(store):
    result = list_cell_lines()
    assert [c["cell_line"] for c in result["cell_lines"]] == CELL_LINES
    assert result["cell_lines"][0]["tissue_of_origin"] == "Breast"
    assert "Leukemia" in result["tissues"]
    assert "h ME:LOXIMVI is amelanotic." in result["metadata_notes"]


def test_dataset_status(store):
    status = dataset_status()
    assert all(entry["ready"] for entry in status["datasets"].values())


async def test_tools_over_mcp(store):
    async with Client(nci60_mcp.mcp) as client:
        names = {t.name for t in (await client.list_tools()).tools}
        assert names == {
            "correlate_drug_gene",
            "dataset_status",
            "get_almanac_combination",
            "get_drug_activity",
            "get_molecular_profile",
            "list_cell_lines",
            "search_compounds",
            "top_correlates",
        }
        ok = await client.call_tool("correlate_drug_gene", {"nsc": "900001", "gene": "GENEA"})
        assert not ok.is_error and ok.structured_content["correlations"][0]["n"] == 59
        bad = await client.call_tool("get_drug_activity", {"nsc": "1"})
        assert bad.is_error and "is not among" in bad.content[0].text


def test_top_correlates_ranks_only_selected_swath_peptides(store):
    result = top_correlates(nsc="900001", dataset="protein_swath", min_lines=30)
    assert result["features_tested"] == 2
    assert {r["peptide"] for r in result["results"]} == {"1_PEPTIDEA_2", "3_PEPTIDEC_2"}


def _mentions_zero_rule(result):
    return any("counts a missing" in note and "as 0" in note for note in result["notes"])


def test_note_where_cellminer_counts_a_missing_value_as_zero(store):
    # GENEA has no value for one cell line; CellMiner's web tool counts that as 0 in copy number and SWATH data.
    assert _mentions_zero_rule(correlate_drug_gene("900001", "GENEA", dataset="copy_number"))
    assert _mentions_zero_rule(correlate_drug_gene("900001", "GENEB", dataset="protein_swath"))
    assert not _mentions_zero_rule(correlate_drug_gene("900001", "GENEB", dataset="copy_number"))  # no missing value
    assert _mentions_zero_rule(top_correlates(nsc="900001", dataset="copy_number"))
    assert _mentions_zero_rule(top_correlates(gene="GENEA", dataset="protein_swath"))
    # CellMiner's web tool leaves the line out in the four other data sets, so their answers never carry the note.
    for dataset, gene in (
        ("transcript", "GENEA"),
        ("rnaseq", "GENEA"),
        ("methylation", "GENEA"),
        ("exome_variants", "VARA"),
    ):
        assert not _mentions_zero_rule(correlate_drug_gene("900001", gene, dataset=dataset)), dataset
        assert not _mentions_zero_rule(top_correlates(nsc="900001", dataset=dataset)), dataset
        assert not _mentions_zero_rule(top_correlates(gene=gene, dataset=dataset)), dataset


def test_rows_of_a_gene_listed_twice_are_told_apart(store):
    profile = get_molecular_profile("GENED")
    assert [p["table_row"] for p in profile["profiles"]] == [4, 5]
    assert any("2 rows named GENED" in note for note in profile["notes"])
    single = get_molecular_profile("GENEA")
    assert "table_row" not in single["profiles"][0] and single["notes"] == []
    result = correlate_drug_gene("900001", "GENED")
    assert [c["table_row"] for c in result["correlations"]] == [4, 5]
    assert result["correlations"][0]["r"] != result["correlations"][1]["r"]
    assert any("2 rows named GENED" in note for note in result["notes"])
    ranking = top_correlates(nsc="900001")
    assert sorted(r["table_row"] for r in ranking["results"] if r["gene"] == "GENED") == [4, 5]
    assert all("table_row" not in r for r in ranking["results"] if r["gene"] != "GENED")


def test_ranking_compounds_for_a_gene_listed_twice_names_the_row_it_uses(store):
    result = top_correlates(gene="GENED")
    assert result["gene"]["table_row"] == 4
    assert any("2 rows named GENED" in note and "table_row 4" in note for note in result["notes"])
    assert not any("rows named" in note for note in top_correlates(gene="GENEA")["notes"])


def test_rows_without_a_gene_name_are_left_out_of_rankings(store):
    ranking = top_correlates(nsc="900001")
    assert ranking["unnamed_rows_left_out"] == 1
    assert all(r.get("gene") for r in ranking["results"])
    assert any("1 row" in note and "no gene name" in note for note in ranking["notes"])


def test_enumerated_arguments_list_their_valid_values(store):
    with pytest.raises(ToolError, match="'approved' is not a valid clinical_status. Valid values: FDA approved, Cl"):
        search_compounds("testa", clinical_status="approved")
    with pytest.raises(ToolError, match="not a valid clinical_status"):
        top_correlates(gene="GENEA", clinical_status="approved")
    with pytest.raises(ToolError, match="'kendall' is not a valid method. Valid values: pearson, spearman."):
        correlate_drug_gene("900001", "GENEA", method="kendall")
    with pytest.raises(ToolError, match="'up' is not a valid direction. Valid values: both, positive, negative."):
        top_correlates(nsc="900001", direction="up")
    # Case does not matter, and the answer names the value as CellMiner writes it.
    assert search_compounds("testa", clinical_status="fda approved")["matches"] == 1
    assert get_molecular_profile("GENEA", dataset="RNAseq")["dataset"] == "rnaseq"


async def test_enumerations_reach_the_client_and_fail_with_a_plain_message(store):
    async with Client(nci60_mcp.mcp) as client:
        tools = {t.name: t.input_schema["properties"] for t in (await client.list_tools()).tools}
        assert tools["get_molecular_profile"]["dataset"]["enum"][0] == "transcript"
        assert tools["search_compounds"]["clinical_status"]["anyOf"][0]["enum"] == ["FDA approved", "Clinical trial"]
        assert tools["top_correlates"]["method"]["enum"] == ["pearson", "spearman"]
        assert tools["top_correlates"]["direction"]["enum"] == ["both", "positive", "negative"]
        bad = await client.call_tool("get_molecular_profile", {"gene": "GENEA", "dataset": "proteome"})
        assert bad.is_error and "Valid values: transcript, rnaseq" in bad.content[0].text
        assert "pydantic" not in bad.content[0].text
        silent = await client.call_tool("search_compounds", {"query": "testa", "clinical_status": "approved"})
        assert silent.is_error and "Valid values: FDA approved, Clinical trial" in silent.content[0].text


async def test_nsc_numbers_may_be_integers(store):
    assert get_drug_activity(900001)["compound"]["name"] == "Testamycin"
    async with Client(nci60_mcp.mcp) as client:
        calls = {
            "get_drug_activity": {"nsc": 900001},
            "correlate_drug_gene": {"nsc": 900001, "gene": "GENEA"},
            "top_correlates": {"nsc": 900001},
            "get_almanac_combination": {"nsc_a": 900001, "nsc_b": 900002},
            "search_compounds": {"query": 900001},
        }
        for name, arguments in calls.items():
            result = await client.call_tool(name, arguments)
            assert not result.is_error, (name, result.content[0].text)
        found = await client.call_tool("search_compounds", {"query": 900001})
        assert found.structured_content["compounds"][0]["nsc"] == "900001"


async def test_unknown_and_missing_arguments_are_named(store):
    async with Client(nci60_mcp.mcp) as client:
        # "data_set" used to be dropped without a word, and the default data set answered instead.
        misspelt = await client.call_tool("get_molecular_profile", {"gene": "GENEA", "data_set": "rnaseq"})
        assert misspelt.is_error
        text = misspelt.content[0].text
        assert "get_molecular_profile has no argument 'data_set'" in text
        assert "Its arguments are: gene, dataset" in text
        missing = await client.call_tool("correlate_drug_gene", {"gene": "GENEA"})
        assert missing.is_error and "correlate_drug_gene needs the argument 'nsc'" in missing.content[0].text
        assert "pydantic" not in missing.content[0].text
        fine = await client.call_tool("list_cell_lines", {})
        assert not fine.is_error


async def test_get_molecular_profile_has_no_all_peptides_argument(store):
    # Every row of CellMiner's SWATH file is marked as selected, so the option changed nothing and was removed.
    async with Client(nci60_mcp.mcp) as client:
        tools = {tool.name: tool for tool in (await client.list_tools()).tools}
        assert list(tools["get_molecular_profile"].input_schema["properties"]) == ["gene", "dataset", "cell_line"]
        result = await client.call_tool("get_molecular_profile", {"gene": "GENEA", "all_peptides": True})
        assert result.is_error and "has no argument 'all_peptides'" in result.content[0].text


async def test_tools_without_arguments_accept_a_placeholder_argument(store):
    # Some MCP clients send a placeholder argument to a tool that takes none. A misspelt name cannot change the
    # answer of such a tool, so the argument is ignored there.
    async with Client(nci60_mcp.mcp) as client:
        for name in ("list_cell_lines", "dataset_status"):
            result = await client.call_tool(name, {"random_string": "dummy"})
            assert not result.is_error, (name, result.content[0].text)
            assert result.structured_content["source"]


def test_cell_line_filter_accepts_the_common_spellings(store):
    full = get_drug_activity("900001")
    index = CELL_LINES.index("CNS:SF-268")
    for spelling in ("SF-268", "SF268", "CNS:SF_268", "cns:sf-268"):
        one = get_drug_activity("900001", cell_line=spelling)
        assert one["cell_line"] == "CNS:SF-268", spelling
        assert one["activity"] == [full["activity"][index]]
        assert "most_sensitive" not in one and one["cell_lines_with_data"] == 60
    # CellMiner's metadata sheet writes these two lines without their suffix.
    assert get_drug_activity("900001", cell_line="HL-60")["cell_line"] == "LE:HL-60(TB)"
    assert get_drug_activity("900001", cell_line="LC:A549")["cell_line"] == "LC:A549/ATCC"
    profile = get_molecular_profile("GENEA", cell_line="SF268")  # GENEA has no value for this line
    assert profile["cell_line"] == "CNS:SF-268"
    assert profile["profiles"][0]["values"] == [{"cell_line": "CNS:SF-268", "value": None, "tissue": "Other"}]
    assert any("no value" in note for note in profile["notes"])
    assert len(get_molecular_profile("GENEA")["profiles"][0]["values"]) == 60


def test_cell_line_filter_accepts_the_usual_other_names(store):
    full = get_drug_activity("900001")
    for spelling, cellminer_name in (
        ("786-O", "RE:786-0"),  # CellMiner writes the renal line with a zero, everyone else with the letter O
        ("H460", "LC:NCI-H460"),
        ("MDA-MB-231/ATCC", "BR:MDA-MB-231"),  # the name of DTP's own NCI-60 screen list
        ("NIH:OVCAR-3", "OV:OVCAR-3"),
        ("U-251MG", "CNS:U251"),
        ("MCF7-ADR-RES", "OV:NCI/ADR-RES"),  # the name this line carried before OVCAR-8 was shown to be its parent
        ("SR-786", "LE:SR"),
        ("BR:MDA-N", "ME:MDA-N"),  # DTP's screen list puts MDA-N under breast
    ):
        one = get_drug_activity("900001", cell_line=spelling)
        assert one["cell_line"] == cellminer_name, spelling
        assert one["activity"] == [full["activity"][CELL_LINES.index(cellminer_name)]]
    assert get_molecular_profile("GENEA", cell_line="h460")["cell_line"] == "LC:NCI-H460"


def test_every_other_name_means_one_cell_line_of_the_panel(store):
    from nci60_mcp._datasets import CELL_LINE_NAME_ALIASES
    from nci60_mcp._tables import cell_line_key

    names = {cell_line_key(name): name for name in CELL_LINES}
    short = {cell_line_key(name.partition(":")[2]): name for name in CELL_LINES}
    for alias, target in CELL_LINE_NAME_ALIASES.items():
        assert target in CELL_LINES, (alias, target)
        assert alias == cell_line_key(alias) and len(alias) >= 3, alias
        # An alias that CellMiner's own names already cover would be a second, silent rule for the same name.
        assert alias not in names and alias not in short, alias
        assert get_drug_activity("900001", cell_line=alias)["cell_line"] == target, alias
    # MDA-MB-468 and the lines of earlier panels are on DTP's list and outside CellMiner's 60.
    with pytest.raises(ToolError, match="not one of the 60"):
        get_drug_activity("900001", cell_line="MDA-MB-468")


def test_cell_line_outside_the_panel_is_refused(store):
    with pytest.raises(ToolError, match="'HeLa' is not one of the 60 NCI-60 cell lines"):
        get_drug_activity("900001", cell_line="HeLa")
    with pytest.raises(ToolError, match="list_cell_lines"):
        get_molecular_profile("GENEA", cell_line="XYZ-1")


def test_each_cell_line_is_found_under_its_own_name_with_or_without_the_tissue_prefix():
    from nci60_mcp.tools._common import find_cell_line

    # CELL_LINES holds CellMiner's 60 names. Every name, and every name without its prefix, has to find its own line.
    for index, name in enumerate(CELL_LINES):
        assert find_cell_line(CELL_LINES, name) == index, name
        assert find_cell_line(CELL_LINES, name.partition(":")[2]) == index, name


def _install_transcript_with_rotated_columns(store, tmp_path):
    # A rotation by 7 columns: its inverse is a rotation by 53, so pairing the lines the wrong way round gives other
    # values. A reversal would not show that, since reversing twice restores the order.
    rotate = [(i + 7) % 60 for i in range(60)]
    build = lambda path: gene_workbook(path, "RNA: 5 Platform Gene Transcript", order=rotate)
    archive = dataset_zip(tmp_path / "rotated.zip", "RNA__5_Platform.xls", build)
    store.install("transcript", archive, source={"url": DATASETS["transcript"].url, "downloaded_at": "2030-01-02"})
    assert store.load("transcript").meta["cell_lines"] == CELL_LINES[7:] + CELL_LINES[:7]


def test_correlations_pair_cell_lines_by_name_when_two_files_order_them_differently(store, tmp_path):
    one = correlate_drug_gene("900001", "GENEA")["correlations"][0]
    genes = top_correlates(nsc="900001")["results"]
    compounds = top_correlates(gene="GENEA")["results"]
    _install_transcript_with_rotated_columns(store, tmp_path)
    assert correlate_drug_gene("900001", "GENEA")["correlations"][0] == one
    assert top_correlates(nsc="900001")["results"] == genes
    assert top_correlates(gene="GENEA")["results"] == compounds
    profile = get_molecular_profile("GENEA", cell_line="SF-268")
    assert profile["profiles"][0]["values"][0]["value"] is None  # still the line without a value


def test_correlation_is_refused_when_the_two_files_hold_different_cell_lines(store):
    store.load("transcript").meta["cell_lines"][0] = "XX:OTHER"
    with pytest.raises(ToolError, match="cannot be paired"):
        correlate_drug_gene("900001", "GENEA")
    with pytest.raises(ToolError, match="XX:OTHER"):
        top_correlates(nsc="900001")


def test_exome_answers_count_the_lines_that_carry_a_variant(store):
    profile = get_molecular_profile("VARA", dataset="exome_variants")["profiles"][0]
    assert profile["variant_lines"] == 12 and profile["cell_lines_with_data"] == 60
    one = correlate_drug_gene("900001", "VARB", dataset="exome_variants")
    assert (one["correlations"][0]["variant_lines"], one["correlations"][0]["n"]) == (1, 60)
    assert any("variant_lines" in note and "unreliable" in note for note in one["notes"])
    other = correlate_drug_gene("900001", "GENEA")
    assert "variant_lines" not in other["correlations"][0]
    assert not any("variant_lines" in note for note in other["notes"])
    # Fakeplatin has no value for the fourth cell line, where VARD carries one of its three variants. That line is
    # not used, so it does not count towards the variant lines.
    assert 3 in EXOME_VARIANT_LINES["VARD"]
    in_fourth_line = correlate_drug_gene("900002", "VARD", dataset="exome_variants")["correlations"][0]
    assert (in_fourth_line["variant_lines"], in_fourth_line["n"]) == (2, 59)


def test_exome_rankings_need_a_minimum_number_of_variant_lines(store):
    ranking = top_correlates(nsc="900001", dataset="exome_variants")
    assert ranking["min_variant_lines"] == 3
    assert {r["gene"]: r["variant_lines"] for r in ranking["results"]} == {"VARA": 12, "VARD": 3}
    assert (ranking["features_tested"], ranking["features_skipped"]) == (2, 2)
    assert any("min_variant_lines" in note for note in ranking["notes"])
    everything = top_correlates(nsc="900001", dataset="exome_variants", min_variant_lines=1)
    assert everything["features_tested"] == 4
    assert {r["gene"] for r in everything["results"]} == {"VARA", "VARB", "VARC", "VARD"}
    by_gene = top_correlates(gene="VARA", dataset="exome_variants")
    assert [r["variant_lines"] for r in by_gene["results"]] == [12] * len(by_gene["results"])
    assert top_correlates(gene="VARB", dataset="exome_variants")["features_tested"] == 0
    # With Fakeplatin, VARD has two variant lines among the lines used, so it falls below the minimum of 3 and is
    # skipped, in the ranking of genes for Fakeplatin and in the ranking of compounds for VARD.
    assert {r["gene"] for r in top_correlates(nsc="900002", dataset="exome_variants")["results"]} == {"VARA"}
    assert [r["nsc"] for r in top_correlates(gene="VARD", dataset="exome_variants")["results"]] == ["900001"]
    with pytest.raises(ToolError, match="min_variant_lines must be between 1 and 60"):
        top_correlates(nsc="900001", dataset="exome_variants", min_variant_lines=0)
    assert "min_variant_lines" not in top_correlates(nsc="900001")


def test_an_empty_exome_ranking_of_compounds_says_why(store):
    # VARB carries a variant in one cell line, so every compound falls below min_variant_lines and nothing is ranked.
    empty = top_correlates(gene="VARB", dataset="exome_variants")
    assert empty["features_tested"] == 0 and empty["results"] == []
    assert empty["gene_variant_lines"] == 1
    reason = [note for note in empty["notes"] if "VARB carries a variant" in note]
    assert reason and "1 of the 60 cell lines" in reason[0] and "min_variant_lines (3)" in reason[0]
    assert "min_variant_lines" in reason[0] and "ranking is empty" in reason[0]
    # The same call with a lower minimum ranks the compounds and drops the note.
    lower = top_correlates(gene="VARB", dataset="exome_variants", min_variant_lines=1)
    assert lower["results"] and lower["gene_variant_lines"] == 1
    assert not any("carries a variant" in note for note in lower["notes"])
    # A gene with enough variant lines is ranked and says nothing about an empty ranking.
    assert top_correlates(gene="VARA", dataset="exome_variants")["gene_variant_lines"] == 12
    assert not any(
        "carries a variant" in note for note in top_correlates(gene="VARA", dataset="exome_variants")["notes"]
    )
    assert "gene_variant_lines" not in top_correlates(gene="GENEA")


def test_an_exome_gene_without_a_variant_line_gets_no_advice_to_lower_the_minimum(store, tmp_path, monkeypatch):
    # A gene with no variant line has a constant profile of 0, so no value of min_variant_lines (at least 1) can rank
    # compounds against it, and the note must not suggest calling again with a lower one.
    from . import synthetic

    monkeypatch.setitem(synthetic.EXOME_VARIANT_LINES, "VARE", [])
    archive = dataset_zip(tmp_path / "exome.zip", "DNA__Exome.xls", synthetic.exome_workbook)
    store.install("exome_variants", archive, source={"url": DATASETS["exome_variants"].url, "downloaded_at": "2030"})
    for minimum in (1, 3):
        empty = top_correlates(gene="VARE", dataset="exome_variants", min_variant_lines=minimum)
        assert empty["results"] == [] and empty["gene_variant_lines"] == 0
        reason = [note for note in empty["notes"] if note.startswith("VARE carries no variant")]
        assert reason and "any of the 60 cell lines" in reason[0], empty["notes"]
        assert not any("Call again" in note for note in empty["notes"]), empty["notes"]
    # VARB, with one variant line, still gets the advice.
    one = top_correlates(gene="VARB", dataset="exome_variants")
    assert any("Call again with a lower min_variant_lines" in note for note in one["notes"])


def test_dataset_status_carries_the_source_block(store):
    status = dataset_status()
    assert [d["dataset"] for d in status["source"]["datasets"]] == list(DATASETS)
    assert status["source"]["datasets"][0]["downloaded_at"] == "2030-01-02T00:00:00Z"
    assert any("Shankavaram" in c for c in status["source"]["citations"]) and status["source"]["caveat"]


def test_dataset_status_has_a_source_block_before_any_download():
    status = dataset_status()
    assert status["source"]["datasets"] == [] and "CellMiner" in status["source"]["publisher"]
    assert not any(entry["ready"] for entry in status["datasets"].values())


async def test_tools_are_annotated_as_read_only(store):
    async with Client(nci60_mcp.mcp) as client:
        annotations = {tool.name: tool.annotations for tool in (await client.list_tools()).tools}
    assert all(a is not None and a.read_only_hint is True for a in annotations.values())
    # dataset_status reads the local cache only; every other tool may start a download from CellMiner.
    assert {name for name, a in annotations.items() if a.open_world_hint is False} == {"dataset_status"}
    assert all(a.open_world_hint is True for name, a in annotations.items() if name != "dataset_status")
