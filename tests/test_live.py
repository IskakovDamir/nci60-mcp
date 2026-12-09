import pytest

from nci60_mcp import _datasets
from nci60_mcp._datasets import DATASETS, cell_line_index
from nci60_mcp.tools import correlate_drug_gene, get_almanac_combination, search_compounds, top_correlates

pytestmark = pytest.mark.live


@pytest.fixture
def real_cache(monkeypatch):
    """Use the real user cache, downloading what is missing from CellMiner (slow: several minutes)."""
    monkeypatch.delenv("NCI60_MCP_CACHE_DIR", raising=False)
    store = _datasets.DatasetStore()
    for key in ("drug_activity", "transcript", "almanac"):
        if not store.is_ready(key):
            store.fetch(key)
    _datasets.use_store(store)
    return store


def test_real_files_parse_and_match_the_cell_line_metadata(real_cache):
    drugs = real_cache.load("drug_activity")
    assert drugs.values.shape[1] == 60
    assert all(m is not None for m in cell_line_index(drugs.meta["cell_lines"], real_cache.cell_lines()["lines"]))
    assert drugs.meta["version"]


def test_slfn11_tops_the_genes_for_topotecan(real_cache):
    result = top_correlates(nsc="609699", limit=1)
    assert result["results"][0]["gene"] == "SLFN11"


def test_slfn11_topotecan_value_recorded_in_docs(real_cache):
    if real_cache.load("drug_activity").meta.get("version") != "2.16":
        pytest.skip("the recorded value belongs to CellMiner 2.16")
    found = correlate_drug_gene("609699", "SLFN11")["correlations"][0]
    assert (found["r"], found["n"]) == (0.7762, 60)


def test_search_ranks_by_experiments_and_reads_protein_kinase_codes(real_cache):
    found = search_compounds("doxorubicin")["compounds"]
    assert found[0]["experiments_after_qc"] == max(c["experiments_after_qc"] for c in found[:2])
    kinase = [c for c in search_compounds("EGFR", limit=100)["compounds"] if "EGFR" not in c["name"].upper()]
    assert kinase and all("EGFR" in c["mechanism_of_action"] for c in kinase)


def test_almanac_pair_listed_in_both_orders_gives_two_records(real_cache):
    if real_cache.load("almanac").meta.get("version") != "2.16":
        pytest.skip("the pair was checked in CellMiner 2.16")
    result = get_almanac_combination("740", "226080")
    assert result["rows_for_pair"] == 2
    orders = [[compound["nsc"] for compound in record["pair"]] for record in result["records"]]
    assert orders == [["740", "226080"], ["226080", "740"]]
    assert result["records"][0]["mean_score"] != result["records"][1]["mean_score"]


def test_every_dataset_url_answers(real_cache):
    from nci60_mcp._http import HttpClient

    http = HttpClient(timeout=60.0)
    for spec in DATASETS.values():
        assert http.size(spec.url) > 100_000, spec.key
