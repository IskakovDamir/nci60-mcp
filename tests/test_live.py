import pytest

from nci60_mcp import _datasets
from nci60_mcp._datasets import DATASETS, cell_line_index
from nci60_mcp.tools import correlate_drug_gene, top_correlates

pytestmark = pytest.mark.live


@pytest.fixture
def real_cache(monkeypatch):
    """Use the real user cache, downloading what is missing from CellMiner (slow: several minutes)."""
    monkeypatch.delenv("NCI60_MCP_CACHE_DIR", raising=False)
    store = _datasets.DatasetStore()
    for key in ("drug_activity", "transcript"):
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


def test_every_dataset_url_answers(real_cache):
    from nci60_mcp._http import HttpClient

    http = HttpClient(timeout=60.0)
    for spec in DATASETS.values():
        assert http.size(spec.url) > 100_000, spec.key
