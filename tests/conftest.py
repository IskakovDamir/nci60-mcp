from pathlib import Path

import httpx
import pytest

from nci60_mcp import _datasets
from nci60_mcp._datasets import DATASETS, DatasetStore
from nci60_mcp._http import HttpClient

from .synthetic import all_zips

pytest_plugins = ("pytest_asyncio",)


def pytest_addoption(parser: pytest.Parser) -> None:
    parser.addoption("--live", action="store_true", default=False, help="run tests that download data from CellMiner")


def pytest_collection_modifyitems(config: pytest.Config, items: list[pytest.Item]) -> None:
    if config.getoption("--live"):
        return
    skip_live = pytest.mark.skip(reason="live test; run with --live")
    for item in items:
        if "live" in item.keywords:
            item.add_marker(skip_live)


@pytest.fixture(autouse=True)
def isolated_cache(tmp_path, monkeypatch):
    """Give every test its own cache folder and a fresh shared store."""
    cache = tmp_path / "cache"
    monkeypatch.setenv("NCI60_MCP_CACHE_DIR", str(cache))
    _datasets.use_store(None)
    yield cache
    _datasets.use_store(None)


@pytest.fixture(scope="session")
def synthetic_zips(tmp_path_factory) -> dict[str, Path]:
    return all_zips(tmp_path_factory.mktemp("zips"))


@pytest.fixture
def store(synthetic_zips) -> DatasetStore:
    """A store with every synthetic data set installed, shared by the tools."""
    store = DatasetStore()
    for key, path in synthetic_zips.items():
        store.install(key, path, source={"url": DATASETS[key].url, "downloaded_at": "2030-01-02T00:00:00Z"})
    store._install_cell_lines(synthetic_zips["drug_activity"])
    _datasets.use_store(store)
    return store


class FakeCellMiner:
    """Serves the synthetic ZIPs at CellMiner's addresses and counts requests."""

    def __init__(self, zips: dict[str, Path]) -> None:
        self.files = {DATASETS[key].url: path.read_bytes() for key, path in zips.items()}
        self.requests: list[httpx.Request] = []

    def handler(self, request: httpx.Request) -> httpx.Response:
        self.requests.append(request)
        body = self.files.get(str(request.url))
        if body is None:
            return httpx.Response(404)
        if request.headers.get("range") == "bytes=0-0":
            return httpx.Response(206, headers={"content-range": f"bytes 0-0/{len(body)}"}, content=body[:1])
        return httpx.Response(200, headers={"content-type": "application/zip"}, content=body)

    def client(self) -> HttpClient:
        return HttpClient(transport=httpx.MockTransport(self.handler), backoff=0)


@pytest.fixture
def cellminer(synthetic_zips) -> FakeCellMiner:
    return FakeCellMiner(synthetic_zips)
