import nci60_mcp


def test_package_has_version():
    assert nci60_mcp.__version__ is not None


def test_one_version_in_the_package_the_registry_file_and_the_cli():
    import json
    import tomllib
    from pathlib import Path

    from click.testing import CliRunner

    from nci60_mcp.main import run_app

    root = Path(__file__).parent.parent
    declared = tomllib.loads((root / "pyproject.toml").read_text())["project"]["version"]
    registry = json.loads((root / "server.json").read_text())
    assert declared == registry["version"] == registry["packages"][0]["version"]
    assert nci60_mcp.__version__ == declared
    assert CliRunner().invoke(run_app, ["--version"]).output.strip() == declared


def test_the_readme_states_the_number_of_other_cell_line_names():
    from pathlib import Path

    from nci60_mcp._datasets import CELL_LINE_NAME_ALIASES

    readme = (Path(__file__).parent.parent / "README.md").read_text()
    assert f"holds {len(CELL_LINE_NAME_ALIASES)} entries" in readme


def test_cli_download_and_status(monkeypatch, cellminer):
    from click.testing import CliRunner

    from nci60_mcp import _datasets
    from nci60_mcp.main import run_app

    monkeypatch.setattr(_datasets, "HttpClient", lambda **_: cellminer.client())
    runner = CliRunner()
    result = runner.invoke(run_app, ["download", "drug_activity", "almanac"])
    assert result.exit_code == 0, result.output
    assert "drug_activity:" in result.output and "4 rows" in result.output
    again = runner.invoke(run_app, ["download", "drug_activity"])
    assert "already here" in again.output
    status = runner.invoke(run_app, ["status"])
    assert '"ready": true' in status.output
    bad = runner.invoke(run_app, ["download", "proteome"])
    assert bad.exit_code != 0 and "Unknown data sets" in bad.output


def test_cli_download_reports_a_held_lock_without_a_traceback(monkeypatch, cellminer, other_download):
    from click.testing import CliRunner

    from nci60_mcp import _datasets
    from nci60_mcp.main import run_app

    monkeypatch.setattr(_datasets, "HttpClient", lambda **_: cellminer.client())
    result = CliRunner().invoke(run_app, ["download", "--all"])
    assert result.exit_code == 1 and isinstance(result.exception, SystemExit)
    assert (
        f"Error: Another process is downloading CellMiner data into this cache (process id {other_download.pid},"
        in (result.output)
    )
    assert "Traceback" not in result.output and cellminer.requests == []


def test_importing_the_package_does_not_import_scipy():
    import subprocess
    import sys

    code = "import sys, nci60_mcp; print(sorted(m for m in sys.modules if m.split('.')[0] == 'scipy')[:3])"
    done = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, check=True)
    assert done.stdout.strip() == "[]"


async def test_server_reports_the_package_version():
    from mcp.client import Client

    assert nci60_mcp.mcp.version == nci60_mcp.__version__
    async with Client(nci60_mcp.mcp) as client:
        assert client.server_info.version == nci60_mcp.__version__ != ""


def test_cli_h_shows_help():
    from click.testing import CliRunner

    from nci60_mcp.main import run_app

    for arguments in (["-h"], ["--help"], ["download", "-h"]):
        result = CliRunner().invoke(run_app, arguments)
        assert result.exit_code == 0 and result.output.startswith("Usage:"), (arguments, result.output)
    assert "--host" in CliRunner().invoke(run_app, ["-h"]).output
