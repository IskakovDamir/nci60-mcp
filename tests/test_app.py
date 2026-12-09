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
    assert declared == registry["version"] == registry["packages"][0]["version"] == "0.1.0"
    assert nci60_mcp.__version__ == declared
    assert CliRunner().invoke(run_app, ["--version"]).output.strip() == declared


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


def test_cli_download_reports_a_held_lock_without_a_traceback(isolated_cache):
    import json
    import os

    from click.testing import CliRunner

    from nci60_mcp.main import run_app

    isolated_cache.mkdir(parents=True, exist_ok=True)
    (isolated_cache / "download.lock").write_text(
        json.dumps({"pid": os.getpid(), "started_at": "2030-01-02T00:00:00Z"})
    )
    result = CliRunner().invoke(run_app, ["download", "--all"])
    assert result.exit_code == 1 and isinstance(result.exception, SystemExit)
    assert "Error: Another process" in result.output and "Traceback" not in result.output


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
