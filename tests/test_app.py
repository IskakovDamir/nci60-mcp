import nci60_mcp


def test_package_has_version():
    assert nci60_mcp.__version__ is not None


def test_cli_download_and_status(monkeypatch, cellminer):
    from click.testing import CliRunner

    from nci60_mcp import _datasets
    from nci60_mcp.main import run_app

    monkeypatch.setattr(_datasets, "HttpClient", lambda **_: cellminer.client())
    runner = CliRunner()
    result = runner.invoke(run_app, ["download", "drug_activity", "almanac"])
    assert result.exit_code == 0, result.output
    assert "drug_activity:" in result.output and "3 rows" in result.output
    again = runner.invoke(run_app, ["download", "drug_activity"])
    assert "already here" in again.output
    status = runner.invoke(run_app, ["status"])
    assert '"ready": true' in status.output
    bad = runner.invoke(run_app, ["download", "proteome"])
    assert bad.exit_code != 0 and "Unknown data sets" in bad.output
