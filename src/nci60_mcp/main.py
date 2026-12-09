import json
import sys
import time

import click

from .tools import *  # noqa: F403 import all tools to register them


@click.group(name="nci60-mcp", invoke_without_command=True, context_settings={"help_option_names": ["-h", "--help"]})
@click.option(
    "-t",
    "--transport",
    "transport",
    type=click.Choice(["stdio", "streamable-http"]),
    default="stdio",
    envvar="MCP_TRANSPORT",
    help="MCP transport. Defaults to 'stdio'.",
)
@click.option("-p", "--port", "port", type=int, default=8000, envvar="MCP_PORT", help="Port for streamable HTTP.")
@click.option(
    "--host", "hostname", type=str, default="127.0.0.1", envvar="MCP_HOSTNAME", help="Host for streamable HTTP."
)
@click.option("-v", "--version", "version", is_flag=True, help="Print the package version and exit.")
@click.pass_context
def run_app(
    ctx: click.Context, transport: str = "stdio", port: int = 8000, hostname: str = "127.0.0.1", version: bool = False
) -> None:
    """Run the MCP server "nci60-mcp" over stdio (default) or streamable HTTP.

    Use the `download` command to fetch CellMiner's data sets ahead of time.
    """
    if version:
        from nci60_mcp import __version__

        click.echo(__version__)
        sys.exit(0)
    if ctx.invoked_subcommand is not None:
        return

    from nci60_mcp.mcp import mcp

    if transport == "streamable-http":
        mcp.run(transport="streamable-http", host=hostname, port=port)
    else:
        mcp.run(transport="stdio")


@run_app.command(name="download")
@click.argument("datasets", nargs=-1)
@click.option("--all", "everything", is_flag=True, help="Download every data set the server uses.")
@click.option("--force", is_flag=True, help="Download again even if the data set is already on this machine.")
def download_command(datasets: tuple[str, ...], everything: bool, force: bool) -> None:
    """Download CellMiner data sets (for example `download --all`, or `download drug_activity transcript`)."""
    import logging

    from mcp.server.mcpserver.exceptions import ToolError

    from nci60_mcp._datasets import DATASETS, DatasetStore, FetchLock, cache_dir

    logging.getLogger("httpx").setLevel(logging.WARNING)

    keys = list(DATASETS) if everything or not datasets else list(datasets)
    unknown = [k for k in keys if k not in DATASETS]
    if unknown:
        raise click.ClickException(f"Unknown data sets {unknown}; choose from {list(DATASETS)}.")
    store = DatasetStore()
    click.echo(f"Cache folder: {cache_dir()}")
    try:
        with FetchLock(cache_dir()) as lock:
            for key in keys:
                if store.is_ready(key) and not force:
                    click.echo(f"  {key}: already here")
                    continue
                started = time.monotonic()

                def progress(received: int, total: int | None, key: str = key, last: list[float] = [0.0]) -> None:  # noqa: B006
                    lock.heartbeat()
                    if time.monotonic() - last[0] >= 5:
                        last[0] = time.monotonic()
                        click.echo(f"  {key}: {received / 1e6:.1f} MB")

                meta = store.fetch(key, progress=progress)
                click.echo(
                    f"  {key}: {meta.get('zip_bytes', 0) / 1e6:.1f} MB in {time.monotonic() - started:.0f} s, "
                    f"{meta['rows']:,} rows, CellMiner {meta.get('version')} ({meta.get('date')})"
                )
    except ToolError as exc:  # a held lock or a failed download: a message for the terminal, no traceback
        raise click.ClickException(str(exc)) from exc


@run_app.command(name="status")
def status_command() -> None:
    """Show which data sets are on this machine and their CellMiner version."""
    from nci60_mcp._datasets import get_store, status_dict

    click.echo(json.dumps(status_dict(get_store()), indent=2))


if __name__ == "__main__":
    run_app()
