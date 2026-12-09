# Contributing to nci60-mcp

Reports and pull requests are welcome. This file says what helps most and how to work on the code.

## Reporting a problem

Open an issue at https://github.com/IskakovDamir/nci60-mcp/issues. The most useful report is a number that differs from what CellMiner shows: give the tool, the arguments, the answer you got, the value you expected and where that value can be seen (for example CellMiner's Pattern comparison output for the same compound, or the value in the CellMiner download file). For any other problem, include the version (`pip show nci60-mcp`), your Python version and the full error text.

## Proposing a change

For a new tool or a change in what an existing tool returns, open an issue first and describe the question an agent or a person cannot answer today. Small fixes can go straight to a pull request.

## Working on the code

```bash
git clone https://github.com/IskakovDamir/nci60-mcp
cd nci60-mcp
uv venv && uv pip install -e ".[test]"
uv run pytest
uvx ruff check . && uvx ruff format --check .
```

The offline tests run on fixtures and need no network. `uv run pytest --live` also downloads the real CellMiner files and checks recorded results on them, and a weekly workflow runs the same live tests. Set `NCI60_MCP_CACHE_DIR` to keep downloads and caches in a folder of your choice.

## What every change has to keep

- Statistics are checked against an independent implementation: scipy in the test suite, and CellMiner's Pattern comparison in `docs/acceptance.md`, which the server matches for transcript, RNA-seq and exome variant data and which lists where and why methylation, copy number and SWATH results differ. Run `scripts/compare_pattern_comparison.py` again after a change to the statistics.
- CellMiner's files are downloaded to the user's machine and are never shipped with the package.
- Every tool has type hints, and every answer carries a `source` block that names the source, the retrieval time and the caveats the source attaches to its data.
- A bug fix comes with a test that fails without the fix.
- No data files are added to the package. Fixtures stay small and their origin is described next to them.

## Commits and releases

Commit messages follow Conventional Commits (`feat:`, `fix:`, `test:`, `docs:`, `chore:`, `refactor:`), one logical change per commit. Every user-visible change gets a line in `CHANGELOG.md`. Versions follow semantic versioning, and releases are published to PyPI by the maintainer through the release workflow.

## Licence

The code is under the MIT licence, and contributions are accepted under the same licence.
