# Release check, 0.1.0

0.1.0 is the first release to PyPI. This check confirms that the published package is the one built from the release commit, that it installs from PyPI and that it gives the values the README records for topotecan and for the cell line SF-268.

- The GitHub release `v0.1.0` targets `64162c8` on `main`, on which lint, the offline tests and the build check passed. The release workflow uploaded the wheel to PyPI at 2026-12-22T08:15:02Z and the sdist at 08:15:03Z through trusted publishing, and the registry workflow published 0.1.0 to the official MCP registry at 08:15:40Z, where it is the latest version.
- With an empty uv cache, `uvx --from nci60-mcp==0.1.0 nci60-mcp --version` installed 38 packages from PyPI and printed `0.1.0` in 22 seconds on 2026-12-22. A second run with the same cache printed it in 0.9 seconds.
- `NCI60_MCP_AUTO_DOWNLOAD=0 uvx --from nci60-mcp==0.1.0 nci60-mcp`, with `NCI60_MCP_CACHE_DIR` set to a cache that already held CellMiner 2.16 (files dated 10-28-2026), started the server from PyPI over stdio, and a short JSON-RPC client sent it `initialize`, `tools/list` and four tool calls. The server reported version 0.1.0 in its initialize answer and listed eight tools: `search_compounds`, `get_drug_activity`, `get_almanac_combination`, `get_molecular_profile`, `correlate_drug_gene`, `top_correlates`, `list_cell_lines` and `dataset_status`.
- `dataset_status` answered ready for all eight data sets, each with CellMiner version 2.16 and file date 10-28-2026.
- `search_compounds(query="topotecan")` put NSC 609699 first (topotecan hydrochloride, 19 of 20 experiments pass quality control).
- `top_correlates(nsc="609699", limit=5)` tested 26,178 genes and returned SLFN11 (r = 0.7762, n = 60, q = 8.36e-9), STRADA (0.5134), TMEM51-AS1 (-0.5098), BAIAP2L1 (-0.5077) and TGFBR3 (-0.4866), the five rows the README records.
- `get_drug_activity(nsc=609699, cell_line="SF-268")` gave z = 0.96 for CNS:SF-268, the value in the README's tool table.
- Each of the four answers carried the `source` block with the `terms` text that names NCI's copyright and reuse policy and the two citations.
- Before the release, the 89 offline tests passed (6 live tests skipped) and `ruff check` and `ruff format --check` were clean.

A script sent the calls through a stdio MCP client, and the values above are the server's answers as the script saved them. The four calls repeat examples from the README; the README's other examples were not called in this check.
