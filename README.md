# nci60-mcp

<!-- mcp-name: io.github.IskakovDamir/nci60-mcp -->

This is an independent open-source project. It has no affiliation with the US National Cancer Institute, and the US National Cancer Institute does not endorse it.

An MCP server that gives AI agents the NCI-60 cancer cell line panel as published by NCI's CellMiner database: compound activity across the 60 cell lines, molecular profiles of genes (transcript expression, RNA-seq, exome variants, copy number, methylation and SWATH protein), correlations between compound activity and those profiles, and NCI-ALMANAC drug combination scores.

The server downloads CellMiner's processed data files on your machine the first time a tool needs them, parses them once into a local cache and answers from there. Nothing from CellMiner ships with the package. Every answer that is not an error message carries a `source` block with the CellMiner version, file date and download time of each data set used, the references CellMiner asks users to cite, and a caveat on what panel correlations mean.

Status: the package is on [PyPI](https://pypi.org/project/nci60-mcp/) (first release 2026-12-22). The project is young; please report problems as GitHub issues. For transcript, RNA-seq and exome variant data its correlations match CellMiner's own Pattern comparison tool for every gene compared against three compounds, within 0.005, the tolerance fixed for the transcript test before its first comparison. A gene is compared when both sides list it once; for RNA-seq that is 23,544 of the 23,808 genes in CellMiner's file, because 264 gene names of the file are absent from the tool's output. For methylation 94 % of genes are within that tolerance. For copy number and SWATH protein data the two can differ where a value is missing, because CellMiner's web tool counts a missing value as 0 and this server leaves the cell line out. The full table is in [docs/acceptance.md](docs/acceptance.md).

## Why this server

PharmacoDB, which ToolUniverse already covers, includes NCI-60 drug response but serves no NCI-60 molecular values and no NCI-60 drug-gene associations, and its NCI-60 compound list appears to stop in 2021. CellMiner holds the molecular data, the mechanism-of-action annotations, the NCI-ALMANAC combinations and the compounds tested since then, but offers no API. This server makes that part available to agents.

## Install

With [uv](https://docs.astral.sh/uv/):

```bash
uvx nci60-mcp download --all
```

This downloads the eight data sets the server uses into your user cache folder and parses them. For CellMiner 2.16 the ZIP files take 56.5 MB and the parsed data 25.1 MB. The ZIP files stay in the cache, in its `raw` folder, so the cache takes about 82 MB in all; the server reads only the `parsed` folder once a data set is parsed. CellMiner's server is slow: on 2026-12-08 the full download took 8.5 minutes, about 110 KB/s. If you skip this step, a tool that needs a missing data set starts downloading it in the background and asks the agent to try again shortly; set `NCI60_MCP_AUTO_DOWNLOAD=0` to turn that off.

With pip, in a virtual environment with Python 3.11 or newer:

```bash
pip install nci60-mcp
nci60-mcp download --all
nci60-mcp
```

`nci60-mcp` alone runs the server over stdio, and `nci60-mcp --transport streamable-http --port 8000` serves it over HTTP on 127.0.0.1. `nci60-mcp status` lists the data sets on your machine with their CellMiner version, `nci60-mcp download drug_activity transcript` fetches only the ones you name, and `nci60-mcp -h` lists every option. Only one download writes into a cache at a time: it holds an operating-system lock on the file `download.lock` in the cache folder, and the system releases that lock when the process ends. A session that ends while it is downloading therefore never blocks the next download, which removes the partial file and starts that data set again.

## Connect it to a client

Claude Desktop: add this to `claude_desktop_config.json` (Settings, Developer, Edit Config) and restart the app.

```json
{
  "mcpServers": {
    "nci60": {
      "command": "uvx",
      "args": ["nci60-mcp"]
    }
  }
}
```

Claude Code:

```bash
claude mcp add nci60 -- uvx nci60-mcp
```

Cursor: put the same `mcpServers` block as for Claude Desktop into `.cursor/mcp.json` in your project, or into `~/.cursor/mcp.json` for all projects.

## A first question

The first `uvx` run installs the server and its dependencies. From PyPI that took 22 seconds with an empty uv cache on 2026-12-22 (38 packages), and a second run with the same cache answered `--version` in 0.9 seconds. Before the first release, when `uvx` built the package from GitHub, the first run took 58 seconds on 2026-12-21 and later runs started in 3.5 to 4.5 seconds. The question below needs two of the eight data sets, and this command installs the server and downloads them before you ask:

```bash
uvx nci60-mcp download drug_activity transcript
```

On 2026-12-21 the download and parsing of the two ZIP files (9.0 MB and 14.9 MB) took 27 seconds in one run and 72 seconds in another a few minutes later, and the first run of this command from GitHub before the release, which also built the package, took 96 seconds in all. CellMiner's server is sometimes much slower (see Install). Without this step the first tool call starts downloading the data sets that tool needs in the background, and the server's answer asks the agent to call the tool again shortly, warning that this can take a few minutes.

Then ask your agent: "Across the NCI-60 cell lines, which genes' transcript expression correlates most strongly with the activity of topotecan?" An agent can answer it with `search_compounds(query="topotecan")`, which puts NSC 609699 first (topotecan hydrochloride, 19 of 20 experiments pass quality control), and `top_correlates(nsc="609699", limit=5)`, which ranks every gene of the default `transcript` data set by the absolute value of r. Both tools were called by a script through an MCP client on 2026-12-21, so the values below are the server's own answers, with no model in between. On CellMiner 2.16 (files dated 10-28-2026) `top_correlates` tested 26,178 genes and returned these five:

| Gene | r | n | q-value |
|---|---|---|---|
| SLFN11 | 0.7762 | 60 | 8.36e-9 |
| STRADA | 0.5134 | 60 | 0.227 |
| TMEM51-AS1 | -0.5098 | 60 | 0.227 |
| BAIAP2L1 | -0.5077 | 60 | 0.227 |
| TGFBR3 | -0.4866 | 60 | 0.357 |

The next four genes have q-values of 0.227 or 0.357. A positive r means that lines with more SLFN11 transcript tend to be more sensitive to topotecan. As the caveat in each answer's `source` block says, a correlation across these 60 cultured cancer cell lines is an association within the panel, often shaped by tissue of origin, and says nothing by itself about cause or about response in patients. The values come from the CellMiner files on your machine and can change after a CellMiner release changes either file; the server keeps the downloaded files until you run `nci60-mcp download --all --force`.

## Tools

The example results come from CellMiner 2.16 (files dated 10-28-2026), computed on 2026-12-09.

| Tool | What it returns | Example call |
|---|---|---|
| `search_compounds` | Compounds by NSC number, name or mechanism-of-action code, with clinical status and the number of experiments behind the z-scores. Within a group of equally good matches the compound with more experiments after quality control comes first | `search_compounds(query="topotecan")` puts NSC 609699 first (19 of 20 experiments pass quality control), and `search_compounds(query="EGFR")` finds 40 compounds |
| `get_drug_activity` | A compound's activity z-scores for every cell line, with tissue, and the most and least sensitive lines; with `cell_line`, the value for one line | `get_drug_activity(nsc=609699, cell_line="SF-268")` gives z = 0.96 for topotecan in CNS:SF-268 |
| `get_molecular_profile` | One gene's values across the panel from one molecular data set; with `cell_line`, the value for one line | `get_molecular_profile(gene="SLFN11", dataset="transcript")` |
| `correlate_drug_gene` | Pearson or Spearman correlation between a compound's activity and a gene's profile, with n and a p-value | `correlate_drug_gene(nsc="609699", gene="SLFN11")` gives r = 0.7762, n = 60 |
| `top_correlates` | The genes most correlated with a compound, or the compounds most correlated with a gene, with p-values and Benjamini-Hochberg q-values | `top_correlates(nsc="125973", direction="negative", limit=3)` puts ABCB1 first for paclitaxel (r = -0.659) |
| `get_almanac_combination` | NCI-ALMANAC ComboScores for a pair of compounds across the cell lines, one record for each row of CellMiner's file that holds the pair | `get_almanac_combination(nsc_a="740", nsc_b="752")` (methotrexate and thioguanine, one record) |
| `list_cell_lines` | The 60 cell lines with tissue of origin, histology, age, sex, p53 status, ploidy and doubling time, plus CellMiner's notes | `list_cell_lines()` |
| `dataset_status` | Which data sets are on this machine, their CellMiner version and file date, and any download in progress | `dataset_status()` |

The molecular data sets, with the number of genes each holds in CellMiner 2.16:

| `dataset` | Values | Genes |
|---|---|---|
| `transcript` (the default) | z-scores averaged over five microarray platforms | 26,178 |
| `rnaseq` | log2(FPKM + 1) | 23,808 |
| `exome_variants` | CellMiner's summed variant percentage for the gene over its protein-function-affecting variants, 0 to 100 | 9,307 |
| `copy_number` | log2 ratio to normal DNA | 23,222 |
| `methylation` | 450K beta values, gene average | 17,552 |
| `protein_swath` | SWATH log10 peak area | 3,162 |

### Arguments

- An NSC number can be an integer or text (`609699`, `"609699"`, `"NSC 609699"`).
- A cell line can be written with or without its tissue prefix and punctuation (`"SF-268"`, `"SF268"`, `"CNS:SF_268"`), and under the other names in use for the same line (`"786-O"` with the letter O for CellMiner's `RE:786-0`, `"H460"` for `LC:NCI-H460`, `"MDA-MB-231/ATCC"` as DTP's screen list writes it, `"MCF-7/ADR-RES"` for `OV:NCI/ADR-RES`, `"BR:MDA-N"` with the breast prefix). The breast prefix is accepted for these two lines because DTP's list puts MDA-N under breast and CellMiner's metadata says that MDA-MB-435 was apparently derived from a patient with breast cancer and that MDA-N was derived from MDA-MB-435; the same note says that the molecular profiles of MDA-MB-435 are characteristic of melanoma. The table of other names holds 54 entries taken from the synonym lists of Cellosaurus release 57.0 (2026-10-22, CC BY 4.0) for the lines of the NCI-60 panel and from DTP's own list of the screen's cell lines ([Internet Archive copy of 2024-12-17](https://web.archive.org/web/20241217075505/https://dtp.cancer.gov/discovery_development/nci-60/cell_list.htm), since the page's address now leads to a general page), and CellMiner's own cell line metadata; names of a derived or qualified stock, names under three characters and names that could mean more than one of the 60 are left out. A line outside the 60 gets an error that points to `list_cell_lines`; DTP's list also holds MDA-MB-468 and lines of earlier panels, which CellMiner's current files do not have.
- `dataset`, `method` (`pearson` or `spearman`), `direction` (`both`, `positive` or `negative`) and `clinical_status` (`FDA approved` or `Clinical trial`) are enumerations. A value outside the list gets an error that names the valid values, and so does a call with an argument name the tool does not have. The two tools without arguments, `list_cell_lines` and `dataset_status`, ignore any argument they are sent, because some clients send a placeholder argument to such a tool (Cursor has been reported to add one named `random_string`).
- A search that finds nothing says so and reminds you that CellMiner's name for a compound can differ from its common name (bortezomib, which the NCI Drug Dictionary lists as NSC 681239, appears in CellMiner as "Proscript boronic acid"), that a compound without an experiment that passed CellMiner's quality control is absent, and that a search by NSC number is exact.

### How the numbers are computed

- Compound activity is CellMiner's z-score of the GI50 expressed as -log10 molar, averaged over the experiments that pass CellMiner's quality control. A higher z-score means the cell line is more sensitive, so a positive correlation with a gene means lines with higher values of the gene tend to be more sensitive.
- Correlations use the cell lines where both values exist, and the answer gives that number as n. A cell line with a missing value is left out. CellMiner's web tool does the same for compound activity, transcript and methylation values and counts a missing copy number or SWATH value as 0, so its r differs from this server's for copy number genes with missing values and for all SWATH proteins (see Validation). The two tables are paired by cell line name.
- P-values are two-sided from the t distribution with n - 2 degrees of freedom, as `scipy.stats.pearsonr` computes them, and the test suite checks the server against scipy.
- `top_correlates` tests every gene (or compound) with at least `min_lines` paired lines (30 by default) and adjusts p-values with the Benjamini-Hochberg procedure over all features tested in that call. A ranking of genes tests thousands of them, so read the q-values.
- The exome value is CellMiner's summed variant percentage for the gene. CellMiner's page on [Genetic variant summation](https://discover.nci.nih.gov/cellminer/html/variant_summation.html) (read on 2026-12-09) says it is calculated from the percent presence of each variant in the cell line, and that several variants in one gene are combined as 1 - (1 - P1) x (1 - P2) ..., which keeps the value at or below 100. Cells marked "-" in CellMiner's file are read as 0; with that reading the server's correlations match CellMiner's Pattern comparison for every gene compared.
- In the exome data 6,885 of the 9,307 genes have a variant in one or two cell lines, and a correlation with such a gene rests on those one or two values. Exome answers therefore give `variant_lines`, the number of cell lines used that carry a variant, and `top_correlates` on exome data tests a gene only when at least `min_variant_lines` lines carry one (3 by default, which leaves 2,422 genes for a compound with values in all 60 lines). P-values are unreliable for genes with few variant lines.
- For SWATH protein data each row is a peptide precursor that CellMiner selected as best for a protein. In CellMiner 2.16 all 3,171 rows of the file are marked as selected. If a later file also holds rows that are not selected, the tools use the selected row of each protein.
- CellMiner lists a few genes more than once: UBE3A in methylation, 10 genes in copy number and 4 genes in SWATH (CDKN2A, HLA-A, SEPT1 and TMPO, with one row for each peptide). Every row is reported, with `table_row` (its position among the data rows of CellMiner's table) to tell the rows apart and a note in the answer. Rows without a gene name (168 in copy number, 7 in methylation, 4 in SWATH) are left out of rankings, and the answer gives their number.
- CellMiner's NCI-ALMANAC file lists 113 of its 5,242 pairs twice, once for each order of the two compounds, with different scores. `get_almanac_combination` returns both rows as separate records in file order.

## Evaluation

[health-mcp-eval](https://github.com/IskakovDamir/health-mcp-eval) measured how often a general-purpose agent answers factual questions about these data correctly. Claude Sonnet 5.5 in Claude Code answered 60 questions, drawn at random from five sources, three times each in three conditions: with no tools, with web search and page fetching but no code execution, and with this server together with who-europe-mcp and canada-vigilance-mcp (540 sessions on 2026-12-08 and 2026-12-09). The design and the rules for drawing the questions were committed before the draw, and every expected answer was computed by separate code that does not import the servers. Over all 60 questions the agent was correct in 169 of 180 runs with the servers, 44 of 180 with web access and 10 of 180 with no tools, and in no condition did its final ANSWER line give a value for one of the 7 questions whose data do not exist.

On the 15 NCI-60 questions (6 about a compound's activity in a cell line, 4 about the correlation of a compound with a gene, 3 about the genes most correlated with a compound, and 2 whose data CellMiner does not hold) the agent was correct in 44 of 45 runs with the servers, 3 of 45 with web access and 3 of 45 with no tools. The one run that was not correct ran in a session where this server failed to start because the laptop that ran the evaluation was falling asleep, and the agent answered UNKNOWN. A second run of that session with the machine awake gave the correct answer. The evaluation used nci60-mcp at commit `f9c2389`. The run records, the scores and the limits of the evaluation are in [RESULTS.md](https://github.com/IskakovDamir/health-mcp-eval/blob/main/RESULTS.md).

## Data source, terms and citation

CellMiner (https://discover.nci.nih.gov/cellminer/) is run by the Genomics and Pharmacology Facility of the Developmental Therapeutics Branch, Center for Cancer Research, National Cancer Institute. The server uses its processed data downloads (https://discover.nci.nih.gov/cellminer/loadDownload.do), CellMiner version 2.16 at the time of writing.

CellMiner's home page (https://discover.nci.nih.gov/cellminer/home.do) describes the data set in schema.org metadata whose licence is NCI's copyright and reuse policy (https://www.cancer.gov/policies/copyright-reuse). That policy says that, unless otherwise indicated, text within NCI products is free of copyright and may be reused without permission, and it asks that NCI be credited as the source; it covers text, graphics and publications and does not mention data files. The disclaimer of the facility's site (https://discover.nci.nih.gov/disclaimer.jsp) says that documents on the server may be protected by copyright and that permission to reproduce may be required. The three pages were read on 2026-12-22. This server therefore downloads the files on your machine, uses them there and never redistributes them, and the test suite runs on invented data in the same layout. Credit the National Cancer Institute and CellMiner as the source of the data.

CellMiner's home page names its primary literature references for citing the tool:

- Shankavaram UT, Varma S, Kane D, et al. CellMiner: a relational database and query tool for the NCI-60 cancer cell lines. BMC Genomics. 2009;10:277. doi:10.1186/1471-2164-10-277
- Reinhold WC, Sunshine M, Liu H, et al. CellMiner: a web-based suite of genomic and pharmacologic tools to explore transcript and drug patterns in the NCI-60 cell line set. Cancer Res. 2012;72(14):3499-3511. doi:10.1158/0008-5472.CAN-12-1370

The `source` block also links the platform paper that CellMiner's file names, for the five molecular data sets whose file names one (for example the NCI-60 exome paper for `exome_variants`). The methylation file names none.

## Caveats and limits

- NCI-60 lines are cancer cell lines grown in culture. A correlation across them is an association within this panel and says nothing by itself about cause or about response in patients. Tissue of origin shapes many correlations: for topotecan, for example, the two most sensitive lines are leukemia lines.
- ME:MDA-MB-435 and ME:MDA-N behave as melanoma lines although MDA-MB-435 was first described as breast cancer, and OV:NCI/ADR-RES derives from OVCAR-8; `list_cell_lines` repeats CellMiner's notes on these.
- Many compounds rest on a single experiment. `search_compounds` and the compound labels give the number of experiments that pass quality control.
- In the copy number data, neighbouring genes in the same segment share a value, so their correlations are identical.
- The server does not yet check CellMiner for newer files on its own; run `nci60-mcp download --all --force` after a CellMiner release.

## Validation

`correlate_drug_gene` gives r = 0.7762 (n = 60) for SLFN11 and topotecan from CellMiner 2.16. Zoppoli et al. (PNAS 2012) reported r = 0.714 on the CellMiner data of 2012; the compound data have grown since then (topotecan now rests on 19 experiments that pass quality control), so the 2012 value serves as context only. The acceptance test compares the server with CellMiner's own Pattern comparison tool, with a tolerance of 0.005 on r fixed before the comparison. On 2026-12-08 CellMiner gave r = 0.776 for SLFN11 and topotecan, and for topotecan, paclitaxel and cisplatin all 26,178 genes agreed within 0.005 (largest difference 0.0022). CellMiner's tool ran on its database 2.14.1 while the server used the 2.16 files; the compound patterns for these three compounds are the same in both.

The acceptance test covered transcript data. On 2026-12-09 the same comparison was run for the other five molecular data sets, with these results for the three compounds:

| Data set | Genes compared | Within 0.005 of CellMiner | Why the rest differ |
|---|---|---|---|
| `transcript` | 26,178 | 100 % | |
| `rnaseq` | 23,544 | 100 % | |
| `exome_variants` | 9,307 | 100 % | |
| `methylation` | 17,551 | 94.1 to 94.4 % | Genes whose beta values hardly vary across the panel; the size of the differences is what the three-decimal rounding of the download file produces |
| `copy_number` | 22,609 | 93.5 to 98.9 % | Genes with a missing value: CellMiner's web tool counts it as 0 and the server leaves the cell line out |
| `protein_swath` | 3,158 | 0.6 to 5.9 % | Every protein lacks a value for ME:MDA-N, which CellMiner's web tool counts as 0 and the server leaves out |

Recomputing with missing values set to 0 reproduces CellMiner for every copy number gene and every SWATH protein. The server keeps leaving the cell line out, and its answers for these two data sets say that CellMiner's web tool can give a different r. Details and the script that produces the table: [docs/acceptance.md](docs/acceptance.md).

## Development

```bash
git clone https://github.com/IskakovDamir/nci60-mcp
cd nci60-mcp
uv venv && uv pip install -e ".[test]"
uv run pytest                # offline tests on synthetic CellMiner-shaped files
uv run pytest --live         # also download from CellMiner and check the real files
uvx ruff check . && uvx ruff format --check .
```

Downloads and parsed data go to the user cache folder from `platformdirs` (on macOS `~/Library/Caches/nci60-mcp`); set `NCI60_MCP_CACHE_DIR` to use another folder.

## How AI was used

This project was built with Claude Code, an AI coding agent made by Anthropic. Claude Code wrote most of the code and of the documentation. Damir Iskakov set the question, chose the sources, made the main design decisions and is responsible for the content. Separate Claude agents that had not seen the reasoning behind the work reviewed it, and the changelog records what they found. No human expert has reviewed this work yet.

## Licence

MIT, see `LICENSE`. The data come from the National Cancer Institute and are subject to the terms described in the section on the data source above.
