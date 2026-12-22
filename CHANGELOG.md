# Changelog

All notable changes to this project are listed here. Versions follow [semantic versioning](https://semver.org/).

## 0.1.2 (2026-12-22)

This version changes no code: every tool answers as in 0.1.1. The README was shortened, and the page of the package on PyPI shows the new README.

## 0.1.1 (2026-12-22)

This version changes no code: every tool answers as in 0.1.0, and the files already in the cache are used as they are. The README and the records of the reviews in this changelog and in `docs/` were reworded, and the page of the package on PyPI shows the new README.

## 0.1.0 (2026-12-22)

The first release. The package ships no CellMiner data: it downloads CellMiner's files on the user's machine and never redistributes them. CellMiner's home page names NCI's copyright and reuse policy as the licence of its data set and the two papers to cite for the tool, and the README describes both, together with the facility's disclaimer; the `terms` text in every answer says the same.

- Downloads CellMiner's processed NCI-60 data files (version 2.16 at the time of writing) to the user's cache and parses eight data sets: compound activity, transcript microarrays, RNA-seq, exome variants, copy number, methylation, SWATH protein and NCI-ALMANAC combinations.
- Tools: `search_compounds`, `get_drug_activity`, `get_molecular_profile`, `correlate_drug_gene`, `top_correlates`, `get_almanac_combination`, `list_cell_lines` and `dataset_status`.
- Correlations with transcript, RNA-seq and exome variant data match CellMiner's own Pattern comparison for every gene compared against three compounds within 0.005, the tolerance fixed for the transcript test before its first comparison (for RNA-seq 23,544 of the 23,808 genes in the file are compared). For methylation 94 % of genes are within it. For copy number and SWATH protein data the results can differ where a value is missing, because CellMiner's web tool counts a missing value as 0 and this server leaves the cell line out; the answers for these two data sets say so. `docs/acceptance.md` holds the table for all six data sets.

Changes after an audit on 2026-12-09 by an AI model run as a separate reviewer:

- `get_almanac_combination` returns one record for each row of CellMiner's file that holds the pair, in file order, under `records`. CellMiner lists 113 pairs twice, once for each order of the two compounds, with different scores, and the tool used to return only the first row.
- The exome value is described as CellMiner's summed variant percentage for the gene, with a link to CellMiner's page on Genetic variant summation. It was described as a probability before.
- `search_compounds` matches every part of a mechanism code such as `PK:EGFR,ERBB2`, puts the compound with more experiments after quality control first within a group of equally good matches, and explains an empty result.
- A download lock left by a session that ended is taken over by the next download, and its partial files are removed. While another process is downloading, the tools and `nci60-mcp download` say so, and the command line prints a message instead of a traceback.
- The rows of a gene that CellMiner lists more than once carry `table_row`, and the answer has a note. Rows without a gene name are left out of `top_correlates` rankings, and the answer gives their number as `unnamed_rows_left_out`.
- An unknown value for `dataset`, `method`, `direction` or `clinical_status` gets an error that lists the valid values. A tool call with an unknown or a missing argument gets an error that lists the tool's arguments. An unknown `clinical_status` used to return no compounds, and a misspelt argument name used to be dropped.
- NSC numbers can be given as integers.
- `get_drug_activity` and `get_molecular_profile` take an optional `cell_line`, with or without the tissue prefix and punctuation, and refuse a line outside the 60 with a pointer to `list_cell_lines`.
- Correlations pair the two tables by cell line name and stop with an error when the tables hold different lines.
- Exome answers give `variant_lines`, the number of cell lines used that carry a variant, and `top_correlates` on exome data tests a gene only when at least `min_variant_lines` lines carry one (3 by default).
- `dataset_status` carries the `source` block.
- The tools carry MCP annotations: all are read-only, and all except `dataset_status` are open-world because they can start a download from CellMiner.
- The server reports its version in the MCP initialize answer, and it starts faster because scipy is imported when it is first needed.
- `nci60-mcp -h` shows the help text. The short form `-h` for `--host` is gone.
- The key `values_mean` of `get_molecular_profile` is now `value_description`.
- The package version is 0.1.0 in `pyproject.toml`, `nci60-mcp --version` and `server.json`.

Changes after a second audit on 2026-12-09 by an AI model run as a separate reviewer:

- A download holds an operating-system lock on `download.lock` (flock, or msvcrt.locking on Windows) for its whole length, and the system releases it when the process ends. The lock used to be a file with a process id and a 15-minute idle rule, which let two processes take over a stale lock at once, let a second download push out a live one whose file was old, and kept downloads out for 15 minutes when the file was empty or named an unrelated live process. This change was made on 2026-12-10.
- Two tool calls served at the same time in one session report the state of the download correctly. One call at a time decides whether to start a download, and the second is told "Still downloading CellMiner data" with the progress; it used to read "Another process is downloading CellMiner data" with this server's own process id. A download that this server's process holds is described as this server's own. A call that arrives while the thread of a failed download is ending starts a new attempt, where it used to report the failed download as still running.
- `top_correlates` says why an exome ranking is empty. When the gene carries a variant in fewer cell lines than `min_variant_lines`, every compound is skipped, and the answer now gives `gene_variant_lines` and a note that names the count, the minimum and the lower value to call again with. A gene that carries no variant in any cell line gets a note that no compound can be ranked against it, without that advice. The ranking used to come back empty with nothing in it about the gene.
- The `cell_line` argument also takes 54 other names of the 60 lines, such as "786-O" with the letter O for CellMiner's `RE:786-0`, "H460" for `LC:NCI-H460`, "MDA-MB-231/ATCC" and "BR:MDA-N". The names come from the synonym lists of Cellosaurus release 57.0, from DTP's list of the screen's cell lines and from CellMiner's cell line metadata, and the README says which kinds of names are left out. These names used to be refused.
- The README, this changelog and `docs/acceptance.md` say that correlations match CellMiner's Pattern comparison for every gene compared, and give the counts: RNA-seq compares 23,544 of the 23,808 genes in the file, because 264 of its gene names are absent from the tool's output, and copy number leaves out 603 such names. For copy number and SWATH protein data they say that the two can differ where a value is missing, since 59.6 % of the copy number comparisons with a missing value are still within 0.005 with the server's own activity values (60.9 % with CellMiner's input pattern). Both statements used to go further than the acceptance table.
- `list_cell_lines` and `dataset_status`, the two tools without arguments, ignore any argument they are sent, because some clients send a placeholder argument to a tool that takes none. A [report on Cursor 1.1.6](https://forum.cursor.com/t/mcp-tools-parameter-schema-not-displaying-correctly-shows-generic-random-string-instead-of-actual-schema/109840) of 2025-06-26 quotes the placeholder Cursor uses, a required argument `random_string` described as a dummy parameter for no-parameter tools. Such a call used to get an error. The other tools still refuse an argument name they do not have.

Interface choices made on 2026-12-21, before the first release:

- `get_molecular_profile` no longer takes `all_peptides`. All 3,171 rows of the SWATH file of CellMiner 2.16 are marked as selected, so the option changed nothing. An argument can be added in a later version without breaking a client, and removing one after a release would break the clients that send it. The tools still use the selected row of each protein.
- `top_correlates` keeps 3 as the default of `min_variant_lines` for exome rankings. 6,885 of the 9,307 exome genes of CellMiner 2.16 carry a variant in one or two cell lines, and p-values from the t distribution are unreliable for a correlation that rests on so few lines. An empty ranking says how to call again with a lower minimum.
- `get_almanac_combination` keeps returning a list under `records`. CellMiner 2.16 lists 113 of its 5,242 pairs twice, once for each order of the two compounds and with different scores, and a single record would hide one of the two rows.
- `nci60-mcp -h` keeps showing the help text, which is what `-h` means for most command line tools. The host for streamable HTTP is set with `--host`.
