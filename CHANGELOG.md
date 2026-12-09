# Changelog

All notable changes to this project are listed here. Versions follow [semantic versioning](https://semver.org/).

## 0.1.0 (unreleased)

Version 0.1.0 has not been published. The first release waits for the CellMiner team's answer on the terms for its data files.

- Downloads CellMiner's processed NCI-60 data files (version 2.16 at the time of writing) to the user's cache and parses eight data sets: compound activity, transcript microarrays, RNA-seq, exome variants, copy number, methylation, SWATH protein and NCI-ALMANAC combinations.
- Tools: `search_compounds`, `get_drug_activity`, `get_molecular_profile`, `correlate_drug_gene`, `top_correlates`, `get_almanac_combination`, `list_cell_lines` and `dataset_status`.
- Correlations with transcript, RNA-seq and exome variant data match CellMiner's own Pattern comparison for every gene against three compounds within the tolerance of 0.005 fixed in advance. For methylation 94 % of genes are within it. For copy number and SWATH protein data the results differ wherever a value is missing, because CellMiner's web tool counts a missing value as 0 and this server leaves the cell line out; the answers for these two data sets say so. `docs/acceptance.md` holds the table for all six data sets.
