# Changelog

All notable changes to this project are listed here. Versions follow [semantic versioning](https://semver.org/).

## Unreleased

The first release waits for the CellMiner team's answer on the terms for its data files.

- Downloads CellMiner's processed NCI-60 data files (version 2.16 at the time of writing) to the user's cache and parses eight data sets: compound activity, transcript microarrays, RNA-seq, exome variants, copy number, methylation, SWATH protein and NCI-ALMANAC combinations.
- Tools: `search_compounds`, `get_drug_activity`, `get_molecular_profile`, `correlate_drug_gene`, `top_correlates`, `get_almanac_combination`, `list_cell_lines` and `dataset_status`.
- Correlations match CellMiner's own Pattern comparison for every gene against three compounds within the tolerance fixed in advance (`docs/acceptance.md`).
