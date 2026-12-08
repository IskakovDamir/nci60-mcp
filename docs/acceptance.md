# Acceptance test: correlations against CellMiner's own computation

This file was written on 2026-12-08, before the reference values were obtained. The criteria below are fixed and are not changed after the reference values arrive; any deviation found later is reported here as a deviation.

## What is compared

The server computes Pearson correlations between compound activity and gene transcript levels across the NCI-60 panel from CellMiner's downloadable files. The reference is CellMiner's own Pattern comparison tool (NCI-60 Analysis Tools, https://discover.nci.nih.gov/cellminer/), which compares an input pattern with every gene transcript and every compound in the CellMiner database and returns correlations and p-values. Both sides use CellMiner database version 2.16: the download files used by the server state "CellMiner Database Version: 2.16" and the date 10-28-2026.

Three compounds are compared, each with every gene transcript in CellMiner's output:

| NSC | Compound | Why |
|---|---|---|
| 609699 | Topotecan hydrochloride | The SLFN11 example (Zoppoli et al. 2012) |
| 125973 | Paclitaxel | A compound with a different mechanism (tubulin) |
| 119875 | Cisplatin | A DNA-damaging compound outside the topoisomerase class |

Temozolomide (NSC 362856) was considered and dropped because it is not among the compounds that pass CellMiner's quality control in the z-score file.

## How the reference is obtained

Damir runs the tool, because CellMiner sends results by e-mail:

1. Open https://discover.nci.nih.gov/cellminer/ (NCI-60 Analysis Tools).
2. Step 1: select "Pattern comparison" and the input type "Drug NSC#".
3. Step 2: input list `609699`, `125973`, `119875`.
4. Step 3: enter an e-mail address and submit.
5. Save the Excel files from the reply, unchanged, to `~/Desktop/health-agent-tools/nci60-acceptance/` (outside every repository, since the terms for CellMiner outputs are not confirmed), and note the date they arrived.

## Criteria (fixed 2026-12-08)

1. Primary: for SLFN11 and topotecan (NSC 609699), the absolute difference between the server's Pearson r and CellMiner's is at most 0.005.
2. Secondary: for each of the three compounds, the absolute difference in r is at most 0.005 for at least 99 % of the genes in CellMiner's output that the server also has. Every gene outside the tolerance is listed in this file with the reason, if one is found.
3. P-values are compared and reported but are not a pass or fail criterion.

The tolerance comes from a simulation: the download files round compound z-scores to two decimals and transcript z-scores to three, and adding uniform rounding noise of that size to the SLFN11 and topotecan vectors moved r by at most 0.0011 in 20,000 draws (median 0.0002, 99.9th percentile 0.0009, random seed 20261208). A limit of 0.005 leaves room for that rounding and nothing larger.

## Server value recorded before the comparison

Computed on 2026-12-08 from `DTP_NCI60_ZSCORE.xlsx` and `RNA__5_Platform_Gene_Transcript_Average_z_scores.xls` (both CellMiner 2.16, 10-28-2026): SLFN11 and topotecan, Pearson r = 0.7762, n = 60 cell lines.

## Historical context

Zoppoli et al., PNAS 2012 (PMC3443151), Table 2, reported r = 0.714 (P = 2.2e-10) between SLFN11 expression and topotecan activity on the CellMiner data of 2012. The current files give 0.776 because the compound data have grown since then: topotecan now rests on 19 experiments that pass CellMiner's quality control. The 2012 value is therefore context for the current one and is not the acceptance criterion.

## Result (2026-12-08)

The reference was obtained on 2026-12-08: at Damir's request the Pattern comparison form was filled in and submitted from the Claude desktop app's browser with his e-mail address (CellMiner reference 860121730). CellMiner's reply arrived at 07:01:59 UTC with a link to `PatternComparison.zip` (12,224,521 bytes, SHA-256 `4be5220740496992f25217736fd05f69a35abff4b3e82386b9b80f8662199d00`), which holds one workbook per compound. The files are kept unchanged outside the repository. The comparison was run with `scripts/compare_pattern_comparison.py` against the gene transcript (microarray) block of each workbook's "All" sheet, which lists Pearson r to three decimals and p-values to six.

All three criteria are met.

1. Primary: for SLFN11 and topotecan, CellMiner gives r = 0.776 and the server 0.7762 (n = 60). The difference is 0.0002, within 0.005.
2. Secondary: for each compound, every one of the 26,178 genes that both sides have is within 0.005.

| NSC | Compound | Genes compared | Within 0.005 | Largest difference | Median difference |
|---|---|---|---|---|---|
| 609699 | Topotecan | 26,178 | 26,178 (100 %) | 0.0018 | 0.00036 |
| 125973 | Paclitaxel | 26,178 | 26,178 (100 %) | 0.0022 | 0.00039 |
| 119875 | Cisplatin | 26,178 | 26,178 (100 %) | 0.0020 | 0.00036 |

3. P-values (not a criterion): CellMiner prints p = 0.000000 for SLFN11 and topotecan, which is its six-decimal rounding of the server's 3.19e-13.

## Deviation from the protocol

The protocol assumed that the reference would use CellMiner database version 2.16, like the download files. It does not: every workbook from the Pattern comparison tool states "CellMiner Database Version: 2.14.1", with dates from 08-16-2025 to 09-02-2025, while the server's files state 2.16 and 10-28-2026. CellMiner's analysis tools therefore run on an older release than its downloads. For these three compounds the difference does not matter: the input pattern that CellMiner used (its "Input pattern" sheet) differs from the server's activity z-scores by at most 0.005 in any cell line, which is the rounding of two-decimal values, and correlates with them at r = 1.0000. The criteria were applied as written.

## Check added after the reference arrived

Because of the version difference, one more comparison was made that was not in the protocol: CellMiner's own input pattern correlated with the server's transcript data, which separates the calculation from any change in the compound data. For all three compounds every gene is within 0.005, with a largest difference of 0.0007 and a median of 0.00025, which is the size of the three-decimal rounding in CellMiner's output.
