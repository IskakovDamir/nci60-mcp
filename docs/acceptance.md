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

## All data set blocks (added 2026-12-09)

The acceptance test above covers the gene transcript block of CellMiner's output. An audit on 2026-12-09 by an AI model (Claude) run as a separate reviewer compared every other block of the same three workbooks, and `scripts/compare_pattern_comparison.py` now does the same for the six molecular data sets the server has and for the compound activity block. The criteria fixed on 2026-12-08 name transcript data only, so this section reports what was found and attaches no pass or fail to the other data sets. The tolerance is the same 0.005.

A gene is compared when it has exactly one row on each side. That leaves out the genes that CellMiner lists more than once (UBE3A in methylation, 10 genes in copy number, 4 in SWATH) and the names found on one side only, which reflect the two database versions: 8 gene names in transcript, 264 in RNA-seq and 746 in copy number appear in CellMiner's 2.14.1 output and are absent from the 2.16 files, and 264 gene names in RNA-seq and 603 in copy number appear in the 2.16 files and are absent from the 2.14.1 output. RNA-seq therefore compares 23,544 of the 23,808 genes in the 2.16 file, and copy number 22,609 of its 23,222 gene names. These counts were added on 2026-12-21 and come from the same files.

The columns are:

- "Within 0.005, server": the server's own activity values and its own rule, which leaves a cell line out of a correlation when either value is missing. This is what a user of the server gets.
- "Within 0.005, same input": CellMiner's own input pattern with the server's rule, which removes the effect of the compound data having changed between database 2.14.1 and the 2.16 files.
- "Within 0.005, same input and missing as 0": CellMiner's input pattern with every missing value of the molecular data set counted as 0. The server never computes r this way; the column is there to test one explanation of the differences.

Output of `python scripts/compare_pattern_comparison.py <folder>` on 2026-12-09, server files from CellMiner 2.16 (10-28-2026):

| Data set | NSC | Compared | Within 0.005, server | Largest difference | Within 0.005, same input | Within 0.005, same input and missing as 0 | Largest difference, missing as 0 |
|---|---|---|---|---|---|---|---|
| transcript | 119875 | 26,178 | 100 % | 0.0020 | 100 % | 100 % | 0.0037 |
| transcript | 125973 | 26,178 | 100 % | 0.0022 | 100 % | 99.99 % | 0.0051 |
| transcript | 609699 | 26,178 | 100 % | 0.0018 | 100 % | 100 % | 0.0044 |
| rnaseq | 119875 | 23,544 | 100 % | 0.0026 | 100 % | 100 % | 0.0025 |
| rnaseq | 125973 | 23,544 | 100 % | 0.0037 | 100 % | 100 % | 0.0043 |
| rnaseq | 609699 | 23,544 | 100 % | 0.0024 | 100 % | 100 % | 0.0022 |
| exome_variants | 119875 | 9,307 | 100 % | 0.0016 | 100 % | 100 % | 0.0006 |
| exome_variants | 125973 | 9,307 | 100 % | 0.0017 | 100 % | 100 % | 0.0006 |
| exome_variants | 609699 | 9,307 | 100 % | 0.0015 | 100 % | 100 % | 0.0006 |
| methylation | 119875 | 17,551 | 94.1 % | 0.0244 | 94.2 % | 93.6 % | 0.3186 |
| methylation | 125973 | 17,551 | 94.4 % | 0.0197 | 94.5 % | 93.8 % | 0.4620 |
| methylation | 609699 | 17,551 | 94.3 % | 0.0255 | 94.5 % | 93.8 % | 0.3165 |
| copy_number | 119875 | 22,609 | 93.5 % | 0.1441 | 93.5 % | 100 % | 0.0013 |
| copy_number | 125973 | 22,609 | 98.9 % | 0.0790 | 99.0 % | 100 % | 0.0012 |
| copy_number | 609699 | 22,609 | 95.0 % | 0.0785 | 95.4 % | 100 % | 0.0012 |
| protein_swath | 119875 | 3,158 | 4.6 % | 0.4486 | 4.7 % | 100 % | 0.0007 |
| protein_swath | 125973 | 3,158 | 0.6 % | 0.5374 | 0.6 % | 100 % | 0.0006 |
| protein_swath | 609699 | 3,158 | 5.9 % | 0.3530 | 5.6 % | 100 % | 0.0006 |
| drug_activity | 119875 | 25,374 | 100 % | 0.0026 | 100 % | 67.1 % | 0.1443 |
| drug_activity | 125973 | 25,374 | 100 % | 0.0027 | 100 % | 57.2 % | 0.2876 |
| drug_activity | 609699 | 25,374 | 100 % | 0.0026 | 100 % | 67.1 % | 0.1788 |

Among the comparisons in which the gene (or, in the last row, the other compound) has a missing value in at least one cell line, pooled over the three compounds and computed with CellMiner's input pattern:

| Data set | With a missing value | Within 0.005, line left out | Within 0.005, missing as 0 |
|---|---|---|---|
| transcript | 24,033 | 100 % | 99.99 % |
| rnaseq | 0 | none | none |
| exome_variants | 0 | none | none |
| methylation | 390 | 99.2 % | 10.3 % |
| copy_number | 7,011 | 60.9 % | 100 % |
| protein_swath | 9,474 | 3.6 % | 100 % |
| drug_activity | 68,400 | 100 % | 59.7 % |

What the tables show:

1. Transcript, RNA-seq and exome variants: every gene compared is within 0.005 for all three compounds. The RNA-seq and exome files have no missing values. For transcript data 8,011 genes lack a value in one cell line, and leaving that line out reproduces CellMiner to within 0.0007, the size of the rounding in its output.
2. Methylation: 94.1 to 94.4 % of genes are within 0.005 (94.2 to 94.5 % with CellMiner's input pattern), and the largest difference is 0.0258. The differences sit in genes whose beta values hardly vary across the panel. Every gene outside the tolerance has a standard deviation of beta below 0.023, and all 11,076 genes with a standard deviation of at least 0.03 are within it. The download file gives beta values to three decimals, and a simulation that adds rounding noise of that size (uniform, plus or minus 0.0005, seed 20261209) to the file's values and rounds r to three decimals leaves 94.3 to 94.5 % of genes within 0.005 of the unperturbed r. The differences therefore have the size that three-decimal rounding of the file produces. Counting missing values as 0 does not explain them: of the 130 genes with a missing value, 129 are within 0.005 when the line is left out, and 11 to 15 when the value is counted as 0.
3. Copy number: 93.5 to 98.9 % of genes are within 0.005. Every gene without a missing value is within it. Of the 2,337 genes with a missing value, 37 to 90 % are within it when the cell line is left out, and all of them are within it (largest difference 0.0011) when the missing value is counted as 0, both computed with CellMiner's input pattern. CellMiner's web tool therefore behaves as if a missing copy number value were 0, which is the value of a cell line with two copies.
4. SWATH protein: 0.6 to 5.9 % of proteins are within 0.005. Every row of the SWATH file lacks a value for ME:MDA-N, so every protein is affected. With that value counted as 0, all 3,158 proteins are within 0.005 (largest difference 0.0007). SWATH values are log10 peak areas with a median of 5.0, and 99 % of them are above 3.0, so a value of 0 for one cell line moves r by up to 0.54.
5. Compound activity: the server has no tool that correlates two compounds, and this block is compared because it shows how CellMiner treats a missing activity value. For all 25,374 compounds in CellMiner's output r is within 0.005 under the server's rule, including the 22,800 compounds with a missing value in at least one cell line. Counting a missing activity value as 0 reproduces 57 to 67 % of the 25,374. CellMiner's tool therefore agrees with leaving the line out when a compound's activity is missing.

The server keeps its rule for every data set: a cell line with a missing value is left out, and n in the answer gives the number of lines used. A missing value carries no measurement, and counting it as 0 would give ME:MDA-N a SWATH value far below the measured range. As a result the server's r can differ from CellMiner's web tool for copy number genes with missing values (2,834 of those 7,011 comparisons, 40.4 %, are outside 0.005 with the server's own activity values, and 39.1 % with CellMiner's input pattern as in the pooled table above) and is outside 0.005 for 94 to 99 % of SWATH proteins. The answers of `correlate_drug_gene` and `top_correlates` say so for these two data sets.

The earlier statement that the server's correlations match CellMiner's Pattern comparison holds for transcript data, as tested, and also for RNA-seq and exome variants. It does not extend to methylation, copy number and SWATH protein data, for the reasons given above.
