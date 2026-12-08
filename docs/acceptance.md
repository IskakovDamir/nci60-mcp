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

## Result

Pending the reference files.
