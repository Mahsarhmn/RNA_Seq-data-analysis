# Bayesian network analysis of RNA-Seq modules in breast cancer (TCGA-BRCA, GATA3 status)

Code and outputs for: *Bayesian Network Analysis of RNA-Seq Modules in Breast Cancer*.

## What this repository contains
Hill-climbing Bayesian networks (bnlearn) learned on ~200 differentially expressed genes for three contrasts:
Mutant vs. Non-mutant, Normal vs. Mutant, Normal vs. Non-mutant (GATA3 status, TCGA-BRCA).
Networks, bootstrap edge strengths, topology, hubs, figures and tables.

## Data
- Expression: TCGA-BRCA RPKM, GDAC Firehose 
- GATA3 mutation calls
- Samples analysed: 673 (100 normal, 93 GATA3-mutant tumours, 480 non-mutant tumours); barcodes and group labels in `meta.csv`.
- DEG lists per contrast (`M_NM`, `N_M`, `N_NM`; 480, 4,522, 4,066 genes)

## Method summary
1. Gene selection: genes from each DEG list with variance of untransformed RPKM (all 673 samples) at or above a contrast-specific quantile (0.57, 0.955, 0.95) -> 206, 204, 204 genes (`*_hvar.RData`).
2. Network learning: `bnlearn::hc(score = "bic-g")`, default settings, Gaussian model on untransformed RPKM, all 673 samples. The three networks differ in gene sets, not in samples.
3. Edge confidence: `boot.strength(..., R = 100)`. Strength = proportion of bootstrap networks containing the edge (either direction); direction = proportion oriented as reported. Bootstrap values annotate the single learned network; no edges are removed. Figures show edges with strength >= 0.8.
4. Hubs: ten genes with the highest total degree (in + out), ties broken alphabetically. Weighted degree = sum of strengths of incident edges.
5. Table 7 "edge score" = product of the two endpoints' weighted degrees, for edges with strength = 1.

## Files
| File | Purpose |
|---|---|
| `Rna_seq_analysis.Rmd` | Original analysis (network learning, tables, original figures) |
| `figures.zip` | Final figures (Figs 1–7)|
| `meta.csv` | Sample barcodes, sample type, group |
| `dag1_*.RData`, `boot_*.RData` | Learned networks and bootstrap strengths |
| `*_hvar.RData` | Expression matrices of the selected genes |
| `M_NM`, `N_M`, `N_NM` | DEG lists |
| `results.zip/` | Outputs (edge lists, degree tables, topology, `sessionInfo.txt`) |
| `final Version of Figures Code.R` | Final figures (PNG 600 dpi and PDF) and manuscript tables (CSV) |

## How to reproduce
1. Place the files above in one folder and set it as the working directory; add the RPKM file as `RPKM` (see Data).
2. Run `Rna_seq_analysis.Rmd`, then `final version of figures code.R`. Figures and tables appear in `final`.
3. Expected checks: 1,411 / 1,860 / 1,853 edges; 24 genes shared by all networks; Fig. 7 regions 9/3/4 (specific), 1 (Mutant vs. Non-mutant ∩ Normal vs. Mutant), 6 (Normal vs. Mutant ∩ Normal vs. Non-mutant), 0.
4. Random seeds: Hill-climbing is deterministic.  The bootstrap (R = 100 hill-climbing runs per network) is computationally expensive and was run once; its results are stored in boot_*.RData, which are deposited and loaded, not recomputed, by all downstream code. All tables and figures in the paper are generated from these stored objects. The random seed was not recorded; rerunning the bootstrap will therefore give slightly different edge strengths, but not a different workflow.

## Software
R [4.2.x], bnlearn [x.y], igraph [x.y], tidyverse [x.y], limma [x.y], ggplot2 [x.y]. Full `sessionInfo()` in `revision_out/sessionInfo.txt`.



