# Differential miRNA Expression Analysis in Glioblastoma
R-based analysis of public GEO microarray data (GSE90603, Affymetrix miRNA array) to identify differentially expressed miRNAs in glioblastoma, explore validated miRNA targets, and perform functional enrichment analysis. 16 tumor and 7 healthy brain tissues are compared; the two astrocyte cultures are excluded.

## Workflow

1. Data download and quality control (boxplots, dendrogram, PCA)
2. Differential expression with limma (FDR < 0.05, |log2FC| > 1)
3. Volcano plot, MA plot and heatmap
4. Validated target genes (miRTarBase via multiMiR)
5. GO and KEGG enrichment
6. Optional Kaplan-Meier analysis on an independent cohort

## Usage

Install the packages listed at the top of the script, then run from the repository root:

```
Rscript GBM_miRNA_analysis.R
```

Figures are written to `Figures/` and tables to `Saves/`. Check `Saves/SampleSheet.csv` to confirm the sample grouping. Before interpreting the results, check the printed data processing description and set `NORMALIZE` accordingly.

## Limitations

- Single, small discovery cohort. Findings need independent validation.
- Enrichment of validated miRNA targets is affected by study bias toward well-researched genes and pathways.
- Some healthy tissues come from GBM patients. Pairing with tumors is not modeled.
