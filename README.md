# Breast cancer RNA-seq: differential expression with DESeq2

Differential gene expression analysis of breast cancer primary tumors versus non-malignant breast tissue, using public RNA-seq data from GEO ([GSE58135](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE58135)) and DESeq2 in R.

## Goal

Find genes that are up- or down-regulated in breast tumors compared with non-malignant tissue, and visualize the result with a volcano plot, a PCA plot and a heatmap.

## Data

- **Dataset:** GSE58135 (breast cancer RNA-seq)
- **Tumor group:** ER+ and triple-negative (TNBC) primary tumors
- **Control group:** non-malignant breast tissue
- **Excluded:** breast cancer cell lines
- **Counts:** taken from ARCHS4 through the SurfR package, so nothing has to be downloaded by hand

ARCHS4 counts are kallisto estimates and are not integers, so they are rounded before running DESeq2.

## Method

1. Get sample metadata from GEO and define the groups (`normal` vs `tumor`)
2. Download the count matrix for those samples
3. Filter out genes with fewer than 10 reads in most samples
4. Run DESeq2 with the design `~ condition`
5. Shrink log2 fold changes with `apeglm`
6. Call a gene differentially expressed if adjusted p-value < 0.05 and |log2FC| >= 1
7. Make plots: volcano, PCA (quality check), heatmap of the top 50 genes

## How to run

Install the packages once:

```r
install.packages("BiocManager")
BiocManager::install(c("SurfR", "DESeq2", "apeglm"))
install.packages(c("ggplot2", "pheatmap"))
```

Then run the script from the project folder:

```r
source("brca_deseq2_GSE58135.R")
```

An internet connection is needed the first time, because the data is downloaded while the script runs.

## Output

| File | Content |
|---|---|
| `results/DE_tumor_vs_normal.csv` | Full DESeq2 results table (log2FC, p-value, adjusted p-value, status) |
| `figures/volcano.png` | Volcano plot |
| `figures/pca.png` | PCA of samples (variance-stabilized counts) |
| `figures/heatmap_top50.png` | Heatmap of the 50 most significant genes |

## Results

Add your figures here after running the script:

![Volcano plot](figures/volcano.png)
![PCA](figures/pca.png)
![Heatmap](figures/heatmap_top50.png)

Short summary (fill in from your own run): number of up-regulated genes, number of down-regulated genes, and a few top genes.

## Notes

- Thresholds (padj 0.05, |log2FC| 1, minimum 10 reads) are common defaults and can be changed in the script.
- The comparison mixes two tumor subtypes (ER+ and TNBC). Comparing each subtype with normal tissue separately is a natural extension.
- The output table can be used for pathway analysis (GO / KEGG) in the next step.

## Requirements

R (4.x), Bioconductor, and the packages listed above. Run `sessionInfo()` at the end of the script to record exact versions.

## References

- Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology* (2014).
- Lachmann A, et al. Massive mining of publicly available RNA-seq data from human and mouse. *Nature Communications* (2018). (ARCHS4)
