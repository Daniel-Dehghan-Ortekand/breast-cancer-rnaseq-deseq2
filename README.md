# Breast cancer RNA-seq: tumor vs normal with PyDESeq2

A small differential expression project in Python. I compare breast cancer primary tumors with non-malignant breast tissue using public RNA-seq data from GEO ([GSE58135](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE58135)), and I use PyDESeq2 for the statistics.

I started this as a learning project for bioinformatics. I first tried it in R, but I had trouble installing the Bioconductor packages on my machine, so I moved everything to Python.

## What the script does

1. Reads the sample information from GEO and splits the samples into `tumor` (ER+ and triple-negative primary tumors) and `normal` (non-malignant breast tissue). The cell lines in the dataset are left out.
2. Loads the raw count matrix and the gene annotation, and converts gene IDs to gene symbols.
3. Removes genes with very low counts (fewer than 10 reads in most samples).
4. Runs differential expression with PyDESeq2, with the design `~ condition` (tumor vs normal).
5. Marks a gene as up or down if the adjusted p-value is below 0.05 and |log2 fold change| is at least 1.
6. Makes three figures: a volcano plot, a PCA plot and a heatmap of the top 50 genes.

## Data

The data come from GSE58135. The raw counts and the gene annotation are the files NCBI generated for this series. The sample labels (which sample is tumor or normal) come from the series matrix file on the GEO FTP server.

NCBI sometimes shows a CAPTCHA to scripts, so the automatic download of the two NCBI files may fail. If that happens, open these links in a browser, save the files into the `data/` folder, and run the script again. It will use whatever it finds there.

- Counts: `https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts&acc=GSE58135&format=file&file=GSE58135_raw_counts_GRCh38.p13_NCBI.tsv.gz`
- Annotation: `https://www.ncbi.nlm.nih.gov/geo/download/?format=file&type=rnaseq_counts&file=Human.GRCh38.p13.annot.tsv.gz`

The script accepts them as `.tsv.gz` or as plain `.tsv`, so there is no need to rename anything.

## How to run

You need Python 3.10 or newer. Install the packages from a terminal (cmd on Windows):

```
pip install pydeseq2 pandas numpy matplotlib seaborn scikit-learn
```

If you use Spyder or another IDE, make sure you install into the same Python the IDE uses, for example with `python -m pip install ...`.

Then, from the project folder:

```
python brca_deseq2_GSE58135.py
```

It takes a few minutes. The first run also downloads the sample information.

## Output

| File | What it is |
|---|---|
| `results/DE_tumor_vs_normal.csv` | Full results table: log2 fold change, p-value, adjusted p-value, status (Up / Down / NS) |
| `figures/volcano.png` | Volcano plot |
| `figures/pca.png` | PCA of the samples, colored by tissue type |
| `figures/heatmap_top50.png` | Heatmap of the 50 most significant genes |

## Results

After filtering, 23,459 genes were tested. With padj < 0.05 and |log2FC| >= 1:

- **5,066** genes are up in tumors
- **2,595** genes are down in tumors
- the other 15,798 do not pass both thresholds (18,015 genes have padj < 0.05 on its own, so many of the "NS" genes are significant but with a small fold change)

Most significant genes (by adjusted p-value):

| Up in tumor | log2FC | Down in tumor | log2FC |
|---|---|---|---|
| LINC01614 | 5.1 | ADCYAP1R1 | -4.5 |
| COL10A1 | 5.5 | TGFBR2 | -3.5 |
| TEDC2 | 3.0 | GPAM | -4.8 |
| RECQL4 | 3.1 | PLPP3 | -3.0 |
| CENPF | 4.4 | LOC107985077 | -5.5 |

Largest fold changes: CST1 (+8.4) and MMP1 (+6.6) up; MYOC (-6.5) and LEP (-6.3) down.

![Volcano plot](figures/volcano.png)

The PCA separates the groups well. Non-malignant tissue (adjacent and reduction mammoplasty) clusters on the right, ER+ tumors sit at the top and triple-negative tumors at the bottom left. A few TNBC tumors lie close to the normal samples.

![PCA](figures/pca.png)

The top 50 genes split the samples into two clear blocks, with only a few samples ending up in the "wrong" cluster.

![Heatmap](figures/heatmap_top50.png)

**What the genes look like.** Among the up-regulated genes there are many cell-cycle and proliferation genes (CENPF, CENPE, NUF2, ASPM, MKI67, TOP2A, EZH2). Among the down-regulated genes there are fat-tissue genes (ADIPOQ, LEP, LEPR). That fits the biology, but it also means part of the "down" signal probably comes from the difference in tissue composition (normal breast has more fat), and not only from changes inside the cancer cells. I didn't separate these effects.

ESR1 is not clearly up (log2FC 0.45, padj 0.2). This is expected, because the tumor group mixes ER+ and triple-negative tumors, and TNBC is ER-negative.

## Things to keep in mind

- The log2 fold changes are not shrunk. The R version of this analysis used `apeglm` shrinkage, and this one doesn't, so the values will be close to DESeq2 in R but not identical.
- The PCA and heatmap use log2 of the normalized counts (plus 1), not a variance-stabilizing transformation.
- Tumor here means two subtypes together (ER+ and TNBC). Comparing each subtype with normal tissue separately would be a natural next step.
- The thresholds (padj 0.05, |log2FC| 1, minimum 10 reads) are common defaults. I haven't tuned them.
- The `data/` folder is not included in the repo, since the files are large and can be downloaded again.

## Next steps

I plan to take the significant genes from the results table and run GO / KEGG enrichment on them.

## References

- Muzellec B, Telenczuk M, Cabeli V, Andreux M. PyDESeq2: a python package for bulk RNA-seq differential expression analysis. *Bioinformatics* (2023).
- Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology* (2014).
