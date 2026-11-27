# Differential expression in breast cancer: GSE58135
# primary tumors (ER+ and TNBC) vs non-malignant breast tissue
# counts come from ARCHS4 through SurfR, so nothing to register for
#
# BiocManager::install(c("SurfR", "DESeq2", "apeglm"))
# install.packages(c("ggplot2", "pheatmap"))

suppressPackageStartupMessages({
  library(SurfR)
  library(DESeq2)
  library(ggplot2)
  library(pheatmap)
})

dir.create("results", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)

## 1. metadata from GEO --------------------------------------------------

meta <- GEOmetadata(GSE = "GSE58135")
table(meta$tissue)

# cell lines are not what we want here
meta <- meta[meta$tissue != "Breast Cancer Cell Line", ]

tumor_types <- c("ER+ Breast Cancer Primary Tumor",
                 "Triple Negative Breast Cancer Primary Tumor")

meta$condition <- ifelse(meta$tissue %in% tumor_types, "tumor", "normal")
meta$condition <- factor(meta$condition, levels = c("normal", "tumor"))
table(meta$condition)

## 2. counts from ARCHS4 -------------------------------------------------

counts <- DownloadArchS4(meta$GSM, species = "human", print_tsv = FALSE)
counts <- counts[, row.names(meta)]

# ARCHS4 counts are not integers (kallisto estimates), DESeq2 wants integers
counts <- round(counts)
dim(counts)

## 3. DESeq2 -------------------------------------------------------------

dds <- DESeqDataSetFromMatrix(
  countData = counts,
  colData = meta[, c("condition", "tissue")],
  design = ~ condition
)

# remove genes with almost no reads
smallest_group <- min(table(dds$condition))
dds <- dds[rowSums(counts(dds) >= 10) >= smallest_group, ]
cat("genes kept:", nrow(dds), "\n")

dds <- DESeq(dds)
resultsNames(dds)

res <- results(dds, contrast = c("condition", "tumor", "normal"), alpha = 0.05)
summary(res)

res_shr <- lfcShrink(dds, coef = "condition_tumor_vs_normal", type = "apeglm")

## 4. result table -------------------------------------------------------

res_df <- as.data.frame(res_shr)
res_df$gene <- rownames(res_df)
res_df <- res_df[order(res_df$padj), ]

res_df$status <- "NS"
res_df$status[res_df$padj < 0.05 & res_df$log2FoldChange >= 1] <- "Up"
res_df$status[res_df$padj < 0.05 & res_df$log2FoldChange <= -1] <- "Down"
table(res_df$status)

write.csv(res_df, "results/DE_tumor_vs_normal.csv", row.names = FALSE)

## 5. volcano plot -------------------------------------------------------

plot_df <- res_df[!is.na(res_df$padj), ]
top_lab <- head(plot_df[plot_df$status != "NS", ], 15)

p_volcano <- ggplot(plot_df, aes(log2FoldChange, -log10(padj), color = status)) +
  geom_point(size = 0.8, alpha = 0.6) +
  scale_color_manual(values = c(Down = "#2b6cb0", NS = "grey75", Up = "#c53030")) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", linewidth = 0.3) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", linewidth = 0.3) +
  geom_text(data = top_lab, aes(label = gene), size = 2.5,
            vjust = -0.6, show.legend = FALSE, check_overlap = TRUE) +
  labs(x = "log2 fold change (tumor / normal)", y = "-log10 adjusted p-value",
       title = "GSE58135: tumor vs non-malignant breast tissue") +
  theme_bw()

ggsave("figures/volcano.png", p_volcano, width = 7, height = 5.5, dpi = 300)

## 6. PCA ----------------------------------------------------------------

vsd <- vst(dds, blind = TRUE)

p_pca <- plotPCA(vsd, intgroup = "tissue") + theme_bw()
ggsave("figures/pca.png", p_pca, width = 8, height = 5, dpi = 300)

## 7. heatmap, top 50 genes ----------------------------------------------

top50 <- head(res_df$gene[!is.na(res_df$padj)], 50)
mat <- assay(vsd)[top50, ]
mat <- mat - rowMeans(mat)

annot <- data.frame(condition = vsd$condition, row.names = colnames(vsd))

pheatmap(
  mat,
  annotation_col = annot,
  show_colnames = FALSE,
  fontsize_row = 7,
  filename = "figures/heatmap_top50.png",
  width = 7, height = 8
)

sessionInfo()
