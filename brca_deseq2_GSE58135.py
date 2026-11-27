"""
Differential expression in breast cancer: GSE58135
primary tumors (ER+ and TNBC) vs non-malignant breast tissue

Raw counts and sample info are downloaded from NCBI GEO, nothing to do by hand.

pip install pydeseq2 pandas numpy matplotlib seaborn scikit-learn
"""

import gzip
import urllib.request
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from sklearn.decomposition import PCA

for d in ("data", "results", "figures"):
    Path(d).mkdir(exist_ok=True)


def download(url, dest):
    dest = Path(dest)
    if dest.exists():
        return dest
    print("downloading", dest.name)
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=600) as r:
        data = r.read()
    if str(dest).endswith(".gz") and data[:2] != b"\x1f\x8b":
        raise SystemExit(f"{dest.name}: got a web page instead of a gzip file "
                         "(NCBI may be asking for a CAPTCHA). Download it in your "
                         "browser and put it in the data/ folder.")
    dest.write_bytes(data)
    return dest


def get_file(pattern, url, dest):
    # use a file already saved in data/ (e.g. downloaded by hand), else download it
    found = sorted(Path("data").glob(pattern))
    if found:
        print("using", found[0])
        return found[0]
    return download(url, dest)


# ---------------------------------------------------------------- 1. metadata

meta_file = download(
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE58nnn/GSE58135/matrix/"
    "GSE58135_series_matrix.txt.gz",
    "data/GSE58135_series_matrix.txt.gz",
)


def split_line(line):
    # first field is the row name, the rest is one value per sample
    return [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]


with gzip.open(meta_file, "rt", encoding="utf-8", errors="replace") as f:
    lines = [l for l in f if l.startswith("!Sample_")]

gsm, tissue = None, None
for l in lines:
    if l.startswith("!Sample_geo_accession"):
        gsm = split_line(l)
    elif l.startswith("!Sample_characteristics_ch1"):
        values = split_line(l)
        if any(v.startswith("tissue:") for v in values):
            tissue = [v.replace("tissue:", "", 1).strip() for v in values]

if gsm is None or tissue is None:
    raise SystemExit("couldn't find sample ids or the 'tissue' row in the series matrix")

meta = pd.DataFrame({"tissue": tissue}, index=gsm)
print(meta["tissue"].value_counts())

# drop cell lines, everything else is tumor or non-malignant tissue
meta = meta[~meta["tissue"].str.contains("Cell Line", case=False)]
# careful: "Uninvolved Breast Tissue Adjacent to ER+ Primary Tumor" is normal tissue
# even though it contains the words "Primary Tumor", so match the exact labels
tumor_types = [
    "ER+ Breast Cancer Primary Tumor",
    "Triple Negative Breast Cancer Primary Tumor",
]
meta["condition"] = np.where(meta["tissue"].isin(tumor_types), "tumor", "normal")
print(pd.crosstab(meta["tissue"], meta["condition"]))
print(meta["condition"].value_counts())

# ------------------------------------------------------------------ 2. counts

counts_file = get_file(
    "GSE58135_raw_counts*",
    "https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts&acc=GSE58135"
    "&format=file&file=GSE58135_raw_counts_GRCh38.p13_NCBI.tsv.gz",
    "data/GSE58135_raw_counts.tsv.gz",
)
counts = pd.read_csv(counts_file, sep="\t", index_col=0, compression="infer")

missing = set(meta.index) - set(counts.columns)
if missing:
    raise SystemExit(f"{len(missing)} samples not found in the count file")
counts = counts[meta.index]

# ----------------------------------------------------------- 3. gene symbols

annot_file = get_file(
    "Human.GRCh38.p13.annot*",
    "https://www.ncbi.nlm.nih.gov/geo/download/?format=file&type=rnaseq_counts"
    "&file=Human.GRCh38.p13.annot.tsv.gz",
    "data/Human.GRCh38.p13.annot.tsv.gz",
)
annot = pd.read_csv(annot_file, sep="\t", compression="infer", usecols=["GeneID", "Symbol"])
annot = annot.drop_duplicates("GeneID").set_index("GeneID")["Symbol"]

sym = counts.index.to_series().map(annot)
sym = sym.fillna(counts.index.to_series().astype(str)).astype(str)
dup = sym.groupby(sym).cumcount()
counts.index = np.where(dup > 0, sym + "." + dup.astype(str), sym)

# pydeseq2 wants samples as rows, genes as columns
counts_df = counts.T.astype(int)

# ------------------------------------------------------------------ 4. DESeq2

# remove genes with almost no reads
smallest_group = meta["condition"].value_counts().min()
keep = (counts_df >= 10).sum(axis=0) >= smallest_group
counts_df = counts_df.loc[:, keep]
print("genes kept:", counts_df.shape[1])

dds = DeseqDataSet(
    counts=counts_df,
    metadata=meta[["condition"]],
    design="~condition",
)
dds.deseq2()

stats = DeseqStats(dds, contrast=["condition", "tumor", "normal"], alpha=0.05)
stats.summary()
res = stats.results_df.copy()

# --------------------------------------------------------------- 5. results

res["gene"] = res.index
res = res.sort_values("padj")
res["status"] = "NS"
res.loc[(res["padj"] < 0.05) & (res["log2FoldChange"] >= 1), "status"] = "Up"
res.loc[(res["padj"] < 0.05) & (res["log2FoldChange"] <= -1), "status"] = "Down"
print(res["status"].value_counts())

res.to_csv("results/DE_tumor_vs_normal.csv", index=False)

# ------------------------------------------------------------- 6. volcano plot

plot_df = res.dropna(subset=["padj"]).copy()
plot_df["nlogp"] = -np.log10(plot_df["padj"].clip(lower=1e-300))
colors = {"Down": "#2b6cb0", "NS": "#bdbdbd", "Up": "#c53030"}

fig, ax = plt.subplots(figsize=(7, 5.5))
for status, sub in plot_df.groupby("status"):
    ax.scatter(sub["log2FoldChange"], sub["nlogp"], s=5, alpha=0.6,
               color=colors[status], label=status)

ax.axvline(-1, ls="--", lw=0.5, color="black")
ax.axvline(1, ls="--", lw=0.5, color="black")
ax.axhline(-np.log10(0.05), ls="--", lw=0.5, color="black")

for _, row in plot_df[plot_df["status"] != "NS"].head(15).iterrows():
    ax.text(row["log2FoldChange"], row["nlogp"], row["gene"], fontsize=6)

ax.set_xlabel("log2 fold change (tumor / normal)")
ax.set_ylabel("-log10 adjusted p-value")
ax.set_title("GSE58135: tumor vs non-malignant breast tissue")
ax.legend(frameon=False)
fig.tight_layout()
fig.savefig("figures/volcano.png", dpi=300)
plt.close(fig)

# ------------------------------------------------------------------- 7. PCA

norm = pd.DataFrame(dds.layers["normed_counts"], index=dds.obs_names, columns=dds.var_names)
logn = np.log2(norm + 1)

top_var = logn.var(axis=0).nlargest(500).index
pca = PCA(n_components=2)
pcs = pca.fit_transform(logn[top_var])

fig, ax = plt.subplots(figsize=(7, 5))
for t in meta["tissue"].unique():
    idx = (meta["tissue"] == t).loc[logn.index].values
    ax.scatter(pcs[idx, 0], pcs[idx, 1], s=25, label=t)
ax.set_xlabel(f"PC1 ({pca.explained_variance_ratio_[0] * 100:.1f}%)")
ax.set_ylabel(f"PC2 ({pca.explained_variance_ratio_[1] * 100:.1f}%)")
ax.legend(fontsize=7, frameon=False)
fig.tight_layout()
fig.savefig("figures/pca.png", dpi=300)
plt.close(fig)

# -------------------------------------------------- 8. heatmap of top 50 genes

top50 = res.dropna(subset=["padj"]).head(50)["gene"].tolist()
mat = logn[top50].T
mat = mat.sub(mat.mean(axis=1), axis=0).div(mat.std(axis=1).replace(0, np.nan), axis=0)

# clustering needs finite numbers only
bad = ~np.isfinite(mat.to_numpy()).all(axis=1)
if bad.any():
    print("genes with non-finite values in the heatmap:", list(mat.index[bad]))
mat = mat.replace([np.inf, -np.inf], np.nan).dropna(axis=0, how="all").fillna(0)

col_colors = meta.loc[mat.columns, "condition"].map({"normal": "#2b6cb0", "tumor": "#c53030"})
g = sns.clustermap(mat, cmap="vlag", col_colors=col_colors,
                   xticklabels=False, yticklabels=True,
                   figsize=(8, 9))
g.ax_heatmap.tick_params(axis="y", labelsize=6)
g.savefig("figures/heatmap_top50.png", dpi=300)
plt.close("all")

print("done, see results/ and figures/")
