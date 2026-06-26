# Stroke scRNA-seq Pipeline — MdC & Microglia Dynamics

An end-to-end single-cell RNA-seq pipeline and an interactive Shiny app for studying how
**monocyte-derived macrophages (MdC)** and **microglia** behave during ischemic-stroke recovery.

Built from raw count matrices through preprocessing, batch-corrected integration, clustering,
trajectory inference, and functional (GO) analysis — and wrapped in a web app so the whole
flow runs from CSV upload to publication-style plots without writing code.

- **Live app:** _add your shinyapps.io URL here after deploy_
- **Research context:** "Spatiotemporal Dynamics of MdC and Microglia in Stroke Recovery" (POSTECH, single-cell RNA-seq)
- **Data:** public mouse brain dataset [GSE225948](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE225948) (not included — see *Data* below)

---

## The interactive app (`app/app.R`)

A single Shiny application that takes raw single-cell data and returns analysis in three tabs.

**Input:** a counts CSV + a metadata CSV (cells × genes; metadata includes a `sub.celltype` column).

**On "Analyze", it automatically runs the full Seurat workflow:**
normalize → 3,000 variable features → scale → PCA → UMAP (30 dims) → nearest neighbors → clustering,
then sets cell identities from `sub.celltype`.

**Three output tabs**

| Tab | What it shows |
|---|---|
| UMAP clustering | `DimPlot` colored by sub-cell-type |
| Gene expression | `FeaturePlot` for any gene you type (e.g. `Il1b`) |
| GO analysis | per-cluster marker genes → Entrez mapping → `enrichGO` (BP), keyword-filtered dot plot |

Plus a **download button** that exports the GO enrichment table for the selected cell type as CSV.
Upload limit is raised to 3 GB to handle real single-cell matrices.

---

## The pipeline (`pipeline/`)

Each script is a stage. Run in order; the heavy objects are cached to `merged_seurat.rds`.

| # | Script | What it does |
|---|--------|--------------|
| 01 | `01_make_MdC_subset.R` | Reads all per-sample counts/metadata, filters to MdC cells, merges into one dataset |
| 02 | `02_integration_umap.R` | Builds the Seurat object, Harmony batch correction, UMAP embedding & clustering |
| 03 | `03_trajectory_slingshot.R` | Trajectory / pseudotime inference with Slingshot |
| 04 | `04_gene_expression.R` | Per-gene expression plots across clusters |
| 05 | `05_cell_counts.R` | Cell-count / proportion plots by cluster and condition |
| 06 | `06_mdc_subcluster_plots.R` | MdC sub-cluster visualizations |
| 07 | `07_GO_analysis.R` | GO (Biological Process) enrichment on cluster markers |

---

## Tech stack

- **Single-cell:** Seurat, Harmony (integration), Slingshot (trajectory)
- **Functional analysis:** clusterProfiler, `org.Mm.eg.db`, enrichplot
- **Data/plotting:** data.table, Matrix, ggplot2, pheatmap, ggsci, patchwork
- **App:** Shiny

## Data

Raw matrices are **not committed** (too large, and GEO is the canonical source).
Download per-sample `*_counts.csv` / `*_metadata.csv` from
[GSE225948](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE225948), then point the
`data_dir` variable at the top of the pipeline scripts to your local folder.

## Run it locally

```r
# install once (Bioconductor packages)
install.packages(c("shiny","Seurat","ggplot2","dplyr","data.table","Matrix",
                   "harmony","ggsci","patchwork","pheatmap","tidyr"))
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("clusterProfiler","org.Mm.eg.db","enrichplot","slingshot"))

# launch the app
shiny::runApp("app")
```

---

_Author: Hyein You (POSTECH) · single-cell analysis for stroke-recovery immunology._
