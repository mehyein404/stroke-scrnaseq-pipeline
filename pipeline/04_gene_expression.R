# 필요한 라이브러리 로드
library(Seurat)
library(dplyr)
library(ggplot2)
library(ggforce)
library(patchwork)
library(clusterProfiler)
library(harmony)
library(enrichplot)
library(pheatmap)
library(ggsci)

# 1. Seurat 객체 생성 및 데이터 불러오기
counts <- read.csv("young_brain_MdC_merged_counts.csv", row.names = 1)
metadata <- read.csv("young_brain_MdC_merged_metadata.csv", row.names = 1)

# Seurat 객체 생성
seurat_obj <- CreateSeuratObject(counts = counts, meta.data = metadata, min.cells = 3, min.features = 200)

# 로그 정규화
seurat_obj <- NormalizeData(seurat_obj, normalization.method = "LogNormalize", scale.factor = 10000)

# 가장 변동성이 큰 3000개의 유전자 선택
seurat_obj <- FindVariableFeatures(seurat_obj, selection.method = "vst", nfeatures = 3000)

# Z-score 변환을 통해 각 유전자에 대한 값 표준화
seurat_obj <- ScaleData(seurat_obj)

# PCA 수행
seurat_obj <- RunPCA(seurat_obj, features = VariableFeatures(object = seurat_obj))

# 배치 효과를 조정하기 위해 Harmony 사용
seurat_obj <- RunHarmony(seurat_obj, group.by.vars = "treatment", dims.use = 1:40, max.iter.harmony = 20)

# UMAP 생성 및 차원 축소 수행 (Harmony 기반 임베딩 사용)
seurat_obj <- RunUMAP(seurat_obj, reduction = "harmony", dims = 1:40)

# 그래프 기반 클러스터링 수행
seurat_obj <- FindNeighbors(seurat_obj, reduction = "harmony", dims = 1:40)
seurat_obj <- FindClusters(seurat_obj, resolution = 0.7)

# 2. UMAP 시각화 (클러스터와 유전자 발현량 통합 시각화)
gene_to_plot <- "Il1b"

# 기본 UMAP 플롯 (클러스터 표시)
umap_clusters <- DimPlot(seurat_obj, reduction = "umap", group.by = "sub.celltype", label = TRUE, label.size = 5) +
  ggtitle("UMAP of MDC Cells by Sub Cell Type") +
  theme_minimal()

# 유전자 발현량 플롯
umap_gene_expression <- FeaturePlot(seurat_obj, features = gene_to_plot, reduction = "umap") +
  scale_color_gradient(low = "lightgrey", high = "blue") +
  ggtitle(paste("Expression of", gene_to_plot)) +
  theme_minimal()

# 두 플롯을 겹쳐서 시각화
combined_umap <- umap_clusters + umap_gene_expression +
  plot_layout(ncol = 1)

# 결과 저장
png("Combined_UMAP_with_Gene_Il1b_Expression.png", width = 600, height = 600)
print(combined_umap)
dev.off()
