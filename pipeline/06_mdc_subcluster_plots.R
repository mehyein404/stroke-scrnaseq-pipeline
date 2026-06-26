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


# 1. subcell.type에 따른 클러스터링 UMAP

# 클러스터와 조건에 따른 빈도 테이블 생성
Idents(seurat_obj) <- "sub.celltype"
treatment_info <- seurat_obj$treatment
cluster_treatment_table <- table(Idents(seurat_obj), treatment_info)

# 데이터 프레임으로 변환
# 테이블을 데이터 프레임 형식으로 변환
df_cluster_treatment <- as.data.frame(cluster_treatment_table)
colnames(df_cluster_treatment) <- c("Cluster", "Treatment", "Count")

# 각 조건에 따른 클러스터 비율 계산
df_cluster_treatment <- df_cluster_treatment %>%
  group_by(Treatment) %>%
  mutate(Fraction = Count / sum(Count))

# Treatment 순서 설정
df_cluster_treatment$Treatment <- factor(df_cluster_treatment$Treatment, levels = c("Sham", "D02", "D14"))

# 누적 막대 그래프 생성 및 저장
ggplot(df_cluster_treatment, aes(x = Treatment, y = Fraction, fill = Cluster)) +
  geom_bar(stat = "identity") +
  ggtitle("Cluster Frequencies by Treatment") +
  ylab("Fraction of Cells") +
  xlab("Treatment Condition") +
  scale_fill_npg() +
  theme_minimal()
ggsave("Cluster_Frequencies_by_Treatment.png")
png("UMAP_Clustering_by_subcell_type.png", bg = "white")
DimPlot(seurat_obj, group.by = "sub.celltype") + ggtitle("UMAP Clustering by sub.celltype")
dev.off()


# 3. Treatment에 따른 UMAP (sham, D02, D14)
treatment_sham <- subset(seurat_obj, treatment == "Sham")
treatment_d02 <- subset(seurat_obj, treatment == "D02")
treatment_d14 <- subset(seurat_obj, treatment == "D14")

png("UMAP_Treatment_sham.png", bg = "white")
DimPlot(treatment_sham, group.by = "sub.celltype") + ggtitle("UMAP for Treatment sham")
dev.off()

png("UMAP_Treatment_D02.png", bg = "white")
DimPlot(treatment_d02, group.by = "sub.celltype") + ggtitle("UMAP for Treatment D02")
dev.off()

png("UMAP_Treatment_D14.png", bg = "white")
DimPlot(treatment_d14, group.by = "sub.celltype") + ggtitle("UMAP for Treatment D14")
dev.off()

# sub.celltype을 식별자로 설정
seurat_obj <- SetIdent(seurat_obj, value = "sub.celltype")

# subcell.type 별 top 10 유전자 선택
top10_genes <- FindAllMarkers(seurat_obj, only.pos = TRUE, min.pct = 0.1, logfc.threshold = log2(1.5), max.cells.per.ident = 2000, test.use = "MAST") %>%
  group_by(cluster) %>%
  top_n(10, avg_log2FC) %>%
  pull(gene)

# 클러스터별 평균 발현값 계산
average_expression <- AverageExpression(seurat_obj, group.by = "sub.celltype")
expression_matrix <- average_expression$RNA  # RNA assay의 평균 발현 데이터 추출

# top 10 유전자만 선택
expression_matrix <- expression_matrix[top10_genes, ]

png("heatmap_top10_genes.png", width = 1200, height = 600, res = 150, bg = "white")
pheatmap(expression_matrix,
         color = colorRampPalette(c("navy", "white", "firebrick3"))(50),  # 색상 팔레트 설정
         cluster_rows = TRUE,  # 유전자 클러스터링 활성화
         cluster_cols = TRUE,  # 클러스터링 활성화
         show_rownames = TRUE,  # 유전자 이름 표시
         show_colnames = TRUE,  # 클러스터 이름 표시
         fontsize_row = 10,  # 유전자 이름 폰트 크기
         fontsize_col = 10,  # 클러스터 이름 폰트 크기
         border_color = NA,  # 경계선 없음
         main = "Top 10 Genes per Subcell Type")  # 히트맵 제목
dev.off()


png("Heatmap_Top10_Genes_original_way.png")
DoHeatmap(seurat_obj,  
        features = top10_genes,
        label = TRUE) + 
        ggtitle("Top 10 Genes per subcell.type")
dev.off()


