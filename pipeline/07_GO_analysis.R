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

# 클러스터를 sub.celltype으로 설정
seurat_obj$cluster <- seurat_obj$sub.celltype
Idents(seurat_obj) <- "cluster"

# 2. 각 클러스터별로 발현된 유전자 목록 추출 및 GO 분석 수행
# 클러스터별로 발현된 유전자 추출
cluster_markers <- FindAllMarkers(seurat_obj, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)

# 클러스터별로 GO 분석 수행 및 시각화
library(org.Mm.eg.db)

for (cluster in unique(cluster_markers$cluster)) {
  # 특정 클러스터의 유전자 목록 추출
  cluster_genes <- cluster_markers %>%
    filter(cluster == !!cluster) %>%
    top_n(10, avg_log2FC) %>%
    pull(gene)

  # 유전자 심볼을 Entrez ID로 변환 (마우스 데이터셋의 경우)
  entrez_ids <- bitr(cluster_genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Mm.eg.db)
  
  # 변환되지 않은 유전자 제거
  entrez_ids <- na.omit(entrez_ids)

  # GO 분석 수행
  go_result <- enrichGO(gene = entrez_ids$ENTREZID,
                        OrgDb = org.Mm.eg.db,
                        keyType = "ENTREZID",
                        ont = "BP",  # Biological Process
                        pAdjustMethod = "BH",
                        pvalueCutoff = 0.05,
                        qvalueCutoff = 0.05)
  
  # GO 분석 결과 저장
  write.csv(as.data.frame(go_result), file = paste0("GO_Analysis_Results_Cluster_", cluster, ".csv"), row.names = FALSE)

  # GO 분석 결과 시각화 및 PNG 저장
  if (nrow(go_result) > 0) {
    png(paste0("Top_10_GO_Terms_Cluster_", cluster, ".png"), width = 1000, height = 600)
    print(dotplot(go_result, showCategory = 10) + 
            ggtitle(paste("Top 10 GO Terms for Cluster", cluster)) + 
            theme(axis.text.y = element_text(size = 10),  # 축 글씨 크기 조정
                  axis.text.x = element_text(size = 8),
                  plot.title = element_text(size = 14, face = "bold")))
    dev.off()
  }

  # 4. 면역 반응 관련 GO term 필터링 및 시각화
  immune_go_terms <- go_result %>% 
    filter(grepl("immune|inflammatory|cytokine|antigen", Description, ignore.case = TRUE))

  # 면역 반응 관련 GO term에 대한 도트 플롯 생성 및 PNG 저장
  if (nrow(immune_go_terms) > 0) {
    png(paste0("Top_10_Immune_Related_GO_Terms_Cluster_", cluster, ".png"), width = 1000, height = 600)
    print(dotplot(immune_go_terms, showCategory = 10) + 
            ggtitle(paste("Top 10 Immune-Related GO Terms for Cluster", cluster)) + 
            theme(axis.text.y = element_text(size = 10),
                  axis.text.x = element_text(size = 8),
                  plot.title = element_text(size = 14, face = "bold")))
    dev.off()
  }

  # 5. 복구 과정 관련 GO term 필터링 및 시각화
  repair_go_terms <- go_result %>% 
    filter(grepl("repair|recovery|regeneration|stress", Description, ignore.case = TRUE))

  # 복구 과정 관련 GO term에 대한 도트 플롯 생성 및 PNG 저장
  if (nrow(repair_go_terms) > 0) {
    png(paste0("Top_10_Repair_Related_GO_Terms_Cluster_", cluster, ".png"), width = 1000, height = 600)
    print(dotplot(repair_go_terms, showCategory = 10) +
            ggtitle(paste("Top 10 Repair-Related GO Terms for Cluster", cluster)) + 
            theme(axis.text.y = element_text(size = 10),
                  axis.text.x = element_text(size = 8),
                  plot.title = element_text(size = 14, face = "bold")))
    dev.off()
  }
}
      