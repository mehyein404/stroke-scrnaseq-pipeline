# 필요한 라이브러리 로드
library(dplyr)
library(Seurat)
library(patchwork)
library(ggplot2)
library(harmony)
library(Matrix)
library(slingshot)
library(ggsci)
library(tidyr)

# 저장된 Seurat 객체가 있는지 확인
if (file.exists("merged_seurat.rds")) {
  # 저장된 Seurat 객체 불러오기
  merged_seurat <- readRDS("merged_seurat.rds")
  cat("Loaded merged_seurat from RDS file.\n")
} else {
  # 파일 경로 및 리스트 설정
  data_dir <- "/Users/youhyein/Desktop/융설 3 /bioinformatics/GSE225948_Y_Brain/data _4_young"
  
  # 파일 목록 확인
  metadata_files <- list.files(path = data_dir, pattern = "*_metadata.csv", full.names = TRUE)
  counts_files <- list.files(path = data_dir, pattern = "*_counts.csv", full.names = TRUE)

  # Seurat 객체 리스트 초기화
  seurat_objects <- list()

  # Seurat 객체 생성 및 리스트에 추가
  for (i in seq_along(counts_files)) {
    cat("Processing file:", counts_files[i], "\n")
    
    # Counts 데이터 불러오기 및 스파스 매트릭스로 변환
    counts_data <- read.csv(counts_files[i], header = TRUE, row.names = 1)
    counts_data <- as.matrix(counts_data)
    storage.mode(counts_data) <- "numeric"
    counts_data <- as(counts_data, "sparseMatrix")
    cat("Counts data loaded successfully.\n")
    
    # 메타데이터 불러오기
    metadata <- read.csv(metadata_files[i], header = TRUE, row.names = 1)
    cat("Metadata loaded successfully.\n")
    
    # Seurat 객체 생성 및 리스트에 추가
    tryCatch({
      seurat_obj <- CreateSeuratObject(counts = counts_data, meta.data = metadata, min.cells = 3, min.features = 200)
      seurat_objects[[i]] <- seurat_obj
      cat("Seurat object created successfully for file:", counts_files[i], "\n")
    }, error = function(e) {
      cat("Error creating Seurat object for file:", counts_files[i], "\n")
      cat("Error message:", e$message, "\n")
    })
  }

  # Seurat 객체 병합
  merged_seurat <- Reduce(function(x, y) merge(x, y), seurat_objects)

  # 메모리 정리
  rm(counts_data, metadata, seurat_objects)
  gc()
  
  # Seurat 객체 병합 후 저장
  saveRDS(merged_seurat, file = "merged_seurat.rds")
}

# 데이터 전처리 및 PCA, 배치 효과 제거
merged_seurat <- NormalizeData(merged_seurat, normalization.method = "LogNormalize", scale.factor = 10000)
merged_seurat <- FindVariableFeatures(merged_seurat, nfeatures = 3000)
merged_seurat <- ScaleData(merged_seurat, features = VariableFeatures(object = merged_seurat))
merged_seurat <- RunPCA(merged_seurat, features = VariableFeatures(object = merged_seurat))

# Harmony를 사용하여 배치 효과 제거
merged_seurat <- RunHarmony(
  object = merged_seurat,
  group.by.vars = "treatment",   # 'treatment' 변수가 메타데이터에 존재해야 함
  reduction.use = "pca",
  dims.use = 1:40,
  reduction.save = "harmony",
  project.dim = TRUE,
  max_iter = 20
)

# tissue가 'brain'인 서브셋과 'PB'인 서브셋 생성
merged_seurat_brain <- subset(merged_seurat, tissue == "brain")
merged_seurat_pb <- subset(merged_seurat, tissue == "PB")

# UMAP을 통한 차원 축소 및 시각화
merged_seurat <- RunUMAP(merged_seurat, reduction = "harmony", dims = 1:40)
merged_seurat_brain <- RunUMAP(merged_seurat_brain, reduction = "harmony", dims = 1:40)
merged_seurat_pb <- RunUMAP(merged_seurat_pb, reduction = "harmony", dims = 1:40)

# 뇌 데이터에 대해 클러스터링
merged_seurat <- FindNeighbors(merged_seurat, reduction = "harmony", dims = 1:40)
merged_seurat <- FindClusters(merged_seurat)

# 뇌 데이터에 대해 클러스터링
merged_seurat_brain <- FindNeighbors(merged_seurat_brain, reduction = "harmony", dims = 1:40)
merged_seurat_brain <- FindClusters(merged_seurat_brain, resolution = 1.2)

# PB 데이터에 대해 클러스터링
merged_seurat_pb <- FindNeighbors(merged_seurat_pb, reduction = "harmony", dims = 1:40)
merged_seurat_pb <- FindClusters(merged_seurat_pb, resolution = 0.7)
 
# Brain 데이터 UMAP
  png("UMAP_brain.png", bg = "white")
  DimPlot(
    merged_seurat_brain,
    reduction = "umap",
    group.by = "parent",
    label = TRUE,
    label.size = 5
  ) +
    ggtitle("UMAP of Brain Data by Cell Type and Cluster")
  dev.off()

  png("UMAP_pb.png", bg = "white")
  DimPlot(
    merged_seurat_pb,
    reduction = "umap",
    group.by = "parent",
    label = TRUE,
    label.size = 5
  ) +
    ggtitle("UMAP of PB Data by Cell Type and Cluster")
  dev.off()

  png("UMAP_combined.png", bg = "white")
  DimPlot(
    merged_seurat,
    reduction = "umap",
    group.by = "tissue",
    label = TRUE,
    label.size = 5
  ) +
    ggtitle("UMAP of Combined Brain-Blood Data")
  dev.off()

# 클러스터와 조건에 따른 빈도 테이블 생성
Idents(merged_seurat_brain) <- "parent"
treatment_info <- merged_seurat_brain$treatment
cluster_treatment_table <- table(Idents(merged_seurat_brain), treatment_info)

# 테이블을 데이터 프레임 형식으로 변환
df_cluster_treatment <- as.data.frame(cluster_treatment_table)
colnames(df_cluster_treatment) <- c("Cluster", "Treatment", "Count")

# 각 조건에 따른 클러스터 비율 계산
df_cluster_treatment <- df_cluster_treatment %>%
  group_by(Treatment) %>%
  mutate(Fraction = Count / sum(Count))

df_cluster_treatment$Treatment <- factor(df_cluster_treatment$Treatment, levels = c("Sham", "D02", "D14"))

# 누적 막대 그래프 생성 및 저장
ggplot(df_cluster_treatment, aes(x = Treatment, y = Fraction, fill = Cluster)) +
  geom_bar(stat = "identity") +
  ggtitle("Proportion of Brain Cell Types by Treatment") +
  ylab("Fraction of Cells") +
  xlab("cell type") +
  scale_fill_d3(palette = "category20") +
  theme_minimal()

ggsave("Brain_stacked_bar.png")

# 각 Treatment의 실제 세포 수를 이용한 막대 그래프 생성 및 저장
ggplot(df_cluster_treatment, aes(x = Treatment, y = Count, fill = Cluster)) +
  geom_bar(stat = "identity", position = "dodge") +
  ggtitle("Cell Count per Cluster by Treatment (Brain)") +
  ylab("Number of Cells") +
  xlab("Treatment Condition") +
  scale_fill_d3(palette = "category20") +
  theme_minimal()

# 그래프 저장
ggsave("Brain_Cell_Count_per_Cluster_by_Treatment.png")

# 클러스터와 조건에 따른 빈도 테이블 생성
Idents(merged_seurat_pb) <- "parent"
treatment_info <- merged_seurat_pb$treatment
cluster_treatment_table <- table(Idents(merged_seurat_pb), treatment_info)

# 테이블을 데이터 프레임 형식으로 변환
df_cluster_treatment <- as.data.frame(cluster_treatment_table)
colnames(df_cluster_treatment) <- c("Cluster", "Treatment", "Count")

# 각 조건에 따른 클러스터 비율 계산
df_cluster_treatment <- df_cluster_treatment %>%
  group_by(Treatment) %>%
  mutate(Fraction = Count / sum(Count))

# Treatment 순서 설정 (sham -> D02 -> D14)
df_cluster_treatment$Treatment <- factor(df_cluster_treatment$Treatment, levels = c("Sham", "D02", "D14"))

# 누적 막대 그래프 생성 및 저장
ggplot(df_cluster_treatment, aes(x = Treatment, y = Fraction, fill = Cluster)) +
  geom_bar(stat = "identity") +
  ggtitle("Proportion of PB Cell Types by Treatment") +
  ylab("Fraction of Cells") +
  xlab("cell type") +
  scale_fill_d3(palette = "category20") +
  theme_minimal()

ggsave("PB_stacked_bar.png")

# 각 Treatment의 실제 세포 수를 이용한 막대 그래프 생성 및 저장
ggplot(df_cluster_treatment, aes(x = Treatment, y = Count, fill = Cluster)) +
  geom_bar(stat = "identity", position = "dodge") +
  ggtitle("Cell Count per Cluster by Treatment (PB)") +
  ylab("Number of Cells") +
  xlab("Treatment Condition") +
  scale_fill_d3(palette = "category20") +
  theme_minimal()

# 그래프 저장
ggsave("PB_Cell_Count_per_Cluster_by_Treatment.png")
