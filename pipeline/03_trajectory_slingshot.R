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

# Seurat 객체에서 UMAP 좌표 및 클러스터 레이블 추출
umap_coords <- as.matrix(Embeddings(merged_seurat, "umap"))  # UMAP 좌표를 매트릭스로 변환
cluster_labels <- as.character(Idents(merged_seurat))  # 클러스터 레이블을 문자 벡터로 변환

# Slingshot을 이용한 trajectory 분석 수행
slingshot_obj <- slingshot(umap_coords, clusterLabels = cluster_labels, start.clus = "Mo2")

# trajectory 경로 시각화 및 PNG 파일 저장
png("Trajectory_from_Mo2.png", width = 1200, height = 800, res = 150, bg = "white")
plot(slingshot_obj, col = rainbow(length(unique(cluster_labels))), type = 'lineages', lwd = 3)
points(umap_coords[, 1], umap_coords[, 2], pch = 16, col = alpha(rainbow(length(unique(cluster_labels)))[as.factor(cluster_labels)], 0.5))
dev.off()

# 각 세포의 pseudotime 값 추출
pseudotime_values <- slingPseudotime(slingshot_obj)

# 각 클러스터별 평균 의사시간 계산
pseudotime_df <- data.frame(
  Pseudotime = pseudotime_values[, 1],
  Cluster = cluster_labels
)

# 각 클러스터별 의사시간 값의 박스플롯 생성 및 PNG 파일 저장
png("Pseudotime_by_Cluster.png", width = 1200, height = 800, res = 150, bg = "white")
ggplot(pseudotime_df, aes(x = Cluster, y = Pseudotime, fill = Cluster)) +
  geom_boxplot() +
  theme_minimal() +
  ggtitle("Pseudotime by Cluster") +
  ylab("Pseudotime Value") +
  xlab("Cluster")
dev.off()
