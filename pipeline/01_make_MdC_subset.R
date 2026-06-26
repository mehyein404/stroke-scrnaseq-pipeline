# 필요한 라이브러리 로드
library(dplyr)

# 파일 경로 및 목록 설정
data_dir <- "/Users/youhyein/Desktop/융설 3 /bioinformatics/GSE225948_Y_BRAIN/data"
all_files <- list.files(path = data_dir, full.names = TRUE, ignore.case = TRUE)

# _counts.csv 파일과 _metadata.csv 파일로 구분
counts_files <- grep("_counts.csv", all_files, value = TRUE)
metadata_files <- grep("_metadata.csv", all_files, value = TRUE)

# 필터링된 MdC 데이터 병합을 위한 리스트 초기화
all_filtered_counts <- list()
all_filtered_metadata <- list()

# 각 파일을 읽고 MdC 데이터 필터링
for (i in seq_along(counts_files)) {
  counts_file <- counts_files[i]
  metadata_file <- gsub("_counts.csv", "_metadata.csv", counts_file)

  # 메타데이터 파일이 실제로 존재하는지 확인
  if (!(metadata_file %in% metadata_files)) {
    cat("Metadata file not found for counts file:", counts_file, "\n")
    next
  }

  # Counts 데이터와 메타데이터 불러오기
  cat("Processing file:", counts_file, "\n")
  
  counts_data <- read.csv(counts_file, header = TRUE, row.names = 1, check.names = FALSE)
  metadata <- read.csv(metadata_file, header = TRUE, row.names = 1)

  # 'parent' 열에서 'MdC'인 샘플만 필터링
  if ("MdC" %in% metadata$parent) {
    mdc_samples <- rownames(metadata[metadata$parent == "MdC", ])
    common_samples <- intersect(mdc_samples, colnames(counts_data))

    if (length(common_samples) == 0) {
      cat("No common samples found for MdC in file:", counts_file, "\n")
      next
    }

    # 공통된 샘플로 데이터 필터링 및 정렬
    filtered_counts <- counts_data[, common_samples, drop = FALSE]
    filtered_metadata <- metadata[common_samples, , drop = FALSE]

    # 행 이름을 열로 변환
    filtered_counts$gene <- rownames(filtered_counts)

    # 필터링된 데이터를 병합 리스트에 추가
    all_filtered_counts[[length(all_filtered_counts) + 1]] <- as.data.frame(filtered_counts)
    all_filtered_metadata[[length(all_filtered_metadata) + 1]] <- filtered_metadata
  } else {
    cat("No 'MdC' samples found in metadata for file:", metadata_file, "\n")
  }
}

# 병합된 데이터 만들기
if (length(all_filtered_counts) > 0) {
  # 모든 counts 데이터를 full_join으로 병합 (유전자 이름 기준으로 병합)
  library(dplyr)
  final_counts <- Reduce(function(x, y) full_join(x, y, by = "gene"), all_filtered_counts)

  # 행 이름을 다시 설정 (유전자 이름)
  rownames(final_counts) <- final_counts$gene
  final_counts$gene <- NULL

  # 모든 NA 값을 0으로 대체
  final_counts[is.na(final_counts)] <- 0

  # 메타데이터 병합
  final_metadata <- do.call(rbind, all_filtered_metadata)
  
  # 최종 병합된 데이터를 RDS와 CSV 파일로 저장
  saveRDS(list(counts = final_counts, metadata = final_metadata), file = "brain_MdC_merged_data.rds")
  write.csv(final_counts, file = "young_brain_MdC_merged_counts.csv", row.names = TRUE)
  write.csv(final_metadata, file = "young_brain_MdC_merged_metadata.csv", row.names = TRUE)

  cat("Merged MdC data saved as RDS and CSV files.\n")
} else {
  cat("No valid MdC samples found across all files.\n")
}
