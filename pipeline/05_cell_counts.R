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

# 파일 업로드 크기 제한 설정 (3GB)
options(shiny.maxRequestSize = 3000 * 1024^2)

# 필요한 라이브러리 로드
library(shiny)
library(Seurat)
library(clusterProfiler)
library(org.Mm.eg.db)
library(ggplot2)
library(dplyr)
library(data.table)
library(Matrix)

# Shiny UI
ui <- fluidPage(
  titlePanel("Seurat 및 GO 분석 통합 웹 애플리케이션"),
  
  sidebarLayout(
    sidebarPanel(
      fileInput("counts_file", "Counts 파일 업로드", accept = c(".csv")),
      fileInput("metadata_file", "Metadata 파일 업로드", accept = c(".csv")),
      textInput("gene_to_plot", "시각화할 유전자 입력", value = "Il1b"),
      uiOutput("subcelltype_selector"), # 선택 가능한 sub.celltype UI
      textInput("go_keywords", "GO 필터링 키워드 (콤마로 구분)", value = "immune,inflammatory"),
      actionButton("analyze", "분석 시작"),
      downloadButton("download_go", "GO 분석 결과 다운로드")
    ),
    
    mainPanel(
      tabsetPanel(
        tabPanel("UMAP 클러스터링", plotOutput("umap_plot")),
        tabPanel("유전자 발현량", plotOutput("gene_expression_plot")),
        tabPanel("GO 분석", plotOutput("go_plot")),
        tabPanel("세포 수 변화", plotOutput("cell_count_plot")) # 세포 수 변화 그래프
      )
    )
  )
)

# Shiny Server
server <- function(input, output, session) {
  seurat_obj <- reactiveVal()
  
  observeEvent(input$analyze, {
    req(input$counts_file, input$metadata_file)
    
    # 데이터 로드 (data.table 및 sparseMatrix 사용)
    counts <- fread(input$counts_file$datapath)
    metadata <- fread(input$metadata_file$datapath)
    
    setDF(counts)
    setDF(metadata)
    rownames(counts) <- counts$V1
    rownames(metadata) <- metadata$V1
    counts$V1 <- NULL
    metadata$V1 <- NULL
    
    counts <- as.matrix(counts)
    counts <- as(counts, "sparseMatrix")
    
    # Seurat 객체 생성 및 전처리
    obj <- CreateSeuratObject(counts = counts, meta.data = metadata, min.cells = 3, min.features = 200)
    obj <- NormalizeData(obj)
    obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = 3000)
    obj <- ScaleData(obj)
    obj <- RunPCA(obj)
    obj <- RunUMAP(obj, dims = 1:30)
    obj <- FindNeighbors(obj, dims = 1:30)
    obj <- FindClusters(obj)
    
    # sub.celltype에 따라 클러스터 설정
    obj$cluster <- obj$sub.celltype
    Idents(obj) <- "cluster"
    seurat_obj(obj) # Seurat 객체 저장
    
    # UMAP 클러스터링 플롯
    output$umap_plot <- renderPlot({
      DimPlot(obj, group.by = "sub.celltype", label = TRUE) +
        ggtitle("UMAP 클러스터링 (sub.celltype)") +
        theme_minimal()
    })
    
    # sub.celltype 선택 UI 업데이트
    updateSelectInput(session, "selected_subcelltype", 
                      choices = unique(obj$sub.celltype), 
                      selected = unique(obj$sub.celltype)[1])
  })
  
  # sub.celltype 선택 UI
  output$subcelltype_selector <- renderUI({
    req(seurat_obj())
    selectInput("selected_subcelltype", "GO 분석할 sub.celltype 선택",
                choices = unique(seurat_obj()$sub.celltype))
  })
  
  # 유전자 발현량 플롯
  output$gene_expression_plot <- renderPlot({
    req(seurat_obj())
    FeaturePlot(seurat_obj(), features = input$gene_to_plot) +
      ggtitle(paste("발현량:", input$gene_to_plot)) +
      scale_color_gradient(low = "lightgrey", high = "blue") +
      theme_minimal()
  })
  
  # GO 분석
  output$go_plot <- renderPlot({
    req(seurat_obj(), input$selected_subcelltype)
    obj <- seurat_obj()
    
    # 선택된 sub.celltype에 해당하는 마커 유전자 추출
    markers <- FindMarkers(obj, ident.1 = input$selected_subcelltype, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
    cluster_genes <- rownames(markers)
    
    # 유전자 심볼을 Entrez ID로 변환
    entrez_ids <- bitr(cluster_genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Mm.eg.db)
    entrez_ids <- na.omit(entrez_ids)
    
    # GO 분석 수행
    go_result <- enrichGO(gene = entrez_ids$ENTREZID,
                          OrgDb = org.Mm.eg.db,
                          keyType = "ENTREZID",
                          ont = "BP",
                          pAdjustMethod = "BH",
                          pvalueCutoff = 0.05,
                          qvalueCutoff = 0.05)
    
    # 필터링된 GO 결과 시각화
    if (!is.null(go_result) && nrow(go_result) > 0) {
      selected_keywords <- unlist(strsplit(input$go_keywords, ","))
      filtered_go <- go_result %>%
        filter(grepl(paste(selected_keywords, collapse = "|"), Description, ignore.case = TRUE))
      
      dotplot(filtered_go, showCategory = 10) +
        ggtitle(paste("GO 분석 결과 (sub.celltype:", input$selected_subcelltype, ")")) +
        theme_minimal()
    } else {
      ggplot() +
        ggtitle("선택된 sub.celltype에 대한 유효한 GO 결과가 없습니다.") +
        theme_void()
    }
  })
  
  # 세포 수 변화 그래프
  output$cell_count_plot <- renderPlot({
    req(seurat_obj())
    obj <- seurat_obj()
    
    # 각 sub.celltype 및 treatment에 따른 세포 수 계산
    cell_counts <- table(obj$sub.celltype, obj$treatment)
    df_cell_counts <- as.data.frame(cell_counts)
    colnames(df_cell_counts) <- c("SubCellType", "Treatment", "Count")
    
    # Treatment 순서 설정
    df_cell_counts$Treatment <- factor(df_cell_counts$Treatment, levels = c("Sham", "D02", "D14"))
    
    # 막대 그래프 생성
    ggplot(df_cell_counts, aes(x = Treatment, y = Count, fill = SubCellType)) +
      geom_bar(stat = "identity", position = "dodge") +
      ggtitle("Treatment별 SubCell Type 세포 수 변화") +
      ylab("Number of Cells") +
      xlab("Treatment Condition") +
      scale_fill_npg() +
      theme_minimal()
  })
}

# Shiny 앱 실행
shinyApp(ui = ui, server = server)

