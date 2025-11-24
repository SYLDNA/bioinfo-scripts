# source("/storage/sunhaolun/scripts/Rscripts/init.R")
library(Seurat)

countSeurat <- function(scd) {
  print(paste0("Number of cells: ", length(colnames(scd))))
}

rmDoublet <- function(scd, db_meta) {
  DF_class <- read_tsv(db_meta) %>%
    as.data.frame() %>%
    column_to_rownames(var="cell_barcode") %>%
    select(DF_classification)
  scd <- AddMetaData(scd, metadata=DF_class)
  scd <- subset(scd, subset = DF_classification == "Singlet")
  return(scd)
}

preProc <- function(scd, nfeatures = 2000, npcs = 100) {
  scd <- scd %>%
    NormalizeData(normalization.method = "LogNormalize") %>%
    FindVariableFeatures(selection.method = "vst", nfeatures = nfeatures) %>%
    ScaleData()
  scd <- RunPCA(scd, features = VariableFeatures(object = scd), npcs = npcs)
  return(scd)
}

dimReduc <- function(scd, dims = 20, res = 0.5) {
  scd <- scd %>% 
    FindNeighbors(dims = 1:dims) %>%
    FindClusters(resolution = res, algorithm = 1) %>% # original Louvain algorithm
    RunUMAP(dims = 1:dims)
  return(scd)
}

tryRes <- function(scd, chart_out) {
  plist <- list()
  for (res in seq(0.5, 2.0, by = 0.1)) {
    scd <- FindClusters(scd, resolution = res, algorithm = 1)
    p <- DimPlot(scd, reduction = "umap", group.by = paste0("RNA_snn_res.", res))
    plist[[length(plist) + 1]] <- p
  }
  p <- wrap_plots(plist, ncol = 4)
  ggsave(chart_out, p, width = 20, height = 16)
}

findPosMarker <- function(scd, file_out, group_by = "ident") {
  scd_markers <- FindAllMarkers(scd, only.pos = TRUE, group.by = group_by)
  scd_markers_up <- scd_markers %>%
      group_by(cluster) %>%
      filter(avg_log2FC > 1 & p_val_adj < 0.05)
  write_tsv(scd_markers_up, file_out)
}

plotMetaUmap <- function(scd, chart_out, feature) {
  umap_df <- data.frame(
    Embeddings(scd, "umap")[, 1:2],
    val = scd@meta.data[[feature]]
  )
  colnames(umap_df)[1:2] <- c("UMAP_1", "UMAP_2")
  
  p <- ggplot(umap_df, aes(x = UMAP_1, y = UMAP_2, color = val)) +
    geom_point(size = 0.5) +
    scale_color_viridis_c() +
    theme_bw() +
    labs(color = feature)
  
  ggsave(chart_out, plot = p, width = 6, height = 5)
}

plotQCVln <- function(scd, chart_out, ident = "sample", features = c("nCount_RNA", "nFeature_RNA"), logscale = FALSE) {
  Idents(scd) <- ident
  if (logscale) {
    plist <- lapply(features, function(f) {
      VlnPlot(scd, features = f, pt.size = 0) + scale_y_log10()
    })
    p <- wrap_plots(plist, ncol = length(features))
  } else {
    plist <- lapply(features, function(f) {
      VlnPlot(scd, features = f, pt.size = 0)
    })
    p <- wrap_plots(plist, ncol = length(features))
  }
  ggsave(chart_out, plot = p, width = 6 * length(features), height = 5)
}

plotCluster <- function(scd, chart_out, group_by1 = NULL, group_by2) {
  p1 <- DimPlot(object = scd, reduction = "umap", group.by = group_by1)
  p2 <- DimPlot(object = scd, reduction = "umap", group.by = group_by2)
  p <- p1 | p2
  ggsave(chart_out, plot = p, width = 12, height = 5)
}

plotFeatures <- function(scd, chart_out, features, slot = "data") {
  ncol <- ceiling(sqrt(length(features)))
  nrow <- floor(sqrt(length(features)))
  p <- FeaturePlot(scd, features = features, ncol = ncol, slot = slot)
  ggsave(chart_out, p, width = 5 * ncol, height = 4.5 * nrow)
}