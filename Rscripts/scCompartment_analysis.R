source("/storage/sunhaolun/scripts/Rscripts/init.R")
library(rtracklayer)
library(GenomicRanges)
library(Seurat)
library(irlba)

# Define gene sets and corresponding bins
gene2bin <- function(gtf, res, gene_list){
  filtered_genes <- gtf %>%
    filter(gene_name %in% gene_list) %>%
    mutate(midpoint = round((start + end) / 2)) %>%
    select(gene_id, gene_name, seqnames, start, end, strand, midpoint)
  bin_list <- filtered_genes %>%
    mutate(bin = paste0(seqnames, "-",
                        format(floor(midpoint / !!res) * !!res, scientific = FALSE, trim = TRUE), "-",
                        format(floor(midpoint / !!res + 1) * !!res, scientific = FALSE, trim = TRUE))) %>%
    select(gene_id, gene_name, bin)
  return(bin_list)
}

readGtf <- function(gtf_file, type = "gene") {
  gtf <- import(gtf_file)
  gene_gtf <- gtf[gtf$type == type]
  gene_gtf <- as.data.frame(gene_gtf)
  return(gene_gtf)
}

gene2scAB <- function(bin_list, scAB_mtx) {
  selected_bins <- intersect(bin_list$bin, rownames(scAB_mtx))
  if (length(selected_bins) > 0) {
    module_score <- Matrix::colMeans(scAB_mtx[selected_bins, , drop = FALSE])
    return(module_score)
  } else {
    warning("No valid bins in scCompartment matrix.")
  }
}

scAB_PCA <-function(seurat_obj, dim=64){
  DefaultAssay(seurat_obj) <- "scCompartment"
  mat <- GetAssayData(seurat_obj, assay = "scCompartment", layer = "counts")
  mat <- as.matrix(mat)
  colnames(mat) <- colnames(seurat_obj) 
  rownames(mat) <- rownames(seurat_obj) 
  mat_t <- t(mat)

  pca_res <- prcomp_irlba(mat_t, n = dim)

  rownames(pca_res$x) <- colnames(seurat_obj)
  head(pca_res$x)

  pca_dimred <- CreateDimReducObject(
    embeddings = pca_res$x,
    key = "scABPCA_",
    assay = "scCompartment"
  )
  seurat_obj[["scAB_PCA"]] <- pca_dimred
  return(seurat_obj)
}

runUMAP_plot <- function(seurat_obj, reduc_name, key_name, dim=64, out_dir){
  # reduc_name should only include alphanumeric characters
  seurat_obj <- RunUMAP(seurat_obj, 
                        reduction = reduc_name, 
                        dims = 1:dim, 
                        n.neighbors = 25, 
                        seed.use = 0)
  umap_reduc_name <- paste0(reduc_name, "_UMAP")
  # print(umap_reduc_name)
  seurat_obj@reductions[[umap_reduc_name]] <- seurat_obj@reductions[["umap"]]
  seurat_obj@reductions[[umap_reduc_name]]@key <- key_name
  colnames(seurat_obj@reductions[[umap_reduc_name]]@cell.embeddings) <- c(glue("{key_name}1"), glue("{key_name}2"))
  # colnames(seurat_obj@reductions[[umap_reduc_name]]@cell.embeddings) <- c("UMAP_1", "UMAP_2")
  seurat_obj@reductions[["umap"]] <- NULL
  ggsave(out_dir, plot = DimPlot(seurat_obj, reduction = umap_reduc_name))
  return(seurat_obj)
}

read_embed <- function(seurat_obj, embed_file, reduc_name, key_name){
  # embed_file: path to the embedding file from fast-higashi
  embeddings <- read_tsv(embed_file) %>%
    column_to_rownames(var = "cell_name") %>%
    as.matrix()
  seurat_obj[[reduc_name]] <- CreateDimReducObject(embeddings = embeddings,
                                                     key = key_name,
                                                     assay = DefaultAssay(seurat_obj))
  return(seurat_obj)
}