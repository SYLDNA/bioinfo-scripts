source("scripts/src/init.R")
source("scripts/src/RNA.R")

# Load Seurat object
scd <- readRDS("results/HiRES_668cells_rmBatch_30dims_res05.rds")

# Create pseudo-bulk count matrix, using per plate as one sample
createPseudoBulkCountMtx <- function (scd, sample_column = 'plate') {
    # Extract the raw counts matrix
    count_mtx <- GetAssayData(scd, layer = "counts")
    
    # Grab the pseudo- sample information
    sample_info <- scd@meta.data[[sample_column]]
   
    # Aggregate counts by sample using the Matrix package 
    # for sparse matrices
    all_samples <- unique(sample_info)
    pseu_bulk_mtx <- sapply(all_samples, function(sample) {
        rowSums(count_mtx[, sample_info == sample])
    })
    pseu_bulk_mtx <- as.matrix(pseu_bulk_mtx)
    return(pseu_bulk_mtx)
}
pseu_bulk_mtx <- createPseudoBulkCountMtx(scd, sample_column = "plate")

# Create DEseq object
sample_meta_df <- scd@meta.data %>% dplyr::select(plate, treatment, batch) %>% unique()
rownames(sample_meta_df) <- sample_meta_df$plate
all(colnames(pseu_bulk_mtx) == rownames(sample_meta_df)) # Check
dds <- DESeqDataSetFromMatrix(
    countData = round(pseu_bulk_mtx, 0),
    colData = sample_meta_df,
    design = ~ treatment + batch
)
dds <- DESeq(dds)

# Plot PCA
mtx <- assay(vst(dds, blind = TRUE))
pca <- PCA(mtx, coldata = colData(dds))
p <- ggplot(pca$data, aes(x = PC1, y = PC2)) +
    geom_point(aes(color = treatment), size = 1.5) +
    # ggrepel::geom_text_repel(aes(label = plate), size = 2, color = "gray20") +
    scale_color_manual(values = palette_treatment) +
    labs(
        x = sprintf("PC1 (%.1f%%)", pca$variance[1] * 100), 
        y = sprintf("PC2 (%.1f%%)", pca$variance[2] * 100), 
    ) +
    customizedTheme()

ggsave("charts/3_pseudobulk_rnaseq/pseudo_bulk_PCA.pdf", p,
       width = 70, height = 45, units = "mm")

# Identify DEGs
dir.create("results/3_pseudobulk_rnaseq/DESeq2", recursive = TRUE)
result_df <- comparison(dds, cond = "treatment", "IAA", "DMSO")
fwrite(result_df, "results/3_pseudobulk_rnaseq/DESeq2/DMSO_vs_IAA_comparison.tsv", sep = "\t")

# Plot volcano
source("scripts/src/RNA.R")
highlight_df <- filter(result_df, (signif_type != "n.s.") & -log10(padj) > 14)
p <- plotVolcano(result_df, highlight_df, xlim = c(-4, 4)) 
# ggsave("charts/3_pseudobulk_rnaseq/DESeq2/volcano_plot.png", p, 
#        width = 75, height = 45, units = "mm")
ggsave("charts/3_pseudobulk_rnaseq/DESeq2/volcano_plot.pdf", p, 
       width = 75, height = 45, units = "mm")
