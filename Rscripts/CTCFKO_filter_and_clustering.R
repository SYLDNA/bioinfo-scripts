source("scripts/src/init.R")

# ----- Create Seurat object -----
# Load metadata output by HiRES
metadata <- fread("results/1_run_hires/combine_all_qc.tsv")
metadata$treatment <- factor(metadata$treatment, levels = names(palette_treatment))

# Attach batch information
batch_info <- rep(c("batch1", "batch2", "batch3"), each = 4)
names(batch_info) <- LETTERS[c(1:8, 16:19)]
metadata$batch <- unname(batch_info[metadata$plate])

# Define M-phase cells
loadContactDecayMatrix <- function(filepath) {
    matrix <- fread(filepath) %>%
        data.frame(row.names = 1) %>% as.matrix()
    return(matrix)
}
percentNearBand <- function(count_matrix) {
    # % near - percentage of contacts in bins 38-89 out of all valid bins
    near_band <- apply(count_matrix[38:89, ], 2, sum) 
    total_valid <- apply(count_matrix[38:142, ], 2, sum) 
    percent <- near_band / total_valid * 100
}
percentMitoticBand <- function(count_matrix) {
    # % near - percentage of contacts in bins 38-89 out of all valid bins
    mitotic_band <- apply(count_matrix[90:109, ], 2, sum) 
    total_valid <- apply(count_matrix[38:142, ], 2, sum) 
    percent <- mitotic_band / total_valid * 100
}
decay_matrix <- loadContactDecayMatrix("results/2_qc/distance_decay_contact_freq_matrix.tsv")
metadata$percent_near_band <- percentNearBand(decay_matrix)
metadata$percent_mitotic_band <- percentMitoticBand(decay_matrix)
metadata <- mutate(metadata,
    is_postM = (percent_mitotic_band >= 30) & (percent_near_band <= 50),
    is_preM = (percent_near_band > 50) & (percent_near_band + 1.5 * percent_mitotic_band > 100)
)

# # Load RMSD
# rmsd_df <- 

# Load RNA count matrix
count_matrix <- fread("results/1_run_hires/counts.gene.total.format.tsv")
count_matrix <- data.frame(count_matrix, row.names = 1) %>% as.matrix()

# Create Seurat object
metadata <- as.data.frame(metadata)
rownames(metadata) <- metadata$cell_name
count_matrix <- count_matrix[, rownames(metadata)]
scd <- CreateSeuratObject(
    counts = count_matrix,
    meta.data = metadata
)

# Calculate %mitochodria RNA 
scd[["percent.mt"]] <- PercentageFeatureSet(scd, pattern = "^mt-")

# Filter cells
scd <- subset(scd, subset = nFeature_RNA >= 500 &
                            percent.mt<= 5 &
                            clean_contacts >= 100000 & 
                            long_range_ratio >= 0.4 &
                            clean_contacts_per_G >= 20000 &
                            plate != "A" &
                            clean_contacts < 550000 &
                            is_postM == FALSE & is_preM == FALSE)

# ----- Cluster by RNA ----------
scd <- NormalizeData(scd, normalization.method = "LogNormalize", scale.factor = 10000)
scd <- FindVariableFeatures(scd, selection.method = "vst", nfeatures = 2000)
scd <- ScaleData(scd, vars.to.regress = "batch", features = rownames(scd))
scd <- RunPCA(scd, features = VariableFeatures(scd), npcs = 30)

n_dim <- 30
scd <- FindNeighbors(scd, dims = 1:n_dim)
scd <- RunUMAP(scd, dims = 1:n_dim, return.model = T)

res <- 0.5
scd <- FindClusters(scd, res = res)

# RNA UMAP, colored by treatment
p <- DimPlot(scd, reduction = "umap", group.by = "treatment",
             pt.size = 0, cols = c(palette_treatment)) +
        customizedTheme() +
        labs(title = "")
ggsave("charts/2_qc/RNA_UMAP_668cells_30dims_byTreatment.pdf", p,
       width = 57, height = 40, units = "mm", create.dir = TRUE)

# RNA UMAP, colored by Seurat RNA cluster
scd$RNA_cluster <- paste0("C", scd$seurat_clusters)
p <- DimPlot(scd, reduction = "umap", group.by = "RNA_cluster",
             pt.size = 0, cols = c(palette_RNA_cluster)) +
        customizedTheme() +
        labs(title = "")
ggsave("charts/2_qc/RNA_UMAP_668cells_30dims_res0.5_bySeuratCluster.pdf", p,
       width = 57, height = 40, units = "mm", create.dir = TRUE)


# ----- Save metadata as supplementary tables ----------
# colnames(scd@meta.data)
# final_meta_table <- scd@meta.data %>% select(
#     cell_name, batch,
#     raw_reads, RNA_reads, DNA_reads,
#     nFeature_RNA, nCount_RNA,
#     raw_contacts, clean_contacts, phased_clean_contacts,
#     percent_near_band, percent_mitotic_band,
# )
