library(data.table)
library(dplyr)
library(ggplot2)
library(bedtoolsr)
library(optparse)

options(bedtools.path = "~/miniconda3/envs/conda-r/bin/")
source("/storage/sunhaolun/scripts/Rscripts/bioIO.R")

# args <- list(
#     input_dir = "tmp/HiRES_260_brain_Ex_pooled_eigen/100kb",
#     gc_content_file = "results/gc_content/mm10_bins_100kb.gc_content.bedgraph",
#     output_bdg_file = "results/compartments/bedgraph/HiRES_260_brain_Ex.compartment_score.100k.bedgraph",
#     output_compartment = "results/compartments/domains/HiRES_260_brain_Ex.ab_compartment.100k.domain.bed",
#     output_chart_prefix = "charts/GC_content/HiRES_260_brain_Ex_pooled"
# )

option_list <- list(
	make_option("--input-dir", type = "character", dest = "input_dir", default = NULL, 
                help  = "Input directory that contain eigen vector of each chromosome."),
    make_option("--gc-content", type = "character", dest = "gc_content_file", default = NULL,
                help = "The GC content file in bedgraph format."),
    make_option("--output-bdg", type = "character", dest = "output_bdg_file", default = NULL,
                help = "Output bedgraph file that contain compartment score of each bin."),
    make_option("--output-bed", type = "character", dest = "output_bed_file", default = NULL,
                help = "Output A/B compartment domain file."),
    make_option("--output-chart-prefix", type = "character", dest = "output_chart_prefix", default = NULL,
                help = "Output prefix of GC content charts.")
)
args <- parse_args(OptionParser(option_list = option_list))


# Load GC content file
gc_content_df <- loadBdg(filepath = args$gc_content_file, score_name = "gc_content")

# Process eigen vector from each chromosome
eigen_files <- list.files(args$input_dir)
all_bins <- lapply(eigen_files, function(filename) {
    chrom <- gsub(".txt", "", filename)
    print(chrom)
    eigen_vector <- fread(paste0(args$input_dir, "/", filename))$V1
    bins_on_chr <- gc_content_df %>% filter(seqnames == chrom)
    bins_on_chr$eigen_vector <- eigen_vector
    bins_on_chr$is_positive <- eigen_vector > 0
    
    # Change sign of eigenvector based on GC content
    # so that postive compartment scores always correspond to 
    # compartment A (higher GC content)
    gc_pos <- bins_on_chr %>% filter(is_positive == TRUE) %>% pull(gc_content) %>% median()
    gc_neg <- bins_on_chr %>% filter(is_positive == FALSE) %>% pull(gc_content) %>% median()
    if (gc_pos > gc_neg) {
        bins_on_chr$compartment_score <- bins_on_chr$eigen_vector
    } else {
        bins_on_chr$compartment_score <- (-bins_on_chr$eigen_vector)
    }
    return(bins_on_chr)
}) %>% rbindlist()


# Plot GC contents
all_bins_rmna <- filter(all_bins, !is.na(eigen_vector))

# ... Group by the sign of eigen vector
p <- ggplot(all_bins_rmna, aes(x = is_positive, y = gc_content)) +
    geom_boxplot() +
    ggthemes::theme_few() +
    facet_wrap(~seqnames, scales = "free_y")

ggsave(paste0(args$output_chart_prefix, "_GC_content.by_eigen.png"), p,
       create.dir = TRUE)

# ... Group by the sign of compartment score
p <- ggplot(all_bins_rmna, aes(x = compartment_score > 0, y = gc_content)) +
    geom_boxplot() +
    ggthemes::theme_few() +
    facet_wrap(~seqnames, scales = "free_y")
ggsave(paste0(args$output_chart_prefix, "_GC_content.by_compartment.png"), p,
       create.dir = TRUE)

# Save compartment score as bedgraph
bdg_df <- all_bins_rmna[, .(seqnames, start, end, compartment_score)]
fwrite(bdg_df, args$output_bdg_file, sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)

# Save A/B compartment domains
comp_a_bins <- filter(all_bins_rmna, compartment_score > 0)
comp_a_domains <- bt.merge(comp_a_bins)
comp_a_domains$compartment <- "A"

comp_b_bins <- filter(all_bins_rmna, compartment_score < 0)
comp_b_domains <- bt.merge(comp_b_bins)
comp_b_domains$compartment <- "B"

all_domains <- bind_rows(comp_a_domains, comp_b_domains)
all_domains <- bt.sort(all_domains)

fwrite(all_domains, args$output_bed_file, sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)