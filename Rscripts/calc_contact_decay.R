source("/storage/sunhaolun/scripts/Rscripts/init.R")
library(optparse)

option_list <- list(
    make_option(c("-i", "--input-dir"), dest = "input_dir", type = "character", default = NULL, 
                help = "Directory of input contact pairs."),
    make_option(c("-o", "--output-file"), dest = "output_file", type = "character", 
                help = "Output file path."),
    make_option("--n-bin", dest = "n_bin", type = "integer", default = 143,
                help = "Max bin id (Default: 143)."),
    make_option("--min-contact", dest = "min_contact", type = "integer", default = 1000,
                help = "Minimum contact number required. Cells with less contacts will be ignored. (Default: 1000)")
)
args <- parse_args(OptionParser(option_list = option_list))

# Calculate bin edges
bin_edges <- c(0, 1000 * (2**0.125) ** (seq(2, (args$n_bin + 1)) - 2))
whichBin <- function(x, bin_edges) {
    return(which.max(bin_edges >= x) - 1)
}

# Calculate contact decay profile
calcContactDecay <- function(filename) {
    print(filename)
    # Load clean contact file
    filepath <- file.path(args$input_dir, filename)
    contact_df <- read_tsv(filepath, show_col_types = FALSE)

    n_contact <- nrow(contact_df)
    if (n_contact < args$min_contact) {
        return(NULL)
    }
    
    # Calculate distance for each contact
    contact_df <- filter(contact_df, chrom1 == chrom2)
    contact_df$dist <- contact_df$pos2 - contact_df$pos1

    # Assign each number to the corresponding bin
    contact_df$bin <- sapply(contact_df$dist, function(x)whichBin(x, bin_edges))

    # Calculate the contact frequency in each bin
    count_df <- contact_df %>% group_by(bin) %>% dplyr::count()
    count_df$cell_name <- gsub(".txt.gz$", "", filename)
    return(count_df)
}

files <- list.files(args$input_dir)

# Calculate distance decay contact frequency for each single cell
combined_decay_df <- lapply(files, calcContactDecay) %>% rbindlist()
print("Number of successful cells:")
combined_decay_df$cell_name %>% unique() %>% length()

# Combine decay profile for all successful cells into one matrix
count_matrix <- dcast(combined_decay_df, bin ~ cell_name, value.var = "n", fill = 0)
fwrite(count_matrix, args$output_file, sep = "\t")
