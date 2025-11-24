library(data.table)

BED_COLUMNS <- c("seqnames", "start", "end", "name", "score", "strand")
NARROWPEAK_COLUMNS <- c(BED_COLUMNS, "signal_value", "pvalue", "qvalue", "summit")
BEDPE_COLUMNS <- c("chr1", "start1", "end1", "chr2", "start2", "end2", 
                   "name", "score", "strand1", "strand2")

loadList <- function(filepath) {
    return(fread(filepath, header = FALSE)$V1)
}

saveList <- function(lst, filepath) {
    fwrite(data.table(lst), filepath, col.names = FALSE)
}

loadBed<- function(filepath, select = NULL, format = NULL) {
    dt <- fread(filepath, select = select)
    n_column <- ncol(dt)
    if (n_column %in% c(3, 4, 6)) {
        colnames(dt) <- BED_COLUMNS[seq_len(n_column)]
    } else {
        if (n_column == 10) {
            colnames(dt) <- NARROWPEAK_COLUMNS
        } else {
            print(sprintf("Error: Unrecoginzed BED format with %d columns.", n_column))
            print(head(dt))
        }
    }
    return(dt)
}

saveBed <- function(dt, filepath) {
    dt$start <- as.integer(dt$start)
    dt$end <- as.integer(dt$end)
    fwrite(dt, filepath, sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)
}

loadBdg <- function(filepath, score_name = "score") {
    dt <- fread(filepath, col.names = c(BED_COLUMNS[1:3], score_name))
    return(dt)
}

saveBdg <- function(dt, filepath) {
    dt$start <- as.integer(dt$start)
    dt$end <- as.integer(dt$end)
    fwrite(dt, filepath, sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)
}

loadBigAverageBedResults <- function(filepath, score_column = "mean0") {
    # Difference between mean0 and mean:
    # mean0 - average over bases with non-covered bases counting as zeroes
    # mean - average over just covered bases
    dt <- fread(filepath,
                col.names = c("name", "size", "covered", "sum", "mean0", "mean"))
    if (score_column == "all") {
        return(dt)
    } else {
        if (score_column %in% colnames(dt)) {
            output_dt = dt[, .SD, .SDcols = c("name", score_column)]
            colnames(output_dt) <- c("name", "score")
            return(output_dt)
        } else {
            print("Error: Invalid score_column. Can be only selected from {sum, mean0, mean, all}")
        }
    }
}

loadGTF <- function(filepath) {
    gtf <- rtracklayer::import(filepath, format = "gtf")
    gtf_df <- as.data.table(gtf)
    return(gtf_df)
}

loadBedpe <- function(filepath, header = "auto", 
                      select = NULL, skip = 0) {
    dt <- fread(filepath, header = header, select = select,
                skip = skip)
    n_column <- ncol(dt)
    if (n_column <= 10) {
        colnames(dt) <- BEDPE_COLUMNS[1:ncol(dt)]
    } else {
        print(sprintf("Error: Unrecoginzed BEDPE format with %d columns.", n_column))
    }
    return(dt)
}
saveBedpe <- function(dt, filepath, header_line = NULL) {
    dt$start1 <- as.integer(dt$start1)
    dt$end1 <- as.integer(dt$end1)
    dt$start2 <- as.integer(dt$start2)
    dt$end2 <- as.integer(dt$end2)
    
    if (is.null(header_line)) {
        fwrite(dt, filepath, sep = "\t", col.names = FALSE, quote = FALSE)
    } else {
        fwrite(data.frame(header_line), filepath, col.names = FALSE, quote = FALSE)
        fwrite(dt, filepath, col.names = FALSE, sep = "\t", quote = FALSE, append = TRUE)
    }
}

saveMatrix <- function(mat, filepath, row.names = NULL) {
    if (is.null(row.names))
        output_df <- data.table(mat)
    else{
        output_df <- data.table(mat, keep.rownames = TRUE)
        setnames(output_df, 'rn', row.names)
    }
    fwrite(output_df, filepath, sep = "\t")
}

loadChromSizes <- function(filepath) {
    dt <- fread(filepath, header = FALSE,
          col.names = c("seqnames", "seqsize"))
    return(dt)
}

