# Run under environment bioinfo

violinPlot <- function(metadata, group, col_name, y_title = col_name) {
    p <- ggplot(metadata, aes(x = !!sym(group), y = !!sym(col_name), fill = !!sym(group))) +
        geom_violin(alpha = 0.5) +
        geom_boxplot(width = 0.1, alpha = 0.7, outlier.shape = NA) +
        geom_jitter(width = 0.1, size = 1, alpha = 0.5) +
        # scale_y_log10() +
        labs(x = NULL, y = y_title) +
        customizedTheme()
    return(p)
}