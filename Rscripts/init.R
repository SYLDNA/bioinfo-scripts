# Data processing
library(dplyr)
library(tidyr)
library(data.table)
library(tibble)
library(forcats)

# visualization
library(ggplot2)

# Others
library(yaml)
library(readr)
library(stringr)
library(glue)
library(magrittr)
library(patchwork)

# Read path recursively from yaml config file
parseYaml <- function(yaml_path) {
  cfg <- read_yaml(yaml_path)

  # Find value corresponding to given keys in x, like x[[key1]][[key2]]
  get_nested <- function(x, keys) {
    for (k in keys) {
      # return null when x is not list or key not found
      if (!is.list(x) || is.null(x[[k]])) return(NULL)
      x <- x[[k]]
    }
    return(x)
  }

  # context is kept unchanged in the whole process, serving as context in get_nested
  resolve <- function(x, context) {
    if (is.list(x)) {
      return(lapply(x, resolve, context = context))
    } else if (is.character(x)) {
      repeat {
        matches <- str_extract_all(x, "\\{[^{}]+\\}")[[1]]
        if (length(matches) == 0) break
        for (m in matches) {
          key_path <- str_remove_all(m, "[\\{\\}]")
          keys <- strsplit(key_path, "\\.")
          value <- get_nested(context, keys)
          # check null
          if (is.null(value)) {
            warning(sprintf("Key {%s} not found in yaml file", key_path))
            value <- ""
          }
          x <- str_replace_all(x, fixed(m), as.character(value))
        }
      }
      return(x)
    } else {
      return(x)
    }
  }

  resolved <- resolve(cfg, cfg)
  return(resolved)
}

# Logging
logMsg <- function(...) {
  cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), ">", ..., "\n")
}

# Customize plot theme
customizedTheme <- function(
  axis_text_size = 6,
  axis_title_size = 6,
  legend_text_size = 6,
  legend_key_size = 0.3
) {
  theme_classic() +
  theme(
    # Blank background
    panel.background = element_blank(),
    plot.background = element_blank(), 
    panel.grid = element_blank(), 
    # Axis and tick
    axis.line = element_line(linewidth = 0.3), 
    axis.ticks = element_line(linewidth = 0.3),  

    # Axis text and title
    axis.text = element_text(size = axis_text_size),
    axis.title = element_text(size = axis_title_size), 

    legend.background = element_rect(fill = NA, color = NA), 
    legend.key = element_rect(fill = NA, color = NA), 
    legend.text = element_text(size = legend_text_size),
    legend.title = element_blank(), 
    legend.key.size = unit(legend_key_size, "cm")
  )
}

# Customize palette
# Red-purple-blue gradient
gradient_palette <- c("#12c2e9", "#c471ed", "#f64f59")

# CTCF-AID treatment
palette_treatment <- c("DMSO" = "#edadc5", "IAA" = "#6cbec3")

# HiRES cell cycle（Liu et al.）
palette_cellcycle <- c(
  "M" = "#e06d43",
  "G0" = "#743683",
  "G1" = "#b49cc6",
  "Early-S" = "#8ccfc1",
  "Mid-S" = "#62bba1",
  "Late-S" = "#4ca97c",
  "G2" = "#3f894d",
  "Unknown" = "gray"
)
