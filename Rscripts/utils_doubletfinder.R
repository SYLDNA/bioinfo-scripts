#!/usr/bin/env Rscript
# ===== DoubletFinder 批处理标准流程（并行，含 UMAP/barplot/BCMVN 的 4x10 拼版 PDF 合集）=====
# 现在支持：.qs/.qsave/.rds 三种格式自动识别加载

suppressPackageStartupMessages({
  library(Seurat); library(DoubletFinder); library(dplyr)
  library(ggplot2); library(readr); library(parallel); library(purrr)
  library(magick); library(qs); library(tools)
})

# ---------- 工具：最后匹配列名 ----------
.last_col <- function(md, pattern){
  hits <- grep(pattern, colnames(md), value = TRUE)
  if (length(hits) == 0) return(NA_character_)
  hits[length(hits)]
}

# ---------- 工具：兼容旧版 magick 的 extent（用 geometry="WxH"） ----------
.extent_wh <- function(imgs, w, h, color = "white", gravity = "center") {
  image_extent(imgs, geometry = sprintf("%dx%d", w, h), color = color, gravity = gravity)
}

# ---------- 工具：把若干PNG按网格拼成一页（不触发字体） ----------
.make_page <- function(files, cols, rows, thumb_w, thumb_h, pad_x, pad_y, fill_blanks = TRUE) {
  imgs <- image_read(files)
  imgs <- image_background(imgs, "white", flatten = TRUE)
  imgs <- image_scale(imgs, paste0(thumb_w, "x", thumb_h, ">"))                      # 等比缩放、不放大
  imgs <- .extent_wh(imgs, thumb_w, thumb_h, color = "white", gravity = "center")     # 居中铺到格
  if (pad_x > 0 || pad_y > 0) {
    imgs <- .extent_wh(imgs, thumb_w + pad_x, thumb_h + pad_y, color = "white", gravity = "center")
  }

  n <- length(imgs)
  target <- cols * rows
  if (fill_blanks && n < target) {
    blank <- image_blank(width = thumb_w + pad_x, height = thumb_h + pad_y, color = "white")
    imgs  <- c(imgs, rep(blank, target - n))
    n <- target
  }

  rows_list <- list()
  n_rows <- ceiling(n / cols)
  for (r in seq_len(n_rows)) {
    s <- (r - 1L) * cols + 1L
    e <- min(r * cols, n)
    row <- image_append(imgs[s:e], stack = FALSE)   # 横向拼
    rows_list[[length(rows_list) + 1L]] <- row
  }
  image_append(do.call(c, rows_list), stack = TRUE) # 纵向拼
}

# ---------- 工具：按指定 pattern 生成 4x10 多页 PDF（返回输出路径或 NULL） ----------
.assemble_tiled_pdf <- function(out_dir, pattern, sids,
                                tile_cols, tile_rows,
                                thumb_w, thumb_h, pad_x, pad_y,
                                fill_blanks_last_page = TRUE,
                                out_basename = "tiled.pdf") {
  png_files <- list.files(out_dir, pattern = pattern, full.names = TRUE)
  if (length(png_files) == 0) {
    message("[!] No images matched: ", pattern, " -> skip PDF.")
    return(NULL)
  }
  # 按 sublibrary 顺序排序（若 sids 提供）
  file_sids <- sub("^(?:umap_by_doubletfinder_|barplot_|bcmvn_)(.*?)\\.png$", "\\1", basename(png_files))
  ord <- if (!missing(sids) && length(sids) > 0) {
    order(match(file_sids, sids, nomatch = length(sids) + seq_along(file_sids)))
  } else {
    order(file_sids, method = "radix")
  }
  png_files <- png_files[ord]

  per_page <- tile_cols * tile_rows
  n_pages  <- ceiling(length(png_files) / per_page)
  pages <- vector("list", n_pages)
  for (pg in seq_len(n_pages)) {
    i1 <- (pg - 1L) * per_page + 1L
    i2 <- min(pg * per_page, length(png_files))
    batch <- png_files[i1:i2]
    fill_blanks <- if (pg < n_pages) TRUE else fill_blanks_last_page
    pages[[pg]] <- .make_page(batch, tile_cols, tile_rows, thumb_w, thumb_h, pad_x, pad_y, fill_blanks)
    gc()
  }
  pdf_out <- file.path(out_dir, out_basename)
  image_write(image_join(pages), path = pdf_out, format = "pdf")
  message("[✓] Tiled PDF -> ", pdf_out)
  pdf_out
}

# ---------- 工具：智能加载 Seurat 对象（支持 .qs/.qsave/.rds） ----------
load_seurat_any <- function(path){
  stopifnot(!is.null(path), file.exists(path))
  ext <- tolower(tools::file_ext(path))
  if (ext %in% c("qs", "qsave")) {
    obj <- qs::qread(path, use_alt_rep = TRUE)
  } else if (ext %in% c("rds")) {
    obj <- readRDS(path)
  } else {
    stop("不支持的文件后缀：", ext, "（仅支持 .qs/.qsave/.rds）")
  }
  obj
}

# ---------- 主函数 ----------
run_doubletfinder_pipeline <- function(
  obj               = NULL,                 # 已在内存中的 Seurat 对象
  seurat_path       = NULL,                 # 新：Seurat 对象路径（.qs 或 .rds）
  out_dir           = "charts_doubletfinder",
  pcs_use           = 1:30,
  pN_use            = 0.25,
  doublet_rate      = 0.10,                 # 估计 doublet 率
  max_cores         = max(1, parallel::detectCores() - 1),
  seed              = 1,                    # 可复现性
  # 4x10 拼版参数（合成 PDF 用）
  tile_cols         = 4L,
  tile_rows         = 10L,
  thumb_w           = 600L,
  thumb_h           = 450L,
  pad_x             = 10L,
  pad_y             = 10L,
  fill_blanks_last_page = TRUE
){
  set.seed(seed)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  # 0) 载入对象（支持 qs/rds）
  if (is.null(obj)) {
    stopifnot(!is.null(seurat_path), file.exists(seurat_path))
    message("[INFO] Loading Seurat object: ", seurat_path)
    obj <- load_seurat_any(seurat_path)
  }
  stopifnot("sublibrary_id" %in% colnames(obj@meta.data))

  # 1) 读取 pK 覆盖表（可选）
  pk_override_path <- file.path(out_dir, "pK_overrides.tsv")
  pk_overrides <- NULL
  if (file.exists(pk_override_path)) {
    message("[INFO] Detected pK override file: ", pk_override_path)
    pk_overrides <- read_tsv(pk_override_path, show_col_types = FALSE) %>%
      select(sublibrary_id, use_pK)
  }

  # 2) 构建 sublib → cells 索引；仅把 cell 名单分发给 worker
  sids <- sort(unique(obj$sublibrary_id))
  cells_by_sid <- split(colnames(obj), obj$sublibrary_id)

  # 3) 单个 sublib 处理函数
  process_one_by_cells <- function(sid, cells_vec){
    tryCatch({
      message("[*] ", sid, " | nCells=", length(cells_vec))
      scdd <- subset(obj, cells = cells_vec)
      if (ncol(scdd) == 0) return(NULL)

      # 如缺 PCA/UMAP 则补齐（已有就跳过）
      if (is.null(scdd@reductions$pca)) {
        scdd <- suppressMessages(FindVariableFeatures(scdd))
        scdd <- suppressMessages(ScaleData(scdd))
        scdd <- suppressMessages(RunPCA(scdd, npcs = max(pcs_use)))
      }
      if (is.null(scdd@reductions$umap)) {
        scdd <- suppressMessages(RunUMAP(scdd, dims = pcs_use))
      }

      # 1) pK 扫描与选择
      sweep.res.list <- paramSweep(scdd, PCs = pcs_use, sct = FALSE)
      sweep.stats    <- summarizeSweep(sweep.res.list, GT = FALSE)
      bcmvn          <- find.pK(sweep.stats)  # data.frame: pK, BCmetric

      # BCMVN 图 + 明细表
      p_bcmvn <- ggplot(bcmvn, aes(x = as.numeric(as.character(pK)), y = BCmetric)) +
        geom_point() + geom_line() + theme_minimal() +
        labs(x="pK", y="BCmetric", title=paste0("BCMVN - ", sid))
      ggsave(file.path(out_dir, paste0("bcmvn_", sid, ".png")), p_bcmvn, width=9, height=5)

      bcmvn_tbl <- bcmvn %>%
        mutate(sublibrary_id = sid,
               pK_num = suppressWarnings(as.numeric(as.character(pK)))) %>%
        select(sublibrary_id, pK, pK_num, BCmetric)
      bcmvn_tsv <- file.path(out_dir, paste0("bcmvn_", sid, ".tsv"))
      write_tsv(bcmvn_tbl, bcmvn_tsv)

      # 自动 pK_best
      auto_pK_best <- bcmvn_tbl$pK_num[which.max(bcmvn_tbl$BCmetric)]
      if (!is.finite(auto_pK_best)) auto_pK_best <- 0.21

      # 覆盖 pK（若存在）
      use_pK <- auto_pK_best
      if (!is.null(pk_overrides)) {
        ov <- pk_overrides %>% filter(sublibrary_id == sid) %>% slice_tail(n=1)
        if (nrow(ov) == 1 && is.finite(as.numeric(ov$use_pK))) {
          message("  Using override pK for ", sid, ": ", ov$use_pK, " (auto=", auto_pK_best, ")")
          use_pK <- as.numeric(ov$use_pK)
        }
      }

      # 2) 同型 doublet 调整
      homotypic.prop <- modelHomotypic(scdd$seurat_clusters)
      nExp_poi       <- round(doublet_rate * ncol(scdd))
      nExp_poi.adj   <- round(nExp_poi * (1 - homotypic.prop))

      # 3) DoubletFinder 两轮
      scdd <- doubletFinder(scdd, PCs = pcs_use, pN = pN_use, pK = use_pK,
                            nExp = nExp_poi, reuse.pANN = NULL, sct = FALSE)
      pANN_col_first <- .last_col(scdd@meta.data, "^pANN_")

      scdd <- doubletFinder(scdd, PCs = pcs_use, pN = pN_use, pK = use_pK,
                            nExp = nExp_poi.adj, reuse.pANN = pANN_col_first, sct = FALSE)
      class_col <- .last_col(scdd@meta.data, "^DF\\.classifications_")
      pANN_col  <- .last_col(scdd@meta.data, "^pANN_")

      # 4) UMAP 与 per-cluster 占比
      p_umap <- DimPlot(scdd, group.by = class_col, raster = FALSE) +
        ggtitle(paste0("DoubletFinder - ", sid, " (pK=", use_pK, ")"))
      ggsave(file.path(out_dir, paste0("umap_by_doubletfinder_", sid, ".png")),
             p_umap, width=8, height=6)

      df_ratio <- scdd@meta.data %>%
        mutate(.class = .data[[class_col]]) %>%
        group_by(seurat_clusters) %>%
        summarise(total_cells = n(),
                  doublets = sum(.class == "Doublet"),
                  .groups="drop") %>%
        mutate(doublet_ratio = doublets/total_cells) %>%
        mutate(sublibrary_id = sid) %>%
        relocate(sublibrary_id, .before = 1)

      ratio_tsv <- file.path(out_dir, paste0("doublet_ratio_per_cluster_", sid, ".tsv"))
      write_tsv(df_ratio, ratio_tsv)

      p_bar <- ggplot(df_ratio,
                      aes(x = reorder(seurat_clusters, -doublet_ratio), y = doublet_ratio)) +
        geom_bar(stat="identity") + theme_classic() +
        labs(x="Seurat cluster", y="Doublet proportion",
             title=paste0("Doublet ratio per cluster - ", sid))
      ggsave(file.path(out_dir, paste0("barplot_", sid, ".png")), p_bar, width=10, height=4)

      # 5) per-cell 元数据
      per_cell <- tibble(
        cell_barcode     = colnames(scdd),
        sublibrary_id    = sid,
        seurat_clusters  = scdd$seurat_clusters,
        DF_classification= scdd@meta.data[[class_col]],
        pANN             = if (!is.na(pANN_col)) scdd@meta.data[[pANN_col]] else NA_real_,
        pN               = pN_use,
        pK_auto          = auto_pK_best,
        pK_used          = use_pK,
        nExp             = nExp_poi,
        nExp_adj         = nExp_poi.adj
      )
      tsv_path <- file.path(out_dir, paste0("doublet_metadata_", sid, ".tsv"))
      write_tsv(per_cell, tsv_path)

      list(
        per_cell_tsv = tsv_path,
        ratio_tsv    = ratio_tsv,
        bcmvn_tsv    = bcmvn_tsv,
        pk_row       = tibble(sublibrary_id = sid,
                              auto_pK_best = auto_pK_best,
                              use_pK       = use_pK)
      )
    }, error = function(e){
      message("[x] ", sid, " failed: ", conditionMessage(e))
      NULL
    })
  }

  # 4) 并行执行（Linux fork）
  message("[INFO] Parallel with mclapply, cores = ", max_cores)
  res_list <- mclapply(seq_along(sids),
                       function(i) process_one_by_cells(sids[i], cells_by_sid[[i]]),
                       mc.cores = max_cores, mc.preschedule = FALSE)
  res_list <- res_list[!vapply(res_list, is.null, logical(1))]

  # 5) 汇总输出（四个总表）
  per_cell_paths <- vapply(res_list, function(x) x$per_cell_tsv, character(1))
  per_cell_paths <- per_cell_paths[file.exists(per_cell_paths)]
  tsv_per_cell_all <- file.path(out_dir, "doublet_metadata_all_sublibs.tsv")
  if (length(per_cell_paths) > 0) {
    doublet_metadata_all <- map_dfr(per_cell_paths, read_tsv, show_col_types = FALSE)
    write_tsv(doublet_metadata_all, tsv_per_cell_all)
    message("[✓] merged per-cell -> ", tsv_per_cell_all)
  }

  ratio_paths <- vapply(res_list, function(x) x$ratio_tsv, character(1))
  ratio_paths <- ratio_paths[file.exists(ratio_paths)]
  tsv_ratio_all <- file.path(out_dir, "doublet_ratio_per_cluster_all_sublibs.tsv")
  if (length(ratio_paths) > 0) {
    doublet_ratio_all <- map_dfr(ratio_paths, read_tsv, show_col_types = FALSE)
    write_tsv(doublet_ratio_all, tsv_ratio_all)
    message("[✓] merged ratios -> ", tsv_ratio_all)
  }

  bcmvn_paths <- vapply(res_list, function(x) x$bcmvn_tsv, character(1))
  bcmvn_paths <- bcmvn_paths[file.exists(bcmvn_paths)]
  tsv_bcmvn_all <- file.path(out_dir, "bcmvn_all_sublibs.tsv")
  if (length(bcmvn_paths) > 0) {
    bcmvn_all <- map_dfr(bcmvn_paths, read_tsv, show_col_types = FALSE)
    write_tsv(bcmvn_all, tsv_bcmvn_all)
    message("[✓] merged BCMVN -> ", tsv_bcmvn_all)
  }

  tsv_pk_summary <- file.path(out_dir, "pK_best_summary.tsv")
  pk_rows <- map_dfr(res_list, "pk_row")
  pk_table <- pk_rows %>% arrange(sublibrary_id) %>% mutate(comment = "")
  write_tsv(pk_table, tsv_pk_summary)
  message("[✓] pK summary -> ", tsv_pk_summary)

  # 6) 生成三类拼版 PDF：UMAP、barplot、BCMVN（不触发字体）
  pdf_umap   <- .assemble_tiled_pdf(out_dir, "^umap_by_doubletfinder_.*\\.png$",
                                    sids, tile_cols, tile_rows, thumb_w, thumb_h, pad_x, pad_y,
                                    fill_blanks_last_page,
                                    out_basename = sprintf("umap_by_doubletfinder_all_tiled_%dx%d.pdf", tile_cols, tile_rows))
  pdf_bar    <- .assemble_tiled_pdf(out_dir, "^barplot_.*\\.png$",
                                    sids, tile_cols, tile_rows, thumb_w, thumb_h, pad_x, pad_y,
                                    fill_blanks_last_page,
                                    out_basename = sprintf("barplot_all_tiled_%dx%d.pdf", tile_cols, tile_rows))
  pdf_bcmvn  <- .assemble_tiled_pdf(out_dir, "^bcmvn_.*\\.png$",
                                    sids, tile_cols, tile_rows, thumb_w, thumb_h, pad_x, pad_y,
                                    fill_blanks_last_page,
                                    out_basename = sprintf("bcmvn_all_tiled_%dx%d.pdf", tile_cols, tile_rows))

  # 7) 收拢重要产物到 combine_results/
  to_keep <- c(tsv_per_cell_all, tsv_ratio_all, tsv_bcmvn_all, tsv_pk_summary,
               pdf_umap, pdf_bar, pdf_bcmvn)
  to_delete <- setdiff(list.files(out_dir, full.names = TRUE), to_keep)
  if (length(to_delete) > 0) {
    file.remove(to_delete)
    message("Temp files deleted.")
  }

  invisible(TRUE)
}

# ---------- 命令行入口（兼容旧参数） ----------
if (sys.nframe() == 0) {
  args <- commandArgs(trailingOnly = TRUE)
  a <- list(obj = NULL, rds = NULL, out = "charts_doubletfinder", cores = NA, rate = NA)
  if (length(args) > 0) {
    for (kv in args) {
      if (grepl("^--obj=",  kv)) a$obj   <- sub("^--obj=",  "", kv)  # 新：通用路径（.qs/.rds）
      if (grepl("^--rds=",  kv)) a$rds   <- sub("^--rds=",  "", kv)  # 兼容旧：仅 .rds
      if (grepl("^--out=",  kv)) a$out   <- sub("^--out=",  "", kv)
      if (grepl("^--cores=",kv)) a$cores <- as.integer(sub("^--cores=", "", kv))
      if (grepl("^--rate=", kv)) a$rate  <- as.numeric(sub("^--rate=",  "", kv))
    }
  }
  # 优先用 --obj（可 .qs/.rds），否则回退到 --rds
  seu_path <- if (!is.null(a$obj)) a$obj else a$rds

  run_doubletfinder_pipeline(
    obj           = NULL,
    seurat_path   = seu_path,
    out_dir       = a$out,
    max_cores     = if (is.na(a$cores)) max(1, parallel::detectCores()-1) else a$cores,
    doublet_rate  = if (is.na(a$rate)) 0.10 else a$rate
  )
}
