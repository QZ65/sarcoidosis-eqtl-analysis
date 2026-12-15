
# ==============================================================================
# Script: 05_scRNAseq_Validation_and_Figure4.R
# Description:
#   Independent PBMC scRNA-seq validation in sarcoidosis (GEO: GSE132338;
#   53,756 cells across 18 immune populations). Reproduces Methods 2.6,
#   Results 3.4, Table S4, and Figure 4 (Panels A-C).
#
# Inputs (placed in data/GSE132338/, downloaded from GEO GSE132338):
#   - data/GSE132338/GSE132338_matrix_counts.mtx.gz
#   - data/GSE132338/GSE132338_matrix_rowData.mtx.gz
#   - data/GSE132338/GSE132338_matrix_colData.txt.gz
#
# Outputs:
#   - results/05_scrna/Target_genes_detection_summary.csv
#   - results/05_scrna/Target_genes_18celltypes_specificity.csv
#   - results/05_scrna/Target_subsets_case_control_DE.csv
#   - results/05_scrna/Donor_level_celltype_proportions.csv
#   - results/05_scrna/TableS4_Donor_level_proportion_stats.csv (Table S4 source)
#   - figures/Figure4_scRNAseq_Validation.{pdf,tiff,png}
# ==============================================================================

suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

has_ggrepel <- requireNamespace("ggrepel", quietly = TRUE)
set.seed(2025)

# ------------------------------------------------------------------------------
# 0. Configuration & I/O paths (relative to repository root)
# ------------------------------------------------------------------------------
data_dir  <- file.path("data", "GSE132338")
out_tab   <- file.path("results", "05_scrna")
panel_dir <- file.path(out_tab, "panels")
fig_dir   <- file.path("figures")

dir.create(panel_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir,   recursive = TRUE, showWarnings = FALSE)

find_input <- function(stem) {
  cands <- file.path(data_dir, c(paste0(stem, ".gz"), stem))
  hit   <- cands[file.exists(cands)][1]
  if (is.na(hit)) {
    stop("Missing required GEO file: ", stem,
         "\nPlease download GSE132338 files into 'data/GSE132338/'.")
  }
  hit
}

read_first_lines <- function(path, n = 5) {
  con <- if (grepl("\\.gz$", path)) gzfile(path, "rt") else file(path, "rt")
  on.exit(close(con), add = TRUE)
  readLines(con, n = n, warn = FALSE)
}

# ------------------------------------------------------------------------------
# 1. Load raw UMI count matrix and build clean Seurat object
# ------------------------------------------------------------------------------
f_counts <- find_input("GSE132338_matrix_counts.mtx")
f_col    <- find_input("GSE132338_matrix_colData.txt")
f_row    <- find_input("GSE132338_matrix_rowData.mtx")

con_mtx <- if (grepl("\\.gz$", f_counts)) gzfile(f_counts, "rt") else file(f_counts, "rt")
counts_mat <- as(readMM(con_mtx), "CsparseMatrix")
close(con_mtx)

col_head <- read_first_lines(f_col, 1)
col_sep  <- if (grepl("\t", col_head)) "\t" else if (grepl(",", col_head)) "," else ""
con_col  <- if (grepl("\\.gz$", f_col)) gzfile(f_col, "rt") else file(f_col, "rt")
col_df   <- read.table(con_col, header = TRUE, sep = col_sep,
                       stringsAsFactors = FALSE, check.names = FALSE, quote = "\"")
close(con_col)

row_prev <- read_first_lines(f_row, 5)
row_sep  <- if (grepl("\t", row_prev[1])) "\t" else if (grepl(",", row_prev[1])) "," else ""
con_row  <- if (grepl("\\.gz$", f_row)) gzfile(f_row, "rt") else file(f_row, "rt")
row_df   <- read.table(con_row, header = TRUE, sep = row_sep,
                       stringsAsFactors = FALSE, check.names = FALSE, quote = "\"")
close(con_row)

if (nrow(row_df) == nrow(counts_mat) - 1L) {
  con_row <- if (grepl("\\.gz$", f_row)) gzfile(f_row, "rt") else file(f_row, "rt")
  row_df  <- read.table(con_row, header = FALSE, sep = row_sep,
                        stringsAsFactors = FALSE, check.names = FALSE, quote = "\"")
  close(con_row)
}

rownames(counts_mat) <- make.unique(as.character(row_df[[1]]))
colnames(counts_mat) <- rownames(col_df)

seu <- CreateSeuratObject(
  counts       = counts_mat,
  meta.data    = col_df,
  project      = "GSE132338_Sarcoidosis",
  min.cells    = 0,
  min.features = 0
)

seu <- NormalizeData(
  seu,
  normalization.method = "LogNormalize",
  scale.factor         = 10000,
  verbose              = FALSE
)

umap_mat <- as.matrix(col_df[, c("UMAP_1", "UMAP_2")])
rownames(umap_mat) <- colnames(seu)
colnames(umap_mat) <- c("UMAP_1", "UMAP_2")
seu[["umap"]] <- CreateDimReducObject(embeddings = umap_mat, key = "UMAP_", assay = "RNA")
Idents(seu)   <- "celltype"

# ------------------------------------------------------------------------------
# 2. Transcript capture screening, cell-type specificity, and target subset DE
# ------------------------------------------------------------------------------
raw_mat  <- LayerData(seu, assay = "RNA", layer = "counts")
norm_mat <- LayerData(seu, assay = "RNA", layer = "data")

target_genes  <- c("SGF29", "SULT1A1", "PRB3", "AP003774.1", "RP11-434C1.1")
present_genes <- intersect(target_genes, rownames(raw_mat))

detect_summary <- tibble(gene = target_genes) %>%
  dplyr::rowwise() %>%
  dplyr::mutate(
    detected_cells = if (gene %in% present_genes) as.integer(sum(raw_mat[gene, ] > 0)) else 0L,
    total_cells    = ncol(raw_mat),
    detect_pct     = round(detected_cells / total_cells * 100, 3)
  ) %>%
  dplyr::ungroup()

fwrite(detect_summary, file.path(out_tab, "Target_genes_detection_summary.csv"))

rank_by_celltype <- function(gene_sym) {
  tibble(
    gene     = gene_sym,
    celltype = seu@meta.data[["celltype"]],
    raw      = as.numeric(raw_mat[gene_sym, ]),
    norm     = as.numeric(norm_mat[gene_sym, ])
  ) %>%
    dplyr::group_by(gene, celltype) %>%
    dplyr::summarise(
      n_cells   = dplyr::n(),
      n_pos     = sum(raw > 0),
      pct_pos   = round(mean(raw > 0) * 100, 2),
      mean_norm = round(mean(norm), 4),
      .groups   = "drop"
    ) %>%
    dplyr::arrange(dplyr::desc(mean_norm))
}

specificity_tbl <- dplyr::bind_rows(
  rank_by_celltype("SULT1A1"),
  rank_by_celltype("SGF29")
)
fwrite(specificity_tbl, file.path(out_tab, "Target_genes_18celltypes_specificity.csv"))

# Case-control differential expression within prioritized target subsets
check_target_de <- function(gene_sym, target_ct) {
  idx <- which(seu@meta.data[["celltype"]] == target_ct)
  df_sub <- tibble(
    expr  = as.numeric(norm_mat[gene_sym, idx]),
    group = seu@meta.data[["classification"]][idx],
    donor = seu@meta.data[["donor"]][idx]
  )
  p_cell <- wilcox.test(expr ~ group, data = df_sub)[["p.value"]]

  df_donor <- df_sub %>%
    dplyr::group_by(group, donor) %>%
    dplyr::summarise(donor_mean = mean(expr), n_c = dplyr::n(), .groups = "drop") %>%
    dplyr::filter(n_c >= 5L)
  p_donor <- wilcox.test(donor_mean ~ group, data = df_donor)[["p.value"]]

  tibble(
    gene           = gene_sym,
    celltype       = target_ct,
    p_wilcox_cell  = p_cell,
    p_wilcox_donor = p_donor,
    n_donors_ctrl  = sum(df_donor[["group"]] == "Control"),
    n_donors_sarc  = sum(df_donor[["group"]] == "Sarcoidosis")
  )
}

target_de_tbl <- dplyr::bind_rows(
  check_target_de("SULT1A1", "CD16 Monocyte"),
  check_target_de("SGF29",   "CD8 Naive T")
)
fwrite(target_de_tbl, file.path(out_tab, "Target_subsets_case_control_DE.csv"))

# ------------------------------------------------------------------------------
# 3. Donor-level immune cell proportion comparison (Table S4)
# ------------------------------------------------------------------------------
meta_df         <- seu@meta.data %>% as_tibble(rownames = "cell_id")
min_cells_donor <- 100L

donor_totals <- meta_df %>%
  dplyr::group_by(donor, classification) %>%
  dplyr::summarise(total_cells = dplyr::n(), .groups = "drop")

valid_donors <- donor_totals %>%
  dplyr::filter(total_cells >= min_cells_donor)

all_cts <- sort(unique(meta_df[["celltype"]]))

donor_prop <- meta_df %>%
  dplyr::semi_join(valid_donors, by = c("donor", "classification")) %>%
  dplyr::count(donor, classification, celltype, name = "n_ct") %>%
  tidyr::complete(
    tidyr::nesting(donor, classification),
    celltype = all_cts,
    fill = list(n_ct = 0L)
  ) %>%
  dplyr::left_join(valid_donors, by = c("donor", "classification")) %>%
  dplyr::mutate(prop_pct = n_ct / total_cells * 100)

prop_stats <- donor_prop %>%
  dplyr::group_by(celltype) %>%
  dplyr::summarise(
    ctrl_median_pct = round(median(prop_pct[classification == "Control"]), 2),
    ctrl_mean_pct   = round(mean(prop_pct[classification == "Control"]), 2),
    sarc_median_pct = round(median(prop_pct[classification == "Sarcoidosis"]), 2),
    sarc_mean_pct   = round(mean(prop_pct[classification == "Sarcoidosis"]), 2),
    diff_median     = round(sarc_median_pct - ctrl_median_pct, 2),
    p_wilcox        = wilcox.test(prop_pct ~ classification)[["p.value"]],
    .groups         = "drop"
  ) %>%
  dplyr::mutate(fdr_bh = p.adjust(p_wilcox, method = "BH")) %>%
  dplyr::arrange(p_wilcox)

fwrite(donor_prop, file.path(out_tab, "Donor_level_celltype_proportions.csv"))
fwrite(prop_stats, file.path(out_tab, "TableS4_Donor_level_proportion_stats.csv"))

# ------------------------------------------------------------------------------
# 4. Figure 4: Single-cell validation panels (A: UMAP, B: DotPlot, C: Boxplots)
# ------------------------------------------------------------------------------
save_sci_plot <- function(plot_obj, out_base, w, h) {
  tryCatch(
    ggsave(paste0(out_base, ".pdf"), plot_obj, width = w, height = h, device = cairo_pdf, bg = "white"),
    error = function(e) ggsave(paste0(out_base, ".pdf"), plot_obj, width = w, height = h, bg = "white")
  )
  ggsave(paste0(out_base, ".tiff"), plot_obj, width = w, height = h, dpi = 600, compression = "lzw", bg = "white")
  ggsave(paste0(out_base, ".png"),  plot_obj, width = w, height = h, dpi = 300, bg = "white")
}

ct_order <- c(
  "CD16 Monocyte", "CD14 Monocyte", "Myeloid DC", "pDC",
  "CD8 Naive T", "Cytotoxic T", "Early T effector", "Gamma-Delta T",
  "CD4 Naive T", "CD4 Memory T", "Regulatory T",
  "NK", "Naive B", "Memory B", "Plasmablast",
  "HSC", "Platelet", "Erythrocyte"
)

pal_18 <- c(
  "CD16 Monocyte"    = "#E64B35", "CD14 Monocyte"    = "#F39B7F",
  "Myeloid DC"       = "#D95F02", "pDC"              = "#E6AB02",
  "CD8 Naive T"      = "#00A087", "Cytotoxic T"      = "#3C5488",
  "Early T effector" = "#4DBBD5", "Gamma-Delta T"    = "#7E6148",
  "CD4 Naive T"      = "#8491B4", "CD4 Memory T"     = "#91D1C2",
  "Regulatory T"     = "#66A61E", "NK"               = "#7570B3",
  "Naive B"          = "#E7298A", "Memory B"         = "#BC80BD",
  "Plasmablast"      = "#B09C85", "HSC"              = "#A6761D",
  "Platelet"         = "#999999", "Erythrocyte"      = "#CBD5E0"
)

theme_sci <- theme_classic(base_size = 11) +
  theme(
    axis.title   = element_text(face = "bold", size = 10.5, color = "#1A202C"),
    axis.text    = element_text(size = 9.2, color = "#2D3748"),
    axis.line    = element_line(linewidth = 0.6, color = "#1A202C"),
    axis.ticks   = element_line(linewidth = 0.5, color = "#1A202C"),
    legend.title = element_text(face = "bold", size = 9.2, color = "#1A202C"),
    legend.text  = element_text(size = 8.6, color = "#2D3748"),
    plot.margin  = margin(8, 10, 8, 8)
  )

umap_emb <- as.data.frame(Embeddings(seu, reduction = "umap"))
colnames(umap_emb)[1:2] <- c("UMAP_1", "UMAP_2")

umap_df <- tibble(
  UMAP_1         = umap_emb[["UMAP_1"]],
  UMAP_2         = umap_emb[["UMAP_2"]],
  celltype       = factor(seu@meta.data[["celltype"]], levels = ct_order),
  classification = seu@meta.data[["classification"]],
  SULT1A1_norm   = as.numeric(norm_mat["SULT1A1", ]),
  SGF29_norm     = as.numeric(norm_mat["SGF29", ]),
  SULT1A1_raw    = as.numeric(raw_mat["SULT1A1", ]),
  SGF29_raw      = as.numeric(raw_mat["SGF29", ])
)

centroids <- umap_df %>%
  dplyr::group_by(celltype) %>%
  dplyr::summarise(cx = median(UMAP_1), cy = median(UMAP_2), .groups = "drop") %>%
  dplyr::mutate(is_target = celltype %in% c("CD16 Monocyte", "CD8 Naive T"))

# Panel A: 18-population PBMC UMAP
key_labels <- centroids %>%
  dplyr::filter(celltype %in% c(
    "CD16 Monocyte", "CD14 Monocyte", "CD8 Naive T", "Cytotoxic T",
    "CD4 Naive T", "CD4 Memory T", "NK", "Naive B"
  ))

pA <- ggplot(umap_df, aes(x = UMAP_1, y = UMAP_2, color = celltype)) +
  geom_point(size = 0.25, alpha = 0.80, stroke = 0) +
  scale_color_manual(values = pal_18, name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0.08, 0.08))) +
  scale_y_continuous(expand = expansion(mult = c(0.06, 0.08))) +
  labs(x = "UMAP 1", y = "UMAP 2") +
  theme_sci +
  theme(
    legend.position   = "right",
    legend.key.height = unit(0.36, "cm"),
    legend.key.width  = unit(0.28, "cm")
  ) +
  guides(color = guide_legend(ncol = 1, override.aes = list(size = 2.8, alpha = 1)))

if (has_ggrepel) {
  pA <- pA +
    ggrepel::geom_label_repel(
      data = key_labels,
      aes(x = cx, y = cy, label = celltype, fontface = ifelse(is_target, "bold", "plain")),
      inherit.aes = FALSE, size = 3.0, color = "#1A202C", fill = alpha("white", 0.88),
      label.size = 0.28, box.padding = 0.35, point.padding = 0.20,
      min.segment.length = 0.1, segment.color = "#4A5568", segment.size = 0.32,
      show.legend = FALSE
    )
}

# Panel B: Cell-type specificity dot plot (SULT1A1 and SGF29/CCDC101)
dot_df <- umap_df %>%
  dplyr::select(celltype, SULT1A1_norm, SGF29_norm, SULT1A1_raw, SGF29_raw) %>%
  dplyr::group_by(celltype) %>%
  dplyr::summarise(
    SULT1A1_mean = mean(SULT1A1_norm),
    SULT1A1_pct  = mean(SULT1A1_raw > 0) * 100,
    SGF29_mean   = mean(SGF29_norm),
    SGF29_pct    = mean(SGF29_raw > 0) * 100,
    .groups      = "drop"
  ) %>%
  tidyr::pivot_longer(cols = -celltype, names_to = c("gene", ".value"), names_sep = "_") %>%
  dplyr::group_by(gene) %>%
  dplyr::mutate(
    z_score = as.numeric(scale(mean)),
    z_cap   = pmax(pmin(z_score, 2.2), -1.8)
  ) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(
    gene     = factor(gene, levels = c("SULT1A1", "SGF29")),
    celltype = factor(celltype, levels = rev(ct_order)),
    is_hit   = (gene == "SULT1A1" & celltype == "CD16 Monocyte") |
               (gene == "SGF29"   & celltype == "CD8 Naive T")
  )

pB <- ggplot(dot_df, aes(x = gene, y = celltype)) +
  geom_point(aes(size = pct, fill = z_cap), shape = 21, color = "#2D3748", stroke = 0.38) +
  geom_point(
    data = dplyr::filter(dot_df, is_hit),
    aes(size = pct), shape = 21, fill = NA, color = "#1A202C", stroke = 1.35
  ) +
  scale_fill_gradient2(
    low = "#3C5488", mid = "#F8FAFC", high = "#E64B35", midpoint = 0,
    limits = c(-1.8, 2.2), name = "Scaled\nExpr. (Z)"
  ) +
  scale_size_continuous(range = c(1.5, 6.8), breaks = c(2, 6, 12, 18), name = "Pct. Pos.\n(%)") +
  scale_x_discrete(labels = c(
    "SULT1A1" = expression(italic("SULT1A1")),
    "SGF29"   = expression(italic("SGF29") * " (" * italic("CCDC101") * ")")
  )) +
  labs(x = NULL, y = NULL) +
  theme_sci +
  theme(
    panel.grid.major  = element_line(color = "#F1F5F9", linewidth = 0.4),
    axis.text.x       = element_text(size = 10.0, color = "#1A202C"),
    axis.text.y       = element_text(size = 9.0, color = "#1A202C"),
    legend.position   = "right",
    legend.key.height = unit(0.45, "cm")
  )

# Panel C: Donor-level PBMC proportion comparison (Controls n = 4 vs Sarcoidosis n = 29)
focus_cts <- c("CD8 Naive T", "Cytotoxic T", "CD16 Monocyte")

prop_sub <- donor_prop %>%
  dplyr::filter(celltype %in% focus_cts) %>%
  dplyr::mutate(
    celltype       = factor(celltype, levels = focus_cts),
    classification = factor(classification, levels = c("Control", "Sarcoidosis"))
  )

p_annot_df <- prop_stats %>%
  dplyr::filter(celltype %in% focus_cts) %>%
  dplyr::left_join(
    prop_sub %>%
      dplyr::group_by(celltype) %>%
      dplyr::summarise(ymax = max(prop_pct, na.rm = TRUE), .groups = "drop"),
    by = "celltype"
  ) %>%
  dplyr::mutate(
    celltype = factor(celltype, levels = focus_cts),
    p_label  = sprintf("P = %.4f", p_wilcox),
    y_pos    = ymax * 1.13
  )

pC <- ggplot(prop_sub, aes(x = classification, y = prop_pct, fill = classification, color = classification)) +
  geom_boxplot(width = 0.50, alpha = 0.28, outlier.shape = NA, linewidth = 0.65) +
  geom_jitter(width = 0.14, size = 2.0, alpha = 0.88, shape = 16) +
  geom_text(
    data = p_annot_df,
    aes(x = 1.5, y = y_pos, label = p_label),
    inherit.aes = FALSE, size = 3.3, fontface = "bold", color = "#1A202C"
  ) +
  facet_wrap(~ celltype, scales = "free_y", nrow = 1) +
  scale_fill_manual(values = c("Control" = "#3C5488", "Sarcoidosis" = "#E64B35")) +
  scale_color_manual(values = c("Control" = "#3C5488", "Sarcoidosis" = "#E64B35")) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.22))) +
  labs(x = NULL, y = "Proportion of PBMCs (%)") +
  theme_sci +
  theme(
    strip.background   = element_rect(fill = "#F1F5F9", color = "#CBD5E0", linewidth = 0.5),
    strip.text         = element_text(face = "bold", size = 9.8, color = "#1A202C"),
    axis.text.x        = element_text(angle = 18, hjust = 1, size = 9.2),
    legend.position    = "none",
    panel.grid.major.y = element_line(color = "#EDF2F7", linewidth = 0.4)
  )

# Save individual panels
save_sci_plot(pA, file.path(panel_dir, "Figure4A_UMAP_18celltypes"), w = 8.8, h = 6.0)
save_sci_plot(pB, file.path(panel_dir, "Figure4B_Target_DotPlot"),   w = 5.4, h = 6.8)
save_sci_plot(pC, file.path(panel_dir, "Figure4C_Donor_Proportions"), w = 7.6, h = 4.6)

# Assemble and export composite Figure 4 (A top-left, B right column, C bottom-left)
fig4_layout <- "
AB
CB
"

fig4 <- (pA + pB + pC) +
  plot_layout(design = fig4_layout, widths = c(1.55, 1.0), heights = c(1.15, 0.95)) +
  plot_annotation(
    tag_levels = "A",
    theme = theme(plot.margin = margin(8, 10, 8, 8))
  ) &
  theme(plot.tag = element_text(size = 14, face = "bold", color = "#1A202C"))

save_sci_plot(fig4, file.path(fig_dir, "Figure4_scRNAseq_Validation"), w = 14.2, h = 10.2)

cat("\n==================== scRNA-seq Validation Completed ====================\n")
cat("Tables saved to: ", normalizePath(out_tab, winslash = "/"), "\n")
cat("Figure 4 saved to:", normalizePath(fig_dir, winslash = "/"), "\n")
