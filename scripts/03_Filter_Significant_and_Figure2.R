
# ==============================================================================
# Script: 03_Filter_Significant_and_Figure2.R
# Description:
#   Filter globally significant non-MHC single-cell cis-eQTL MR associations
#   (global BH-FDR < 0.05 and Steiger directionality verified), compute
#   secondary multiple-testing benchmarks (within-cell BH-FDR and Bonferroni),
#   summarize candidate loci for Bayesian colocalization, and generate Figure 2.
#
# Input:
#   - results/02_mr/MR_primary_all_with_FDR_Steiger.csv
#
# Outputs:
#   - results/03_filter/filtered_significant_exposures.csv  (Table S2 source)
#   - results/03_filter/bonferroni_pvalue_summary.csv
#   - results/03_filter/filtering_summary_statistics.csv
#   - results/03_filter/candidate_loci_for_coloc.csv
#   - figures/Figure2_MR_Forest_Plot.{pdf,tiff,png}
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(grid)
  library(forestploter)
})

# ------------------------------------------------------------------------------
# 0. Configuration & I/O paths (relative to repository root)
# ------------------------------------------------------------------------------
input_file <- file.path("results", "02_mr", "MR_primary_all_with_FDR_Steiger.csv")
out_dir    <- file.path("results", "03_filter")
fig_dir    <- file.path("figures")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(input_file)) {
  stop("Input file not found: ", input_file,
       "\nPlease run 'scripts/02_TwoSample_MR_and_Steiger.R' first.")
}

# ------------------------------------------------------------------------------
# 1. Load primary MR results and standardize cell-type labels
# ------------------------------------------------------------------------------
mr_all <- fread(file = input_file, encoding = "UTF-8") %>%
  as_tibble() %>%
  dplyr::mutate(
    id.exposure = gsub("Na\u00efve|Na.ve", "Naive", as.character(id.exposure)),
    exposure    = gsub("Na\u00efve|Na.ve", "Naive", as.character(exposure)),
    cell_label  = gsub("Na\u00efve|Na.ve", "Naive", as.character(cell_label))
  )

# ------------------------------------------------------------------------------
# 2. Multiple-testing benchmarks and significance filtering
#    - Primary threshold: global BH-FDR < 0.05 & Steiger directionality TRUE
#    - Secondary benchmarks: within-cell BH-FDR < 0.05 & Bonferroni < 0.05
# ------------------------------------------------------------------------------
n_exposures <- dplyr::n_distinct(mr_all[["exposure"]])
bonf_thresh <- 0.05 / n_exposures

mr_scored <- mr_all %>%
  dplyr::mutate(
    bonferroni_pval      = pmin(pval * n_exposures, 1),
    bonferroni_threshold = bonf_thresh,
    pass_steiger         = (steiger_dir == TRUE),
    pass_nominal         = (pval < 0.05 & pass_steiger),
    pass_fdr_cell        = (fdr_within_cell < 0.05 & pass_steiger),
    pass_fdr_global      = (fdr_global < 0.05 & pass_steiger),
    pass_bonferroni      = (pval < bonf_thresh & pass_steiger),
    effect_direction     = ifelse(or > 1, "Risk (OR > 1)", "Protective (OR < 1)")
  ) %>%
  dplyr::arrange(pval)

final_results <- mr_scored %>%
  dplyr::filter(pass_fdr_global == TRUE)

# Export full significant MR table (Table S2 source)
fwrite(final_results, file.path(out_dir, "filtered_significant_exposures.csv"))

# Export concise reporting summary table
report_cols <- c(
  "id.exposure", "cell_label", "lineage", "gene_symbol", "chr_clean", "pos_num",
  "SNPs_used", "id.outcome", "outcome", "method", "nsnp", "b", "se",
  "or", "or_lci95", "or_uci95", "effect_direction",
  "pval", "fdr_within_cell", "fdr_global", "bonferroni_pval",
  "pass_bonferroni", "steiger_dir", "steiger_pval"
)
report_cols <- report_cols[report_cols %in% names(final_results)]

bonferroni_summary <- final_results %>%
  dplyr::select(dplyr::all_of(report_cols))

fwrite(bonferroni_summary, file.path(out_dir, "bonferroni_pvalue_summary.csv"))

# Export stepwise filtering funnel summary
summary_stats <- tibble(
  Stage = c(
    "Total tested non-MHC cell-type-gene pairs",
    "Passed Steiger directionality filtering (TRUE)",
    "Nominal significance (P < 0.05 & Steiger TRUE)",
    "Within-cell BH-FDR < 0.05 & Steiger TRUE",
    "Global BH-FDR < 0.05 & Steiger TRUE (Primary selection)",
    "Bonferroni < 0.05 & Steiger TRUE (Secondary benchmark)"
  ),
  Pairs_Count = c(
    nrow(mr_scored),
    sum(mr_scored[["pass_steiger"]], na.rm = TRUE),
    sum(mr_scored[["pass_nominal"]], na.rm = TRUE),
    sum(mr_scored[["pass_fdr_cell"]], na.rm = TRUE),
    nrow(final_results),
    sum(mr_scored[["pass_bonferroni"]], na.rm = TRUE)
  ),
  Unique_Genes = c(
    dplyr::n_distinct(mr_scored[["gene_symbol"]]),
    dplyr::n_distinct(mr_scored %>% dplyr::filter(pass_steiger) %>% dplyr::pull(gene_symbol)),
    dplyr::n_distinct(mr_scored %>% dplyr::filter(pass_nominal) %>% dplyr::pull(gene_symbol)),
    dplyr::n_distinct(mr_scored %>% dplyr::filter(pass_fdr_cell) %>% dplyr::pull(gene_symbol)),
    dplyr::n_distinct(final_results[["gene_symbol"]]),
    dplyr::n_distinct(mr_scored %>% dplyr::filter(pass_bonferroni) %>% dplyr::pull(gene_symbol))
  ),
  Threshold_Note = c(
    "All harmonized Wald ratio exposures",
    "Exclude reverse causation",
    "Raw P < 0.05",
    "BH-FDR < 0.05 within each immune cell type",
    "Global BH-FDR < 0.05 across all 14 cell types",
    paste0("P < ", format(bonf_thresh, scientific = TRUE, digits = 3))
  )
)

fwrite(summary_stats, file.path(out_dir, "filtering_summary_statistics.csv"))

# Export candidate genomic loci for downstream Bayesian colocalization
coloc_candidates <- final_results %>%
  dplyr::group_by(gene_symbol, chr_clean) %>%
  dplyr::summarise(
    n_sig_cells  = dplyr::n(),
    sig_cells    = paste(cell_label, collapse = "; "),
    lead_snps    = paste(unique(SNPs_used), collapse = "; "),
    min_pos_hg19 = min(pos_num, na.rm = TRUE),
    max_pos_hg19 = max(pos_num, na.rm = TRUE),
    min_pval     = min(pval, na.rm = TRUE),
    min_fdr      = min(fdr_global, na.rm = TRUE),
    pass_bonf_n  = sum(pass_bonferroni, na.rm = TRUE),
    directions   = paste(unique(effect_direction), collapse = " / "),
    .groups      = "drop"
  ) %>%
  dplyr::arrange(min_pval)

fwrite(coloc_candidates, file.path(out_dir, "candidate_loci_for_coloc.csv"))

cat("\n==================== Stepwise Filtering Summary ====================\n")
print(summary_stats, n = 10)

cat("\n==================== Candidate Loci for Colocalization ====================\n")
print(
  coloc_candidates %>%
    dplyr::select(gene_symbol, chr_clean, n_sig_cells, min_pos_hg19, min_fdr, pass_bonf_n, directions),
  n = 20
)

# ------------------------------------------------------------------------------
# 3. Figure 2: Forest plot of globally significant causal associations
# ------------------------------------------------------------------------------
fmt_pval <- function(x) {
  ifelse(is.na(x), "",
         ifelse(x < 0.001, sprintf("%.2e", x), sprintf("%.3f", x)))
}

dat_plot <- final_results %>%
  dplyr::filter(!is.na(or), !is.na(or_lci95), !is.na(or_uci95)) %>%
  dplyr::mutate(
    gene_symbol = as.character(gene_symbol),
    cell_label  = as.character(cell_label),
    SNPs_used   = as.character(SNPs_used),
    or          = as.numeric(or),
    or_lci95    = as.numeric(or_lci95),
    or_uci95    = as.numeric(or_uci95),
    pval        = as.numeric(pval),
    fdr_global  = as.numeric(fdr_global)
  )

# Group by gene (ordered by minimum P-value), then sort by OR within each gene
gene_rank <- dat_plot %>%
  dplyr::group_by(gene_symbol) %>%
  dplyr::summarise(gene_min_p = min(pval, na.rm = TRUE), .groups = "drop")

dat_plot <- dat_plot %>%
  dplyr::left_join(gene_rank, by = "gene_symbol") %>%
  dplyr::arrange(gene_min_p, gene_symbol, or) %>%
  dplyr::mutate(gene_display = ifelse(duplicated(gene_symbol), "", gene_symbol))

ci_blank <- paste(rep(" ", 24), collapse = " ")
or_text  <- sprintf("%.2f (%.2f\u2013%.2f)", dat_plot[["or"]], dat_plot[["or_lci95"]], dat_plot[["or_uci95"]])

plot_df <- data.frame(
  Gene     = dat_plot[["gene_display"]],
  CellType = dat_plot[["cell_label"]],
  LeadSNP  = dat_plot[["SNPs_used"]],
  CIPlot   = ci_blank,
  ORCI     = or_text,
  Pval     = fmt_pval(dat_plot[["pval"]]),
  FDR      = fmt_pval(dat_plot[["fdr_global"]]),
  stringsAsFactors = FALSE,
  check.names      = FALSE
)
colnames(plot_df) <- c("Gene", "Immune Cell Type", "Lead SNP", " ", "OR (95% CI)", "P-value", "FDR")

ci_col_idx  <- 4
n_cols_plot <- ncol(plot_df)

min_lo <- min(dat_plot[["or_lci95"]], na.rm = TRUE)
max_hi <- max(dat_plot[["or_uci95"]], na.rm = TRUE)
x_min  <- min(0.40, floor(min_lo * 10) / 10 - 0.05)
x_max  <- max(2.30, ceiling(max_hi * 10) / 10 + 0.05)

ticks_raw <- pretty(c(x_min, x_max), n = 5)
ticks_use <- ticks_raw[ticks_raw >= x_min & ticks_raw <= x_max]
if (!(1 %in% ticks_use)) ticks_use <- sort(unique(c(ticks_use, 1)))

tm <- forest_theme(
  base_size   = 11,
  ci_pch      = 15,
  ci_lty      = 1,
  ci_lwd      = 1.8,
  ci_col      = "#1A202C",
  ci_Theight  = 0.22,
  refline_lty = "dashed",
  refline_lwd = 1.0,
  refline_col = "#718096",
  xaxis_cex   = 0.9,
  core        = list(bg_params = list(fill = c("#FFFFFF", "#F8FAFC")))
)

p_fig2 <- forestploter::forest(
  data      = plot_df,
  est       = dat_plot[["or"]],
  lower     = dat_plot[["or_lci95"]],
  upper     = dat_plot[["or_uci95"]],
  sizes     = 0.55,
  ci_column = ci_col_idx,
  ref_line  = 1,
  xlim      = c(x_min, x_max),
  ticks_at  = ticks_use,
  arrow_lab = c("Protective", "Risk"),
  theme     = tm
)

# Color points and 95% CIs by effect direction (Red = Risk, Blue = Protective)
for (i in seq_len(nrow(dat_plot))) {
  ci_color <- ifelse(dat_plot[["or"]][i] > 1, "#E64B35", "#3C5488")
  p_fig2 <- edit_plot(
    p_fig2,
    col   = ci_col_idx,
    row   = i,
    which = "ci",
    gp    = gpar(col = ci_color, fill = ci_color)
  )
}

# Academic table styling (bold italic gene symbols, alignment, three-line borders)
p_fig2 <- edit_plot(p_fig2, col = 1, which = "text", gp = gpar(fontface = "bold.italic", col = "#1A202C"))
p_fig2 <- edit_plot(p_fig2, col = 1:3, which = "text", part = "header", hjust = 0, x = unit(0.02, "npc"))
p_fig2 <- edit_plot(p_fig2, col = 1:3, which = "text", part = "body",   hjust = 0, x = unit(0.02, "npc"))
p_fig2 <- edit_plot(p_fig2, col = 5:n_cols_plot, which = "text", part = "header", hjust = 0.5, x = unit(0.5, "npc"))
p_fig2 <- edit_plot(p_fig2, col = 5:n_cols_plot, which = "text", part = "body",   hjust = 0.5, x = unit(0.5, "npc"))
p_fig2 <- edit_plot(p_fig2, col = 1:n_cols_plot, which = "text", part = "header", gp = gpar(fontface = "bold", col = "#1A202C"))

p_fig2 <- add_border(p_fig2, part = "header", row = 1, where = "top",    gp = gpar(lwd = 1.8, col = "#1A202C"))
p_fig2 <- add_border(p_fig2, part = "header", row = 1, where = "bottom", gp = gpar(lwd = 1.2, col = "#1A202C"))
p_fig2 <- add_border(p_fig2, part = "body",   row = nrow(plot_df), where = "bottom", gp = gpar(lwd = 1.8, col = "#1A202C"))

gene_fac <- as.numeric(factor(dat_plot[["gene_symbol"]], levels = unique(dat_plot[["gene_symbol"]])))
sep_rows <- which(diff(gene_fac) != 0)
if (length(sep_rows) > 0) {
  for (r in sep_rows) {
    p_fig2 <- add_border(p_fig2, part = "body", row = r, where = "bottom", gp = gpar(lwd = 0.6, col = "#CBD5E0"))
  }
}

# Export publication-ready Figure 2
plot_width  <- 12.2
plot_height <- max(6.8, nrow(plot_df) * 0.34 + 1.8)

pdf(file.path(fig_dir, "Figure2_MR_Forest_Plot.pdf"), width = plot_width, height = plot_height)
grid::grid.draw(p_fig2)
dev.off()

png(file.path(fig_dir, "Figure2_MR_Forest_Plot.png"), width = plot_width, height = plot_height, units = "in", res = 300)
grid::grid.draw(p_fig2)
dev.off()

tiff(file.path(fig_dir, "Figure2_MR_Forest_Plot.tiff"), width = plot_width, height = plot_height, units = "in", res = 600, compression = "lzw")
grid::grid.draw(p_fig2)
dev.off()

cat("\nOutputs saved to:", normalizePath(out_dir, winslash = "/"), "\n")
cat("Figure 2 exported to:", normalizePath(fig_dir, winslash = "/"), "\n")
