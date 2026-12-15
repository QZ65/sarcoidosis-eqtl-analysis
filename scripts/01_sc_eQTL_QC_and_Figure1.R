
# ==============================================================================
# Script: 01_sc_eQTL_QC_and_Figure1.R
# Description:
#   Quality control, MHC stratification (chr6: 25-35 Mb), and lead cis-eSNP
#   selection for OneK1K single-cell cis-eQTL instrumental variables across
#   14 peripheral immune cell types, followed by generation of Figure 1.
#
# Input:
#   - data/sceqtl.txt (curated OneK1K cis-eQTL summary table, GRCh37/hg19)
#
# Outputs:
#   - results/01_qc/OneK1K_exp_main_nonMHC_leadSNP.rds
#   - results/01_qc/OneK1K_exp_MHC_stratified.rds
#   - figures/Figure1_OneK1K_Exposure_Landscape.{pdf,tiff,png}
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

# ------------------------------------------------------------------------------
# 0. Configuration & I/O paths (relative to repository root)
# ------------------------------------------------------------------------------
input_file <- file.path("data", "sceqtl.txt")
out_dir    <- file.path("results", "01_qc")
fig_dir    <- file.path("figures")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(input_file)) {
  stop("Input file not found: ", input_file,
       "\nPlease place the curated OneK1K sc-eQTL table in 'data/sceqtl.txt'.")
}

df_raw <- fread(file = input_file) %>% as_tibble()

# ------------------------------------------------------------------------------
# 1. Two-step quality control and MHC stratification
#    - Verify conventional IV thresholds (MAF >= 0.01, F-statistic > 10)
#    - Stratify MHC region (chr6: 25-35 Mb, GRCh37) out of primary non-MHC MR
#    - Remove multi-allelic duplicate SNPs within each cell-type-gene pair
#    - Retain one independent lead cis-eSNP per non-MHC cell-type-gene pair
# ------------------------------------------------------------------------------
df_tagged <- df_raw %>%
  mutate(
    chr_clean   = gsub("^chr", "", as.character(chr.exposure), ignore.case = TRUE),
    pos_num     = as.numeric(pos.exposure),
    F_val       = as.numeric(.data[["F"]]),
    MAF_val     = as.numeric(MAF),
    is_mhc      = (chr_clean == "6" & pos_num >= 25e6 & pos_num <= 35e6),
    # Standardize 'Naïve' to ASCII 'Naive' for cross-platform PDF rendering
    cell_label  = gsub("Na.ve", "Naive", as.character(cell_type)),
    lineage     = case_when(
      grepl("^CD4", cell_label)               ~ "CD4+ T cells",
      grepl("^CD8", cell_label)               ~ "CD8+ T cells",
      grepl("Natural Killer", cell_label)     ~ "NK cells",
      grepl("B Cell|Plasma", cell_label)      ~ "B / Plasma cells",
      grepl("Monocyte|Dendritic", cell_label) ~ "Myeloid cells",
      TRUE                                    ~ "Other"
    ),
    # Preserve cell-type specificity in TwoSampleMR exposure identifiers
    exposure    = CELL_TYPE_gene.exposure,
    id.exposure = CELL_TYPE_gene.exposure,
    gene_symbol = geneSymble
  ) %>%
  filter(!is.na(MAF_val), MAF_val >= 0.01, !is.na(F_val), F_val > 10) %>%
  add_count(exposure, SNP, name = "snp_dup") %>%
  mutate(is_multiallelic = (snp_dup > 1)) %>%
  # Prioritize independent SNPs and smallest exposure P-value per pair
  arrange(exposure, desc(LD_proxy_status == "Independent_SNP"), pval.exposure) %>%
  group_by(exposure, is_mhc) %>%
  mutate(rank_in_pair = row_number()) %>%
  ungroup() %>%
  mutate(
    iv_status = case_when(
      is_multiallelic             ~ "Excluded (LD-redundant / Multi-allelic)",
      is_mhc                      ~ "MHC region (Stratified)",
      !is_mhc & rank_in_pair == 1 ~ "Main non-MHC IV (Retained)",
      TRUE                        ~ "Excluded (LD-redundant / Multi-allelic)"
    )
  )

# Export cleaned exposure datasets
exp_main_lead <- df_tagged %>%
  filter(iv_status == "Main non-MHC IV (Retained)")

exp_mhc_clean <- df_tagged %>%
  filter(iv_status == "MHC region (Stratified)")

saveRDS(exp_main_lead, file.path(out_dir, "OneK1K_exp_main_nonMHC_leadSNP.rds"))
saveRDS(exp_mhc_clean, file.path(out_dir, "OneK1K_exp_MHC_stratified.rds"))

# Print QC summary statistics
n_total_rows <- nrow(df_tagged)
n_main_iv    <- nrow(exp_main_lead)
n_main_genes <- n_distinct(exp_main_lead %>% pull(gene_symbol))
n_mhc_iv     <- nrow(exp_mhc_clean)
n_mhc_pairs  <- n_distinct(exp_mhc_clean %>% pull(exposure))
n_excl_iv    <- sum(df_tagged %>% pull(iv_status) == "Excluded (LD-redundant / Multi-allelic)")

cat("==================== OneK1K sc-eQTL QC Summary ====================\n")
cat("Total candidate cis-eQTL SNPs:", comma(n_total_rows), "\n")
cat("Retained non-MHC lead IVs:    ", comma(n_main_iv), "IVs |",
    comma(n_main_genes), "unique eGenes\n")
cat("Stratified MHC-region IVs:    ", comma(n_mhc_iv), "IVs |",
    comma(n_mhc_pairs), "cell-type-gene pairs\n")
cat("Excluded (LD / multi-allelic):", comma(n_excl_iv), "\n")
cat("Saved RDS files to:           ", normalizePath(out_dir, winslash = "/"), "\n")

# ------------------------------------------------------------------------------
# 2. Figure 1: Exposure architecture, QC stratification, and IV strength
# ------------------------------------------------------------------------------
pal_status <- c(
  "Main non-MHC IV (Retained)"              = "#3C5488",
  "MHC region (Stratified)"                 = "#E64B35",
  "Excluded (LD-redundant / Multi-allelic)" = "#B0B7C3"
)

pal_lineage <- c(
  "CD4+ T cells"     = "#3C5488",
  "CD8+ T cells"     = "#4DBBD5",
  "NK cells"         = "#00A087",
  "B / Plasma cells" = "#F39B7F",
  "Myeloid cells"    = "#E64B35"
)

theme_sci <- theme_classic(base_size = 10.5) +
  theme(
    axis.title         = element_text(face = "bold", size = 10, color = "#1A202C"),
    axis.text          = element_text(size = 9, color = "#2D3748"),
    axis.line          = element_line(linewidth = 0.55, color = "#1A202C"),
    axis.ticks         = element_line(linewidth = 0.5, color = "#1A202C"),
    panel.grid.major.y = element_line(color = "#EDF2F7", linewidth = 0.4),
    legend.title       = element_blank(),
    legend.text        = element_text(size = 8.5),
    legend.key.size    = unit(0.38, "cm")
  )

# Panel A: Candidate cis-eQTL volume and QC stratification across 14 cell types
cell_stats <- df_tagged %>%
  group_by(cell_label) %>%
  summarise(
    total_n = n(),
    main_n  = sum(iv_status == "Main non-MHC IV (Retained)"),
    .groups = "drop"
  )

pA <- df_tagged %>%
  mutate(
    iv_status = factor(iv_status, levels = c(
      "Excluded (LD-redundant / Multi-allelic)",
      "MHC region (Stratified)",
      "Main non-MHC IV (Retained)"
    ))
  ) %>%
  count(cell_label, iv_status) %>%
  left_join(cell_stats, by = "cell_label") %>%
  ggplot(aes(x = n, y = reorder(cell_label, total_n), fill = iv_status)) +
  geom_col(width = 0.72, color = "white", linewidth = 0.2) +
  geom_text(
    data = cell_stats,
    aes(x = total_n, y = reorder(cell_label, total_n),
        label = paste0(comma(main_n), " IVs")),
    inherit.aes = FALSE, hjust = -0.12, size = 3, color = "#1A202C", fontface = "bold"
  ) +
  scale_fill_manual(values = pal_status, breaks = c(
    "Main non-MHC IV (Retained)",
    "MHC region (Stratified)",
    "Excluded (LD-redundant / Multi-allelic)"
  )) +
  scale_x_continuous(labels = comma, expand = expansion(mult = c(0, 0.24))) +
  labs(x = "Number of cis-eQTL SNPs", y = NULL) +
  theme_sci +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.major.x = element_line(color = "#EDF2F7", linewidth = 0.4),
    legend.position    = "bottom",
    legend.box.margin  = margin(t = -4)
  ) +
  guides(fill = guide_legend(nrow = 2))

# Panel B: Cell-type specificity of retained non-MHC eGenes
gene_sharing <- exp_main_lead %>%
  group_by(gene_symbol) %>%
  summarise(n_cells = n_distinct(cell_label), .groups = "drop") %>%
  count(n_cells, name = "n_genes") %>%
  mutate(
    spec_grp = ifelse(n_cells == 1,
                      "Cell-type-specific (1 cell type)",
                      "Shared across >=2 cell types")
  )

pB <- ggplot(gene_sharing, aes(x = factor(n_cells, levels = 1:14), y = n_genes, fill = spec_grp)) +
  geom_col(width = 0.72) +
  geom_text(
    aes(label = ifelse(n_cells <= 4, comma(n_genes), "")),
    vjust = -0.35, size = 2.9, color = "#1A202C"
  ) +
  scale_fill_manual(values = c(
    "Cell-type-specific (1 cell type)" = "#E64B35",
    "Shared across >=2 cell types"     = "#4DBBD5"
  )) +
  scale_y_continuous(labels = comma, expand = expansion(mult = c(0, 0.16))) +
  labs(
    x = "Number of Immune Cell Types Harboring the eGene",
    y = "Number of Unique eGenes"
  ) +
  theme_sci +
  theme(legend.position = "bottom", legend.box.margin = margin(t = -4))

# Panel C: Genetic instrument strength (F-statistic) by major immune lineage
lineage_order <- c("CD4+ T cells", "CD8+ T cells", "NK cells", "B / Plasma cells", "Myeloid cells")

pC <- exp_main_lead %>%
  mutate(lineage = factor(lineage, levels = lineage_order)) %>%
  ggplot(aes(x = lineage, y = F_val, fill = lineage)) +
  geom_violin(alpha = 0.45, color = NA, trim = TRUE, show.legend = FALSE) +
  geom_boxplot(width = 0.22, fill = "white", color = "#1A202C",
               outlier.size = 0.5, outlier.alpha = 0.35, linewidth = 0.45, show.legend = FALSE) +
  geom_hline(yintercept = 10, linetype = "dashed", color = "#E64B35", linewidth = 0.65) +
  annotate("text", x = 0.55, y = 12.2, label = "Strong IV threshold (F = 10)",
           hjust = 0, size = 3, color = "#E64B35", fontface = "italic") +
  scale_fill_manual(values = pal_lineage) +
  scale_y_log10(breaks = c(10, 30, 100, 300, 1000), labels = comma) +
  labs(x = NULL, y = "F-statistic (log10 scale)") +
  theme_sci +
  theme(axis.text.x = element_text(angle = 18, hjust = 1))

# Panel D: Autosomal distribution of independent IVs and chr6 MHC stratification
chr_df <- df_tagged %>%
  filter(
    iv_status != "Excluded (LD-redundant / Multi-allelic)",
    chr_clean %in% as.character(1:22)
  ) %>%
  mutate(
    chr_fac = factor(chr_clean, levels = as.character(1:22)),
    region  = ifelse(is_mhc, "MHC locus (chr6: 25-35 Mb)", "Non-MHC autosomes")
  ) %>%
  count(chr_fac, region)

chr_totals <- chr_df %>% group_by(chr_fac) %>% summarise(tot = sum(n), .groups = "drop")
ymax_d     <- max(chr_totals %>% pull(tot))
chr6_tot   <- chr_totals %>% filter(chr_fac == "6") %>% pull(tot)

pD <- ggplot(chr_df, aes(x = chr_fac, y = n, fill = region)) +
  geom_col(width = 0.74) +
  annotate("segment",
           x = 9.3, xend = 6.45,
           y = ymax_d * 0.90, yend = chr6_tot * 0.85,
           color = "#E64B35", linewidth = 0.55,
           arrow = arrow(length = unit(0.16, "cm"), type = "closed")) +
  annotate("text",
           x = 9.5, y = ymax_d * 0.90,
           label = sprintf("MHC stratified\n(%
