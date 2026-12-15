
# ==============================================================================
# Script: 04_Bayesian_Colocalization_and_Figure3.R
# Description:
#   End-to-end Bayesian colocalization pipeline integrating FinnGen sarcoidosis
#   GWAS and raw OneK1K single-cell cis-eQTL summary statistics across all 19
#   MR-significant cell-type-gene pairs:
#     1. Extract +/-2 Mb candidate regions from FinnGen outcome VCF
#     2. Stream-extract full cis-eQTL regions from raw OneK1K *.tsv.gz files
#     3. Run coloc.abf() (+/-500 kb primary window & full cis sensitivity)
#     4. Annotate 1000G Phase 3 EUR LD (r^2) via Ensembl GRCh37 REST API
#     5. Generate publication-ready Figure 3 (Panels A-E) and Figure S1
#
# Inputs:
#   - data/finn-b-D3_SARCOIDOSIS.vcf.gz
#   - data/onek1k_raw/<cell_abbr>_eqtl_table.tsv.gz
#   - results/01_qc/OneK1K_exp_main_nonMHC_leadSNP.rds
#   - results/03_filter/filtered_significant_exposures.csv
#   - results/03_filter/candidate_loci_for_coloc.csv
#
# Outputs:
#   - results/04_coloc/Coloc_summary_all_19_pairs.csv    (Table S3 source)
#   - results/04_coloc/Coloc_passed_PPH4_075.csv
#   - results/04_coloc/coloc_snp_details/*.csv
#   - results/04_coloc/locuscompare_all_19/*/*.{pdf,png,tiff}
#   - figures/Figure3_Bayesian_Colocalization.{pdf,tiff,png}
#   - figures/Supplementary_Figure_S1_Colocalization.{pdf,tiff,png}
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(jsonlite)
  library(R.utils)
  library(coloc)
})

options(timeout = 120)

# ------------------------------------------------------------------------------
# 0. Configuration & I/O paths (relative to repository root)
# ------------------------------------------------------------------------------
vcf_file       <- file.path("data", "finn-b-D3_SARCOIDOSIS.vcf.gz")
onek1k_raw_dir <- file.path("data", "onek1k_raw")
rds_qc_file    <- file.path("results", "01_qc", "OneK1K_exp_main_nonMHC_leadSNP.rds")
sig_mr_file    <- file.path("results", "03_filter", "filtered_significant_exposures.csv")
loci_file      <- file.path("results", "03_filter", "candidate_loci_for_coloc.csv")

out_dir        <- file.path("results", "04_coloc")
eqtl_out_dir   <- file.path(out_dir, "extracted_eqtl_csv")
detail_dir     <- file.path(out_dir, "coloc_snp_details")
lc_all_dir     <- file.path(out_dir, "locuscompare_all_19")
fig_dir        <- file.path("figures")

dir.create(eqtl_out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(detail_dir,   recursive = TRUE, showWarnings = FALSE)
dir.create(lc_all_dir,   recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir,      recursive = TRUE, showWarnings = FALSE)

# Analysis parameters
n_case_gwas        <- 2046
n_ctrl_gwas        <- 215712
n_total_gwas       <- n_case_gwas + n_ctrl_gwas
case_prop_gwas     <- n_case_gwas / n_total_gwas
default_eqtl_n     <- 982
loci_flank_bp      <- 2000000L   # +/-2 Mb extraction window for outcome GWAS
coloc_window_bp    <- 500000L    # +/-500 kb primary colocalization window
low_memory_stream  <- TRUE       # Stream OneK1K .tsv.gz in chunks (<500 MB RAM)
chunk_lines        <- 500000L
overwrite_cached   <- FALSE      # Skip already extracted intermediate files

for (f in c(vcf_file, sig_mr_file, loci_file)) {
  if (!file.exists(f)) stop("Required input not found: ", f)
}
if (!dir.exists(onek1k_raw_dir)) {
  stop("Raw OneK1K directory not found: ", onek1k_raw_dir,
       "\nPlace downloaded '*_eqtl_table.tsv.gz' files in 'data/onek1k_raw/'.")
}

# ------------------------------------------------------------------------------
# 1. Extract +/-2 Mb candidate regions from FinnGen sarcoidosis GWAS VCF
# ------------------------------------------------------------------------------
gwas_loci_csv <- file.path(out_dir, "finn-b-D3_SARCOIDOSIS_loci.csv")

parse_vcf_block <- function(block_dt, study_col, pheno_name, n_tot, n_ca, n_ct, s_val) {
  if (nrow(block_dt) == 0L) return(data.table())

  fmt_list <- unique(block_dt[["FORMAT"]])
  res_list <- lapply(fmt_list, function(pat) {
    sub_dt <- block_dt[FORMAT == pat]
    keys   <- strsplit(pat, ":", fixed = TRUE)[[1]]
    vals   <- tstrsplit(sub_dt[[study_col]], ":", fixed = TRUE, fill = NA)

    get_num <- function(k) {
      idx <- match(k, keys)
      if (is.na(idx) || idx > length(vals)) return(rep(NA_real_, nrow(sub_dt)))
      suppressWarnings(as.numeric(vals[[idx]]))
    }

    lp_val <- get_num("LP")
    dt_out <- data.table(
      PHENO         = pheno_name,
      SNP           = as.character(sub_dt[["ID"]]),
      CHR           = gsub("^chr", "", as.character(sub_dt[["CHROM"]]), ignore.case = TRUE),
      BP            = as.numeric(sub_dt[["POS"]]),
      effect_allele = toupper(as.character(sub_dt[["ALT"]])),
      other_allele  = toupper(as.character(sub_dt[["REF"]])),
      P             = ifelse(is.na(lp_val), NA_real_, 10^(-lp_val)),
      EAF           = get_num("AF"),
      BETA          = get_num("ES"),
      SE            = get_num("SE")
    )

    dt_out[, `:=`(
      maf        = fifelse(EAF > 0.5, 1 - EAF, EAF),
      varbeta    = SE^2,
      samplesize = n_tot,
      ncase      = n_ca,
      ncontrol   = n_ct,
      s          = s_val
    )]

    dt_out[
      !is.na(SNP) & SNP != "" & SNP != "." &
      !is.na(BETA) & !is.na(SE) & SE > 0 &
      !is.na(P) & !is.na(maf) & maf > 0 & maf <= 0.5
    ]
  })

  out_dt <- rbindlist(res_list, use.names = TRUE, fill = TRUE)
  if (nrow(out_dt) == 0L) return(out_dt)

  setorder(out_dt, P)
  out_dt <- unique(out_dt, by = "SNP")
  setorder(out_dt, CHR, BP)
  out_dt
}

if (!overwrite_cached && file.exists(gwas_loci_csv)) {
  cat("[Step 1] Loading cached regional FinnGen GWAS:", gwas_loci_csv, "\n")
  gwas_dt <- fread(file = gwas_loci_csv, data.table = TRUE)
} else {
  cat("[Step 1] Extracting +/-2 Mb candidate loci from FinnGen VCF...\n")
  loci_dt <- fread(file = loci_file, encoding = "UTF-8")
  win_dt  <- loci_dt[, .(
    win_start = pmax(1, min(as.numeric(min_pos_hg19), na.rm = TRUE) - loci_flank_bp),
    win_end   = max(as.numeric(max_pos_hg19), na.rm = TRUE) + loci_flank_bp
  ), by = .(CHR = gsub("^chr", "", as.character(chr_clean), ignore.case = TRUE))]

  vcf_dt <- fread(
    file         = vcf_file,
    skip         = "#CHROM",
    drop         = c("QUAL", "FILTER", "INFO"),
    data.table   = TRUE,
    showProgress = TRUE
  )
  setnames(vcf_dt, 1, "CHROM")
  vcf_dt[, CHROM := gsub("^chr", "", as.character(CHROM), ignore.case = TRUE)]
  study_col <- names(vcf_dt)[ncol(vcf_dt)]

  vcf_sub <- rbindlist(lapply(seq_len(nrow(win_dt)), function(k) {
    vcf_dt[CHROM == win_dt[["CHR"]][k] &
           POS >= win_dt[["win_start"]][k] &
           POS <= win_dt[["win_end"]][k]]
  }), use.names = TRUE)
  rm(vcf_dt)
  invisible(gc())

  gwas_dt <- parse_vcf_block(
    vcf_sub, study_col, "Sarcoidosis",
    n_total_gwas, n_case_gwas, n_ctrl_gwas, case_prop_gwas
  )
  rm(vcf_sub)
  invisible(gc())
  fwrite(gwas_dt, file = gwas_loci_csv)
  cat("  -> Extracted", nrow(gwas_dt), "valid regional GWAS variants.\n")
}

gwas_clean <- gwas_dt[, .(
  SNP          = as.character(SNP),
  CHR_GWAS     = gsub("^chr", "", as.character(CHR), ignore.case = TRUE),
  BP           = as.numeric(BP),
  P_GWAS       = pmax(as.numeric(P), 1e-300),
  BETA_GWAS    = as.numeric(BETA),
  VARBETA_GWAS = as.numeric(varbeta),
  MAF_GWAS     = as.numeric(maf),
  N_GWAS       = as.numeric(samplesize),
  S_GWAS       = as.numeric(s)
)]
gwas_clean <- gwas_clean[
  !is.na(SNP) & SNP != "" &
  !is.na(BETA_GWAS) & !is.na(VARBETA_GWAS) & VARBETA_GWAS > 0 &
  !is.na(P_GWAS) & P_GWAS > 0 & P_GWAS < 1 &
  !is.na(MAF_GWAS) & MAF_GWAS > 0 & MAF_GWAS <= 0.5
]
setorder(gwas_clean, P_GWAS)
gwas_clean <- unique(gwas_clean, by = "SNP")

# ------------------------------------------------------------------------------
# 2. Stream-extract target genes from raw OneK1K cis-eQTL files
# ------------------------------------------------------------------------------
cat("\n[Step 2] Extracting regional cis-eQTLs from raw OneK1K tables...\n")

cell_map <- tibble(
  cell_label = c(
    "CD4 Effector memory/TEMRA",
    "CD4 Naive/Central memory T cell",
    "CD4 SOX4 T cell",
    "CD8 Effector memory",
    "CD8 Naive/Central memory T cell",
    "CD8 S100B T cell",
    "Classic Monocyte",
    "Non-classic Monocyte",
    "Memory B Cell",
    "Naive/Immature B Cell",
    "Natural Killer Cell",
    "Natural Killer Recruiting Cell",
    "Dendritic Cell",
    "Plasma Cell"
  ),
  cell_abbr = c(
    "cd4et", "cd4nc", "cd4sox4",
    "cd8et", "cd8nc", "cd8s100b",
    "monoc", "mononc", "bmem", "bin",
    "nk", "nkr", "dc", "plasma"
  )
)

sig_df <- fread(file = sig_mr_file, encoding = "UTF-8") %>%
  as_tibble() %>%
  dplyr::mutate(
    cell_label  = gsub("Na\u00efve|Na.ve", "Naive", as.character(cell_label)),
    gene_symbol = as.character(gene_symbol),
    SNPs_used   = as.character(SNPs_used)
  ) %>%
  dplyr::left_join(cell_map, by = "cell_label") %>%
  dplyr::mutate(
    raw_filename = paste0(cell_abbr, "_eqtl_table.tsv.gz"),
    raw_fullpath = file.path(onek1k_raw_dir, raw_filename),
    safe_gene    = gsub("[^[:alnum:]._-]", "_", gene_symbol),
    eqtl_csv     = file.path(eqtl_out_dir, paste0(cell_abbr, "_", safe_gene, "_eqtl_data.csv"))
  )

if (any(is.na(sig_df[["cell_abbr"]]))) {
  stop("Unmapped cell_label encountered in ", sig_mr_file)
}

extract_genes_from_gz <- function(gz_path, target_genes, low_mem = TRUE, n_chunk = 500000L) {
  if (!low_mem) {
    dt <- fread(file = gz_path, sep = "\t", header = TRUE, quote = "",
                data.table = TRUE, showProgress = TRUE)
    gene_col <- intersect(c("GENE", "gene", "gene_name", "SYMBOL"), names(dt))[1]
    res <- dt[get(gene_col) %in% target_genes]
    rm(dt); invisible(gc())
    return(res)
  }

  con <- gzfile(gz_path, open = "rt")
  on.exit(try(close(con), silent = TRUE), add = TRUE)

  header_line <- readLines(con, n = 1L, warn = FALSE)
  header_cols <- strsplit(header_line, "\t", fixed = TRUE)[[1]]
  gene_col    <- intersect(c("GENE", "gene", "gene_name", "SYMBOL"), header_cols)[1]
  if (is.na(gene_col)) stop("GENE column not found in ", gz_path)

  hit_list <- list()
  repeat {
    lines <- readLines(con, n = n_chunk, warn = FALSE)
    if (length(lines) == 0L) break
    keep <- rep(FALSE, length(lines))
    for (g in target_genes) keep <- keep | grepl(g, lines, fixed = TRUE)
    if (any(keep)) {
      sub_dt <- fread(
        text = paste(c(header_line, lines[keep]), collapse = "\n"),
        sep = "\t", header = TRUE, quote = "", data.table = TRUE, showProgress = FALSE
      )
      sub_dt <- sub_dt[get(gene_col) %in% target_genes]
      if (nrow(sub_dt) > 0L) hit_list[[length(hit_list) + 1L]] <- sub_dt
    }
  }
  if (length(hit_list) == 0L) return(data.table())
  rbindlist(hit_list, use.names = TRUE, fill = TRUE)
}

cell_tasks <- sig_df %>%
  dplyr::group_by(cell_abbr, cell_label, raw_filename, raw_fullpath) %>%
  dplyr::summarise(n_genes = dplyr::n(), .groups = "drop")

for (i in seq_len(nrow(cell_tasks))) {
  c_abbr  <- cell_tasks[["cell_abbr"]][i]
  c_path  <- cell_tasks[["raw_fullpath"]][i]
  sub_t   <- sig_df %>% dplyr::filter(cell_abbr == c_abbr)
  t_genes <- unique(sub_t[["gene_symbol"]])

  if (!overwrite_cached && all(file.exists(sub_t[["eqtl_csv"]]))) {
    cat(sprintf("  [%02d/%02d] %s -> cached (%d genes)\n", i, nrow(cell_tasks), c_abbr, length(t_genes)))
    next
  }
  if (!file.exists(c_path)) stop("Missing raw OneK1K file: ", c_path)

  cat(sprintf("  [%02d/%02d] Scanning %s for: %s\n",
              i, nrow(cell_tasks), basename(c_path), paste(t_genes, collapse = ", ")))
  dt_hits  <- extract_genes_from_gz(c_path, t_genes, low_mem = low_memory_stream, n_chunk = chunk_lines)
  gene_col <- intersect(c("GENE", "gene", "gene_name", "SYMBOL"), names(dt_hits))[1]
  pval_col <- intersect(c("P_VALUE", "P", "pval", "p_value"), names(dt_hits))[1]

  for (j in seq_len(nrow(sub_t))) {
    g_dt <- dt_hits[get(gene_col) == sub_t[["gene_symbol"]][j]]
    if (nrow(g_dt) > 0L) {
      if (!is.na(pval_col)) setorderv(g_dt, pval_col)
      fwrite(g_dt, file = sub_t[["eqtl_csv"]][j])
    }
  }
  rm(dt_hits); invisible(gc())
}

# ------------------------------------------------------------------------------
# 3. Bayesian colocalization (coloc.abf: +/-500 kb primary & full cis window)
# ------------------------------------------------------------------------------
cat("\n[Step 3] Running Bayesian colocalization across all 19 MR-significant pairs...\n")

# Retrieve cell-type-specific sample sizes from Step 01 QC output
cell_n_map <- tibble(cell_label = character(), eqtl_N_cell = numeric())
if (file.exists(rds_qc_file)) {
  exp_rds <- readRDS(rds_qc_file)
  if (all(c("cell_label", "samplesize.exposure") %in% names(exp_rds))) {
    cell_n_map <- exp_rds %>%
      dplyr::mutate(cell_label = gsub("Na\u00efve|Na.ve", "Naive", as.character(cell_label))) %>%
      dplyr::group_by(cell_label) %>%
      dplyr::summarise(eqtl_N_cell = round(median(as.numeric(samplesize.exposure), na.rm = TRUE)),
                       .groups = "drop")
  }
}

tasks_df <- sig_df %>%
  dplyr::left_join(cell_n_map, by = "cell_label") %>%
  dplyr::mutate(eqtl_N_use = ifelse(is.na(eqtl_N_cell) | eqtl_N_cell <= 0, default_eqtl_n, eqtl_N_cell)) %>%
  dplyr::arrange(pval)

run_one_coloc <- function(dt_ov, eqtl_n, gwas_n, gwas_s) {
  if (nrow(dt_ov) < 10L) return(NULL)
  d1 <- list(snp = dt_ov[["SNP"]], position = dt_ov[["BP"]],
             pvalues = dt_ov[["P_eQTL"]], MAF = dt_ov[["MAF_eQTL"]],
             N = eqtl_n, type = "quant")
  d2 <- list(snp = dt_ov[["SNP"]], position = dt_ov[["BP"]],
             beta = dt_ov[["BETA_GWAS"]], varbeta = dt_ov[["VARBETA_GWAS"]],
             MAF = dt_ov[["MAF_GWAS"]], N = gwas_n, s = gwas_s, type = "cc")
  suppressWarnings(suppressMessages(coloc.abf(dataset1 = d1, dataset2 = d2)))
}

summary_list <- vector("list", nrow(tasks_df))

for (i in seq_len(nrow(tasks_df))) {
  c_abbr   <- tasks_df[["cell_abbr"]][i]
  c_label  <- tasks_df[["cell_label"]][i]
  g_name   <- tasks_df[["gene_symbol"]][i]
  chr_str  <- gsub("^chr", "", as.character(tasks_df[["chr_clean"]][i]), ignore.case = TRUE)
  lead_snp <- as.character(tasks_df[["SNPs_used"]][i])
  lead_pos <- as.numeric(tasks_df[["pos_num"]][i])
  mr_or    <- as.numeric(tasks_df[["or"]][i])
  mr_fdr   <- as.numeric(tasks_df[["fdr_global"]][i])
  eqtl_n   <- as.numeric(tasks_df[["eqtl_N_use"]][i])
  csv_path <- tasks_df[["eqtl_csv"]][i]

  # Restrict to primary-round cis-associations (ROUND == 1) and deduplicate by rsID
  eqtl_raw <- fread(file = csv_path, data.table = TRUE, showProgress = FALSE)
  eqtl_r1  <- if ("ROUND" %in% names(eqtl_raw)) eqtl_raw[as.character(ROUND) == "1"] else eqtl_raw
  af_col   <- intersect(c("A2_FREQ_ONEK1K", "A2_FREQ_HRC", "EAF", "maf"), names(eqtl_r1))[1]

  eqtl_clean <- eqtl_r1[, .(
    SNP      = as.character(RSID),
    CHR_eQTL = gsub("^chr", "", as.character(CHR), ignore.case = TRUE),
    BP_eQTL  = as.numeric(POS),
    P_eQTL   = pmax(as.numeric(P_VALUE), 1e-300),
    AF_raw   = as.numeric(get(af_col))
  )]
  eqtl_clean[, MAF_eQTL := pmin(AF_raw, 1 - AF_raw)]
  eqtl_clean <- eqtl_clean[
    !is.na(SNP) & SNP != "" &
    !is.na(P_eQTL) & P_eQTL > 0 & P_eQTL < 1 &
    !is.na(MAF_eQTL) & MAF_eQTL > 0 & MAF_eQTL <= 0.5
  ]
  setorder(eqtl_clean, P_eQTL)
  eqtl_clean <- unique(eqtl_clean, by = "SNP")

  ov_full <- merge(
    eqtl_clean[CHR_eQTL == chr_str],
    gwas_clean[CHR_GWAS == chr_str],
    by = "SNP"
  )

  center_bp <- if (!is.na(lead_pos)) lead_pos else ov_full[which.min(P_eQTL)][["BP"]][1]
  win_left  <- center_bp - coloc_window_bp
  win_right <- center_bp + coloc_window_bp
  ov_win    <- ov_full[BP >= win_left & BP <= win_right]
  setorder(ov_win, BP)

  res_main <- run_one_coloc(ov_win,  eqtl_n, n_total_gwas, case_prop_gwas)
  res_full <- run_one_coloc(ov_full, eqtl_n, n_total_gwas, case_prop_gwas)
  if (is.null(res_main)) next

  sm_m  <- res_main[["summary"]]
  pph0  <- as.numeric(sm_m["PP.H0.abf"])
  pph1  <- as.numeric(sm_m["PP.H1.abf"])
  pph2  <- as.numeric(sm_m["PP.H2.abf"])
  pph3  <- as.numeric(sm_m["PP.H3.abf"])
  pph4  <- as.numeric(sm_m["PP.H4.abf"])
  c_h4  <- ifelse((pph3 + pph4) > 0, pph4 / (pph3 + pph4), NA_real_)

  pph4_full <- if (!is.null(res_full)) as.numeric(res_full[["summary"]]["PP.H4.abf"]) else NA_real_
  pph3_full <- if (!is.null(res_full)) as.numeric(res_full[["summary"]]["PP.H3.abf"]) else NA_real_
  ch4_full  <- if (!is.na(pph4_full) && (pph3_full + pph4_full) > 0) pph4_full / (pph3_full + pph4_full) else NA_real_

  snp_pp <- as.data.table(res_main[["results"]])[, .(SNP = as.character(snp), SNP.PP.H4 = as.numeric(SNP.PP.H4))]
  ov_annotated <- merge(ov_win, snp_pp, by = "SNP", all.x = TRUE)
  setorder(ov_annotated, -SNP.PP.H4)

  top_snp   <- ov_annotated[["SNP"]][1]
  top_pph4  <- ov_annotated[["SNP.PP.H4"]][1]
  lead_idx  <- which(ov_annotated[["SNP"]] == lead_snp)
  lead_pph4 <- if (length(lead_idx) > 0L) ov_annotated[["SNP.PP.H4"]][lead_idx[1]] else NA_real_

  cor_sp <- suppressWarnings(cor.test(-log10(ov_annotated[["P_GWAS"]]),
                                      -log10(ov_annotated[["P_eQTL"]]),
                                      method = "spearman"))

  ev_tier <- case_when(
    pph4 >= 0.80                ~ "Strong (PP.H4 >= 0.80)",
    pph4 >= 0.75                ~ "Strong (PP.H4 >= 0.75)",
    pph4 >= 0.50                ~ "Moderate (0.50 <= PP.H4 < 0.75)",
    !is.na(c_h4) & c_h4 >= 0.80 ~ "Conditional-support (cH4 >= 0.80)",
    pph3 >= 0.50                ~ "Distinct causal variants (PP.H3 >= 0.50)",
    TRUE                        ~ "Weak / Insufficient"
  )

  safe_tag <- paste0(c_abbr, "_", gsub("[^[:alnum:]._-]", "_", g_name))
  fwrite(ov_annotated, file.path(detail_dir, paste0(safe_tag, "_coloc_SNPs.csv")))

  cat(sprintf("  [%02d/%02d] %-8s | %-12s | PP.H4 = %.3f | cH4 = %.3f | FullCis = %.3f | Top = %s\n",
              i, nrow(tasks_df), c_abbr, g_name, pph4, c_h4, pph4_full, top_snp))

  summary_list[[i]] <- tibble(
    cell_abbr         = c_abbr,
    cell_label        = c_label,
    gene_symbol       = g_name,
    chr               = chr_str,
    window_left_hg19  = win_left,
    window_right_hg19 = win_right,
    mr_or             = mr_or,
    mr_fdr_global     = mr_fdr,
    eqtl_N            = eqtl_n,
    n_snps_500kb      = nrow(ov_annotated),
    PP.H0             = pph0,
    PP.H1             = pph1,
    PP.H2             = pph2,
    PP.H3             = pph3,
    PP.H4             = pph4,
    PP.H4_cond        = c_h4,
    coloc_evidence    = ev_tier,
    top_causal_snp    = top_snp,
    top_snp_pph4      = top_pph4,
    mr_lead_snp       = lead_snp,
    mr_lead_pph4      = lead_pph4,
    n_snps_full_cis   = nrow(ov_full),
    PP.H4_full_cis    = pph4_full,
    PP.H4_cond_full   = ch4_full,
    spearman_rho_p    = as.numeric(cor_sp[["estimate"]]),
    spearman_pval     = as.numeric(cor_sp[["p.value"]])
  )
}

coloc_summary <- dplyr::bind_rows(summary_list) %>%
  dplyr::arrange(dplyr::desc(PP.H4), dplyr::desc(PP.H4_cond))

fwrite(coloc_summary, file.path(out_dir, "Coloc_summary_all_19_pairs.csv"))
fwrite(coloc_summary %>% dplyr::filter(PP.H4 >= 0.75),
       file.path(out_dir, "Coloc_passed_PPH4_075.csv"))

# ------------------------------------------------------------------------------
# 4. Query 1000 Genomes Phase 3 EUR LD (r^2) via Ensembl GRCh37 REST API
# ------------------------------------------------------------------------------
cat("\n[Step 4] Fetching 1000G Phase 3 EUR LD (r^2) via Ensembl REST API...\n")
ld_cache_rds <- file.path(out_dir, "ensembl_1000G_EUR_LD_cache.rds")
ld_cache     <- if (file.exists(ld_cache_rds)) readRDS(ld_cache_rds) else list()

fetch_ensembl_ld_eur <- function(lead_snp, cache_list) {
  if (lead_snp %in% names(cache_list)) {
    return(list(ld_df = cache_list[[lead_snp]], cache = cache_list))
  }
  urls <- c(
    paste0("https://grch37.rest.ensembl.org/ld/human/", lead_snp,
           "/1000GENOMES:phase_3:EUR?window_size=500&r2=0.05&content-type=application/json"),
    paste0("https://rest.ensembl.org/ld/human/", lead_snp,
           "/1000GENOMES:phase_3:EUR?window_size=500&r2=0.05&content-type=application/json")
  )
  raw_res <- NULL
  for (u in urls) {
    raw_res <- tryCatch(jsonlite::fromJSON(u, flatten = TRUE), error = function(e) NULL)
    if (!is.null(raw_res) && is.data.frame(raw_res) && nrow(raw_res) > 0L) break
    Sys.sleep(0.5)
  }
  if (is.null(raw_res) || !is.data.frame(raw_res) || nrow(raw_res) == 0L) {
    ld_df <- tibble(SNP = lead_snp, r2 = 1.0)
  } else {
    partner_snp <- ifelse(as.character(raw_res[["variation1"]]) == lead_snp,
                          as.character(raw_res[["variation2"]]),
                          as.character(raw_res[["variation1"]]))
    ld_df <- tibble(
      SNP = c(lead_snp, partner_snp),
      r2  = c(1.0, suppressWarnings(as.numeric(raw_res[["r2"]])))
    ) %>%
      dplyr::filter(!is.na(SNP), !is.na(r2)) %>%
      dplyr::group_by(SNP) %>%
      dplyr::summarise(r2 = max(r2, na.rm = TRUE), .groups = "drop")
  }
  cache_list[[lead_snp]] <- ld_df
  Sys.sleep(0.35)
  list(ld_df = ld_df, cache = cache_list)
}

for (snp_id in unique(as.character(coloc_summary[["top_causal_snp"]]))) {
  ld_cache <- fetch_ensembl_ld_eur(snp_id, ld_cache)[["cache"]]
}
saveRDS(ld_cache, ld_cache_rds)

# ------------------------------------------------------------------------------
# 5. LocusCompare plotting function & Figure 3 / Figure S1 assembly
# ------------------------------------------------------------------------------
ld_levels <- c("0.0 - 0.2", "0.2 - 0.4", "0.4 - 0.6", "0.6 - 0.8", "0.8 - 1.0")
ld_colors <- c(
  "0.0 - 0.2" = "#313695",
  "0.2 - 0.4" = "#74ADD1",
  "0.4 - 0.6" = "#66BD63",
  "0.6 - 0.8" = "#FDAE61",
  "0.8 - 1.0" = "#D7191C"
)

draw_sci_locuscompare <- function(dt_snp, ld_df, lead_snp, g_name, c_label, chr_str, pph4, pph3) {
  plot_df <- dt_snp %>%
    dplyr::left_join(ld_df, by = "SNP") %>%
    dplyr::mutate(
      r2        = ifelse(SNP == lead_snp, 1.0, ifelse(is.na(r2), 0.0, r2)),
      r2_bin    = cut(r2, breaks = c(-0.01, 0.2, 0.4, 0.6, 0.8, 1.01),
                      labels = ld_levels, right = TRUE),
      is_lead   = (SNP == lead_snp),
      BP_Mb     = BP / 1e6,
      GWAS_logP = -log10(pmax(P_GWAS, 1e-300)),
      eQTL_logP = -log10(pmax(P_eQTL, 1e-300))
    ) %>%
    dplyr::arrange(r2)

  lead_row <- plot_df %>% dplyr::filter(is_lead) %>% dplyr::slice_head(n = 1)
  bg_rows  <- plot_df %>% dplyr::filter(!is_lead)
  x_lim_mb <- range(plot_df[["BP_Mb"]], na.rm = TRUE)

  theme_lc <- theme_classic(base_size = 9.5) +
    theme(
      axis.title        = element_text(face = "bold", size = 9, color = "#1A202C"),
      axis.text         = element_text(size = 8, color = "#2D3748"),
      axis.line         = element_line(linewidth = 0.5, color = "#1A202C"),
      panel.grid.major  = element_line(color = "#F1F5F9", linewidth = 0.35),
      legend.title      = element_text(face = "bold", size = 8),
      legend.text       = element_text(size = 7.5),
      legend.background = element_rect(fill = scales::alpha("white", 0.85), color = "#CBD5E0", linewidth = 0.3)
    )

  pp_label <- sprintf("PP.H4 = %.3f\nPP.H3 = %.3f", pph4, pph3)

  p_scatter <- ggplot(bg_rows, aes(x = GWAS_logP, y = eQTL_logP, fill = r2_bin)) +
    geom_point(shape = 21, size = 2.0, color = "#1A202C", stroke = 0.2, alpha = 0.9) +
    geom_point(data = lead_row, shape = 23, size = 3.5, fill = "#7B3294", color = "#1A202C", stroke = 0.65) +
    geom_text(data = lead_row, aes(label = SNP),
              vjust = -1.0, hjust = 0.6, size = 2.8, color = "#7B3294", fontface = "bold", show.legend = FALSE) +
    annotate("label", x = -Inf, y = Inf, label = pp_label,
             hjust = -0.08, vjust = 1.12, size = 2.7, fill = "#F8FAFC", color = "#1A202C", label.size = 0.3) +
    scale_fill_manual(values = ld_colors, drop = FALSE, name = expression(r^2~"(1000G EUR)")) +
    scale_x_continuous(expand = expansion(mult = c(0.05, 0.12))) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.16))) +
    labs(
      x = expression("FinnGen Sarcoidosis GWAS " * -log[10](P)),
      y = bquote(bolditalic(.(g_name)) ~ "eQTL " * -log[10](P))
    ) +
    theme_lc +
    theme(
      legend.position      = c(0.98, 0.04),
      legend.justification = c(1, 0),
      legend.key.size      = unit(0.32, "cm")
    )

  p_gwas <- ggplot(bg_rows, aes(x = BP_Mb, y = GWAS_logP, fill = r2_bin)) +
    geom_point(shape = 21, size = 1.7, color = "#1A202C", stroke = 0.18, alpha = 0.9) +
    geom_hline(yintercept = -log10(5e-8), linetype = "dashed", color = "#718096", linewidth = 0.45) +
    geom_point(data = lead_row, shape = 23, size = 3.2, fill = "#7B3294", color = "#1A202C", stroke = 0.65) +
    geom_text(data = lead_row, aes(label = SNP),
              vjust = -0.9, size = 2.7, color = "#7B3294", fontface = "bold", show.legend = FALSE) +
    scale_fill_manual(values = ld_colors, drop = FALSE) +
    scale_x_continuous(limits = x_lim_mb) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.18))) +
    labs(title = "FinnGen Sarcoidosis GWAS", x = NULL, y = expression(-log[10](P))) +
    theme_lc +
    theme(plot.title = element_text(face = "bold", size = 9, hjust = 0.5),
          axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          legend.position = "none")

  p_eqtl <- ggplot(bg_rows, aes(x = BP_Mb, y = eQTL_logP, fill = r2_bin)) +
    geom_point(shape = 21, size = 1.7, color = "#1A202C", stroke = 0.18, alpha = 0.9) +
    geom_point(data = lead_row, shape = 23, size = 3.2, fill = "#7B3294", color = "#1A202C", stroke = 0.65) +
    geom_text(data = lead_row, aes(label = SNP),
              vjust = -0.9, size = 2.7, color = "#7B3294", fontface = "bold", show.legend = FALSE) +
    scale_fill_manual(values = ld_colors, drop = FALSE) +
    scale_x_continuous(limits = x_lim_mb) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.18))) +
    labs(
      title = paste0(g_name, " eQTL (", c_label, ")"),
      x = paste0("Chromosome ", chr_str, " Position (Mb, hg19)"),
      y = expression(-log[10](P))
    ) +
    theme_lc +
    theme(plot.title = element_text(face = "bold", size = 9, hjust = 0.5),
          legend.position = "none")

  (p_scatter | (p_gwas / p_eqtl)) + plot_layout(widths = c(1.05, 1.15))
}

# Generate and store individual LocusCompare plots for all 19 pairs
lc_plots <- list()
for (i in seq_len(nrow(coloc_summary))) {
  c_abbr   <- coloc_summary[["cell_abbr"]][i]
  c_label  <- coloc_summary[["cell_label"]][i]
  g_name   <- coloc_summary[["gene_symbol"]][i]
  chr_str  <- as.character(coloc_summary[["chr"]][i])
  pph4     <- as.numeric(coloc_summary[["PP.H4"]][i])
  pph3     <- as.numeric(coloc_summary[["PP.H3"]][i])
  top_snp  <- as.character(coloc_summary[["top_causal_snp"]][i])
  safe_tag <- paste0(c_abbr, "_", gsub("[^[:alnum:]._-]", "_", g_name))

  snp_csv  <- file.path(detail_dir, paste0(safe_tag, "_coloc_SNPs.csv"))
  pair_dir <- file.path(lc_all_dir, safe_tag)
  if (!file.exists(snp_csv)) next
  dir.create(pair_dir, recursive = TRUE, showWarnings = FALSE)

  dt <- fread(file = snp_csv, encoding = "UTF-8") %>%
    as_tibble() %>%
    dplyr::filter(!is.na(SNP), !is.na(BP), !is.na(P_GWAS), !is.na(P_eQTL))

  ld_df <- ld_cache[[top_snp]]
  if (is.null(ld_df)) ld_df <- tibble(SNP = top_snp, r2 = 1.0)

  p_lc <- draw_sci_locuscompare(dt, ld_df, top_snp, g_name, c_label, chr_str, pph4, pph3)
  lc_plots[[safe_tag]] <- p_lc

  ggsave(file.path(pair_dir, paste0(safe_tag, "_locuscompare.pdf")),  p_lc, width = 10.5, height = 5.4)
  ggsave(file.path(pair_dir, paste0(safe_tag, "_locuscompare.png")),  p_lc, width = 10.5, height = 5.4, dpi = 300, bg = "white")
  ggsave(file.path(pair_dir, paste0(safe_tag, "_locuscompare.tiff")), p_lc, width = 10.5, height = 5.4, dpi = 600, compression = "lzw", bg = "white")
}

# Figure 3A: Stacked posterior probability overview across all 19 pairs
plot_sum_df <- coloc_summary %>%
  dplyr::mutate(
    pair_label = paste0(gene_symbol, " | ", cell_label, " (chr", chr, ")"),
    pair_label = factor(pair_label, levels = rev(pair_label))
  )

long_pp <- data.table::melt(
  as.data.table(plot_sum_df[, c("pair_label", "PP.H4", "PP.H3", "PP.H1", "PP.H2", "PP.H0")]),
  id.vars = "pair_label", variable.name = "Hypothesis", value.name = "PP"
) %>%
  as_tibble() %>%
  dplyr::mutate(Hypothesis = factor(Hypothesis, levels = c("PP.H0", "PP.H2", "PP.H1", "PP.H3", "PP.H4")))

pal_hyp <- c(
  "PP.H4" = "#E64B35",
  "PP.H3" = "#3C5488",
  "PP.H1" = "#8491B4",
  "PP.H2" = "#91D1C2",
  "PP.H0" = "#E2E8F0"
)

p_fig3A <- ggplot(long_pp, aes(x = PP, y = pair_label, fill = Hypothesis)) +
  geom_col(width = 0.72, color = "white", linewidth = 0.2) +
  geom_vline(xintercept = 0.75, linetype = "dashed", color = "#1A202C", linewidth = 0.6) +
  geom_text(
    data = plot_sum_df,
    aes(x = 1.02, y = pair_label, label = sprintf("H4=%.2f | cH4=%.2f", PP.H4, PP.H4_cond)),
    inherit.aes = FALSE, hjust = 0, size = 2.9, color = "#1A202C", fontface = "bold"
  ) +
  scale_fill_manual(
    values = pal_hyp,
    breaks = c("PP.H4", "PP.H3", "PP.H1", "PP.H2", "PP.H0"),
    labels = c("PP.H4 (Shared causal variant)", "PP.H3 (Two distinct variants)",
               "PP.H1 (eQTL only)", "PP.H2 (GWAS only)", "PP.H0 (Neither)")
  ) +
  scale_x_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1.0), limits = c(0, 1.32),
                     expand = expansion(mult = c(0.01, 0.02))) +
  labs(x = "Posterior Probability", y = NULL) +
  theme_classic(base_size = 10) +
  theme(
    axis.title.x    = element_text(face = "bold", size = 9.5),
    axis.text.y     = element_text(size = 8.5, color = "#1A202C"),
    legend.position = "bottom",
    legend.title    = element_blank()
  ) +
  guides(fill = guide_legend(nrow = 2))

# Assemble composite Figure 3 (Panel A + Panels B-E)
fig3_tags <- c("cd8nc_CCDC101", "mononc_SULT1A1", "cd8et_AP003774.1", "monoc_AP003774.1")
if (all(fig3_tags %in% names(lc_plots))) {
  p_fig3_bottom <- (
    wrap_elements(full = lc_plots[[fig3_tags[1]]]) |
    wrap_elements(full = lc_plots[[fig3_tags[2]]])
  ) / (
    wrap_elements(full = lc_plots[[fig3_tags[3]]]) |
    wrap_elements(full = lc_plots[[fig3_tags[4]]])
  )

  fig3 <- (p_fig3A / p_fig3_bottom) +
    plot_layout(heights = c(1.05, 1.65)) +
    plot_annotation(tag_levels = "A") &
    theme(plot.tag = element_text(size = 14, face = "bold", color = "#1A202C"))

  ggsave(file.path(fig_dir, "Figure3_Bayesian_Colocalization.pdf"),  fig3, width = 16, height = 16.5)
  ggsave(file.path(fig_dir, "Figure3_Bayesian_Colocalization.png"),  fig3, width = 16, height = 16.5, dpi = 300, bg = "white")
  ggsave(file.path(fig_dir, "Figure3_Bayesian_Colocalization.tiff"), fig3, width = 16, height = 16.5, dpi = 600, compression = "lzw", bg = "white")
}

# Assemble Supplementary Figure S1 (chr12 co-regulated pairs + negative control SF1)
figs1_tags <- c("cd4nc_PRB3", "cd8nc_RP11-434C1.1", "cd4nc_RP11-434C1.1", "nk_SF1")
if (all(figs1_tags %in% names(lc_plots))) {
  fig_s1 <- (
    wrap_elements(full = lc_plots[[figs1_tags[1]]]) |
    wrap_elements(full = lc_plots[[figs1_tags[2]]])
  ) / (
    wrap_elements(full = lc_plots[[figs1_tags[3]]]) |
    wrap_elements(full = lc_plots[[figs1_tags[4]]])
  ) +
    plot_annotation(tag_levels = "A") &
    theme(plot.tag = element_text(size = 14, face = "bold", color = "#1A202C"))

  ggsave(file.path(fig_dir, "Supplementary_Figure_S1_Colocalization.pdf"),  fig_s1, width = 16, height = 10.5)
  ggsave(file.path(fig_dir, "Supplementary_Figure_S1_Colocalization.png"),  fig_s1, width = 16, height = 10.5, dpi = 300, bg = "white")
  ggsave(file.path(fig_dir, "Supplementary_Figure_S1_Colocalization.tiff"), fig_s1, width = 16, height = 10.5, dpi = 600, compression = "lzw", bg = "white")
}

cat("\n==================== Colocalization Pipeline Completed ====================\n")
cat("Strong colocalization (PP.H4 >= 0.75):", sum(coloc_summary[["PP.H4"]] >= 0.75, na.rm = TRUE), "/ 19 pairs\n")
cat("Very strong colocalization (PP.H4 >= 0.80):", sum(coloc_summary[["PP.H4"]] >= 0.80, na.rm = TRUE), "/ 19 pairs\n")
cat("Outputs saved to:", normalizePath(out_dir, winslash = "/"), "\n")
cat("Figures exported to:", normalizePath(fig_dir, winslash = "/"), "\n")
