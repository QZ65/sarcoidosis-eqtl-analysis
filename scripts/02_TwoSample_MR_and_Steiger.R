
# ==============================================================================
# Script: 02_TwoSample_MR_and_Steiger.R
# Description:
#   Two-sample Mendelian randomization (Wald ratio), Steiger directionality
#   filtering, and Benjamini-Hochberg FDR multiple-testing correction integrating
#   cleaned OneK1K non-MHC lead cis-eQTLs with FinnGen sarcoidosis GWAS
#   (finn-b-D3_SARCOIDOSIS, GRCh37/hg19).
#
# Inputs:
#   - results/01_qc/OneK1K_exp_main_nonMHC_leadSNP.rds
#   - data/finn-b-D3_SARCOIDOSIS.vcf.gz (from IEU OpenGWAS)
#
# Outputs:
#   - results/02_mr/outcome_instruments_clean.csv
#   - results/02_mr/MR_harmonised_data.rds
#   - results/02_mr/MR_primary_all_with_FDR_Steiger.csv  (Table S1 source)
#   - results/02_mr/MR_significant_FDR005.csv
#   - results/02_mr/MR_nominal_P005.csv
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(TwoSampleMR)
  library(R.utils)
})

# ------------------------------------------------------------------------------
# 0. Configuration & I/O paths (relative to repository root)
# ------------------------------------------------------------------------------
exposure_file <- file.path("results", "01_qc", "OneK1K_exp_main_nonMHC_leadSNP.rds")
outcome_file  <- file.path("data", "finn-b-D3_SARCOIDOSIS.vcf.gz")
out_dir       <- file.path("results", "02_mr")

# Fallback sample counts for FinnGen finn-b-D3_SARCOIDOSIS (IEU OpenGWAS metadata),
# used when the VCF ##SAMPLE header omits TotalCases/TotalControls
default_ncase      <- 2046
default_ncontrol   <- 215712
disease_prevalence <- 0.001

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(exposure_file)) {
  stop("Exposure RDS not found: ", exposure_file,
       "\nPlease run 'scripts/01_sc_eQTL_QC_and_Figure1.R' first.")
}
if (!file.exists(outcome_file)) {
  stop("Outcome VCF not found: ", outcome_file,
       "\nPlease download 'finn-b-D3_SARCOIDOSIS.vcf.gz' from IEU OpenGWAS into 'data/'.")
}

disease_name <- sub("\\.vcf\\.gz$", "", basename(outcome_file))
cat("Exposure file:", exposure_file, "\n")
cat("Outcome file: ", outcome_file, "| Outcome ID:", disease_name, "\n")

# ------------------------------------------------------------------------------
# 1. Load cleaned non-MHC single-cell cis-eQTL exposures
# ------------------------------------------------------------------------------
exp_raw <- readRDS(exposure_file)

exp_dat <- exp_raw %>%
  dplyr::mutate(
    SNP                    = as.character(SNP),
    effect_allele.exposure = toupper(as.character(effect_allele.exposure)),
    other_allele.exposure  = toupper(as.character(other_allele.exposure)),
    beta.exposure          = as.numeric(beta.exposure),
    se.exposure            = as.numeric(se.exposure),
    pval.exposure          = as.numeric(pval.exposure),
    eaf.exposure           = as.numeric(eaf.exposure),
    samplesize.exposure    = as.numeric(samplesize.exposure),
    units.exposure         = "SD",
    exposure               = as.character(exposure),
    id.exposure            = as.character(id.exposure)
  )

# Retain cell-type and genomic metadata for downstream annotation
exp_meta <- exp_dat %>%
  dplyr::select(
    id.exposure, cell_label, lineage, gene_symbol,
    chr_clean, pos_num, F_val, MAF_val
  ) %>%
  dplyr::distinct(id.exposure, .keep_all = TRUE)

target_snps <- unique(exp_dat[["SNP"]])
cat("Loaded exposures:", nrow(exp_dat), "IVs |", length(target_snps), "unique SNPs\n")

# ------------------------------------------------------------------------------
# 2. Memory-efficient OpenGWAS VCF parser (extracts target SNPs only)
# ------------------------------------------------------------------------------
parse_opengwas_vcf <- function(vcf_path, snp_vec, outcome_label,
                               fallback_ncase, fallback_nctrl, prev) {
  con <- gzfile(vcf_path, "rt")
  hdr_lines <- character()
  repeat {
    ln <- readLines(con, n = 1)
    if (length(ln) == 0 || startsWith(ln, "#CHROM")) break
    hdr_lines <- c(hdr_lines, ln)
  }
  close(con)

  sample_line <- hdr_lines[grepl("^##SAMPLE=", hdr_lines)]
  ncase_hdr <- NA_real_
  nctrl_hdr <- NA_real_
  if (length(sample_line) > 0) {
    m_case <- regmatches(sample_line[1], regexpr("TotalCases=[0-9]+", sample_line[1]))
    m_ctrl <- regmatches(sample_line[1], regexpr("TotalControls=[0-9]+", sample_line[1]))
    if (length(m_case) > 0) ncase_hdr <- as.numeric(sub("TotalCases=", "", m_case))
    if (length(m_ctrl) > 0) nctrl_hdr <- as.numeric(sub("TotalControls=", "", m_ctrl))
  }

  if (is.na(ncase_hdr)) ncase_hdr <- fallback_ncase
  if (is.na(nctrl_hdr)) nctrl_hdr <- fallback_nctrl
  cat("Outcome sample size -> Cases:", ncase_hdr, "| Controls:", nctrl_hdr, "\n")

  cat("Reading and filtering target SNPs from outcome VCF...\n")
  vcf_dt <- fread(file = vcf_path, skip = "#CHROM", data.table = TRUE, showProgress = TRUE)
  setnames(vcf_dt, 1, "CHROM")
  study_col <- names(vcf_dt)[ncol(vcf_dt)]

  vcf_sub <- vcf_dt[ID %in% snp_vec]
  rm(vcf_dt)
  invisible(gc())

  if (nrow(vcf_sub) == 0) {
    stop("No exposure SNPs matched in outcome VCF. Verify that IDs are rsIDs.")
  }

  fmt_list <- unique(vcf_sub[["FORMAT"]])
  parsed <- lapply(fmt_list, function(pat) {
    sub_dt <- vcf_sub[FORMAT == pat]
    keys   <- strsplit(pat, ":", fixed = TRUE)[[1]]
    vals   <- tstrsplit(sub_dt[[study_col]], ":", fixed = TRUE, fill = NA)

    get_num <- function(k) {
      idx <- match(k, keys)
      if (is.na(idx) || idx > length(vals)) return(rep(NA_real_, nrow(sub_dt)))
      suppressWarnings(as.numeric(vals[[idx]]))
    }

    lp_val <- get_num("LP")
    ss_val <- get_num("SS")
    nc_val <- get_num("NC")

    nc_final <- ifelse(!is.na(nc_val), nc_val, ncase_hdr)
    ss_final <- ifelse(!is.na(ss_val), ss_val, ncase_hdr + nctrl_hdr)
    ct_final <- ifelse(!is.na(nc_final) & !is.na(ss_final), ss_final - nc_final, nctrl_hdr)

    tibble(
      SNP                   = as.character(sub_dt[["ID"]]),
      chr.outcome           = as.character(sub_dt[["CHROM"]]),
      pos.outcome           = as.numeric(sub_dt[["POS"]]),
      other_allele.outcome  = toupper(as.character(sub_dt[["REF"]])),
      effect_allele.outcome = toupper(as.character(sub_dt[["ALT"]])),
      beta.outcome          = get_num("ES"),
      se.outcome            = get_num("SE"),
      pval.outcome          = ifelse(is.na(lp_val), NA_real_, 10^(-lp_val)),
      eaf.outcome           = get_num("AF"),
      samplesize.outcome    = ss_final,
      ncase.outcome         = nc_final,
      ncontrol.outcome      = ct_final,
      outcome               = outcome_label,
      id.outcome            = outcome_label,
      units.outcome         = "log odds",
      prevalence.outcome    = prev
    )
  })

  dplyr::bind_rows(parsed) %>%
    dplyr::filter(!is.na(beta.outcome), !is.na(se.outcome), !is.na(pval.outcome)) %>%
    dplyr::distinct(SNP, effect_allele.outcome, other_allele.outcome, .keep_all = TRUE)
}

out_dat <- parse_opengwas_vcf(
  vcf_path       = outcome_file,
  snp_vec        = target_snps,
  outcome_label  = disease_name,
  fallback_ncase = default_ncase,
  fallback_nctrl = default_ncontrol,
  prev           = disease_prevalence
)
cat("Matched outcome SNPs:", dplyr::n_distinct(out_dat[["SNP"]]), "\n")

fwrite(out_dat, file.path(out_dir, "outcome_instruments_clean.csv"))

# ------------------------------------------------------------------------------
# 3. Harmonization and Steiger directionality filtering
# ------------------------------------------------------------------------------
cat("Harmonizing exposure and outcome datasets (action = 2)...\n")
dat_harm <- harmonise_data(
  exposure_dat = exp_dat,
  outcome_dat  = out_dat,
  action       = 2
)

dat_keep <- dat_harm %>%
  dplyr::filter(mr_keep == TRUE)

cat("Retained harmonised pairs:", dplyr::n_distinct(dat_keep[["id.exposure"]]),
    "| rows:", nrow(dat_keep), "\n")

dat_for_steiger <- dat_keep %>%
  dplyr::mutate(
    eaf.outcome   = ifelse(is.na(eaf.outcome), eaf.exposure, eaf.outcome),
    pval.exposure = pmax(pval.exposure, 1e-300),
    units.exposure     = "SD",
    units.outcome      = "log odds",
    prevalence.outcome = disease_prevalence
  )

cat("Running Steiger directionality filtering...\n")
sf_all <- steiger_filtering(dat_for_steiger)

# Support both rsq.* (TwoSampleMR >= 0.6) and legacy r2.* column names
r2_exp_col <- intersect(c("rsq.exposure", "r2.exposure"), names(sf_all))[1]
r2_out_col <- intersect(c("rsq.outcome", "r2.outcome"), names(sf_all))[1]

if (is.na(r2_exp_col) || is.na(r2_out_col) || !("steiger_dir" %in% names(sf_all))) {
  stop("Steiger filtering failed to generate expected R2/directionality columns.")
}

steiger_res <- sf_all %>%
  dplyr::mutate(
    r2_exp_tmp = as.numeric(.data[[r2_exp_col]]),
    r2_out_tmp = as.numeric(.data[[r2_out_col]])
  ) %>%
  dplyr::group_by(id.exposure, id.outcome) %>%
  dplyr::summarise(
    r2_exposure_mean = mean(r2_exp_tmp, na.rm = TRUE),
    r2_outcome_mean  = mean(r2_out_tmp, na.rm = TRUE),
    steiger_dir      = all(steiger_dir == TRUE),
    steiger_pval     = max(steiger_pval, na.rm = TRUE),
    .groups          = "drop"
  )

# ------------------------------------------------------------------------------
# 4. Primary MR (Wald ratio) and BH-FDR multiple-testing correction
#    Note: Each non-MHC cell-type-gene pair is instrumented by 1 lead cis-eSNP,
#    so multi-instrument sensitivity estimators (IVW/Egger/median) are N/A.
# ------------------------------------------------------------------------------
cat("Running two-sample MR (Wald ratio)...\n")
mr_res <- mr(dat_keep, method_list = c("mr_wald_ratio"))
or_res <- generate_odds_ratios(mr_res)

or_primary <- or_res %>%
  dplyr::left_join(exp_meta, by = "id.exposure") %>%
  dplyr::left_join(
    dat_keep %>%
      dplyr::group_by(id.exposure) %>%
      dplyr::summarise(
        SNPs_used        = paste(SNP, collapse = ";"),
        pval_outcome_min = min(pval.outcome, na.rm = TRUE),
        .groups          = "drop"
      ),
    by = "id.exposure"
  ) %>%
  dplyr::left_join(steiger_res, by = c("id.exposure", "id.outcome")) %>%
  dplyr::mutate(fdr_global = p.adjust(pval, method = "BH")) %>%
  dplyr::group_by(cell_label) %>%
  dplyr::mutate(fdr_within_cell = p.adjust(pval, method = "BH")) %>%
  dplyr::ungroup() %>%
  dplyr::arrange(pval)

# ------------------------------------------------------------------------------
# 5. Export results and print summary
# ------------------------------------------------------------------------------
fwrite(or_primary, file.path(out_dir, "MR_primary_all_with_FDR_Steiger.csv"))
saveRDS(dat_keep,  file.path(out_dir, "MR_harmonised_data.rds"))

sig_fdr <- or_primary %>%
  dplyr::filter(fdr_global < 0.05, steiger_dir == TRUE)

sig_nom <- or_primary %>%
  dplyr::filter(pval < 0.05, steiger_dir == TRUE)

fwrite(sig_fdr, file.path(out_dir, "MR_significant_FDR005.csv"))
fwrite(sig_nom, file.path(out_dir, "MR_nominal_P005.csv"))

cat("\n==================== Discovery MR Summary ====================\n")
cat("Total harmonized cell-type-gene pairs:", nrow(or_primary), "\n")
cat("Passed Steiger filtering (TRUE):      ",
    sum(or_primary[["steiger_dir"]] == TRUE, na.rm = TRUE), "\n")
cat("Nominal significant (P < 0.05):       ", nrow(sig_nom), "\n")
cat("Within-cell BH-FDR < 0.05:            ",
    sum(or_primary[["fdr_within_cell"]] < 0.05, na.rm = TRUE), "\n")
cat("Global BH-FDR < 0.05 & Steiger TRUE:  ", nrow(sig_fdr), "\n")
cat("Outputs saved to:", normalizePath(out_dir, winslash = "/"), "\n\n")

cat("--- Top 15 Causal Cell-Type-Gene Associations ---\n")
or_primary %>%
  dplyr::select(cell_label, gene_symbol, SNPs_used, or, or_lci95, or_uci95,
                pval, fdr_global, steiger_dir) %>%
  head(15) %>%
  print(n = 15)
