rm(list = ls())

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(TwoSampleMR)
  library(MendelianRandomization)
})

outcome_id   <- "mi"
outcome_name <- "mi"

ncase_outcome    <- 106331
ncontrol_outcome <- 1665639

N_exposure <- 35559

drop_outcome_gwsig <- FALSE
outcome_gwsig_p    <- 5e-08

clump_r2 <- 0.001
clump_kb <- 10000
bfile_1kg_eur <- "/public/home/hongxming/Godmc/clump/1kg.v3/EUR"

get_N_eff <- function(ncase, ncontrol){
  4 / (1/ncase + 1/ncontrol)
}

calc_r2 <- function(beta, se, eaf, n){
  num <- 2 * (beta^2) * eaf * (1 - eaf)
  den <- num + 2 * (se^2) * n * eaf * (1 - eaf)
  r2  <- num / den
  return(r2)
}

snp_MS_raw <- data.table::fread(
  "/public/home/hongxming/sequoia/migraine/meta/generic-metal/goodone/METAANALYSIS1.TBL"
)

genes <- sort(unique(decode$gene))

snp_MS <- snp_MS_raw %>%
  dplyr::rename(
    SNP                 = MarkerName,
    beta.outcome        = Effect,
    se.outcome          = StdErr,
    pval.outcome        = `P-value`,
    eaf.outcome         = Freq1,
    effect_allele.outcome = Allele1,
    other_allele.outcome  = Allele2
  ) %>%
  dplyr::mutate(
    id.outcome = outcome_id,
    outcome    = outcome_name
  ) %>%
  dplyr::distinct(SNP, .keep_all = TRUE)

N_out_eff <- get_N_eff(ncase_outcome, ncontrol_outcome)

result <- data.frame(
  gene = genes,
  method = NA_character_,
  nsnp_presteiger = NA_integer_,
  nsnp = NA_integer_,
  b = NA_real_,
  se = NA_real_,
  pval = NA_real_,
  OR = NA_real_,
  OR_lci95 = NA_real_,
  OR_uci95 = NA_real_,
  Q = NA_real_,
  Q_pval = NA_real_,
  egger_intercept = NA_real_,
  egger_pval = NA_real_,
  steiger_kept = NA_integer_,
  steiger_dropped = NA_integer_,
  stringsAsFactors = FALSE
)

for (i in seq_along(genes)) {
  g <- genes[i]

  tryCatch({

    exposure_data <- decode %>%
      dplyr::filter(gene == g)
    if (nrow(exposure_data) == 0) stop("No SNPs after F>10 filtering")

    a <- intersect(exposure_data$SNP, snp_MS$SNP)
    exposure_data <- exposure_data %>% dplyr::filter(SNP %in% a) %>% dplyr::distinct(SNP, .keep_all = TRUE)
    outcome_data  <- snp_MS %>% dplyr::filter(SNP %in% a) %>% dplyr::distinct(SNP, .keep_all = TRUE)

    if (nrow(exposure_data) == 0 || nrow(outcome_data) == 0) stop("No overlapping SNPs")

    dat_harmed <- TwoSampleMR::harmonise_data(exposure_data, outcome_data, action = 2)

    if (isTRUE(drop_outcome_gwsig)) {
      dat_harmed <- dat_harmed[as.numeric(dat_harmed$pval.outcome) > outcome_gwsig_p, ]
    }

    outTab_mr <- dat_harmed[dat_harmed$mr_keep == TRUE, ]
    outTab_mr <- as.data.frame(outTab_mr)
    rownames(outTab_mr) <- NULL

    if (nrow(outTab_mr) == 0) stop("No SNPs after harmonise/mr_keep")

    outTab_mr$samplesize.outcome  <- N_out_eff
    outTab_mr$samplesize.exposure <- N_exposure

    outTab_mr$eaf.outcome <- ifelse(is.na(outTab_mr$eaf.outcome), outTab_mr$eaf.exposure, outTab_mr$eaf.outcome)

    outTab_mr$R2.exposure <- calc_r2(outTab_mr$beta.exposure, outTab_mr$se.exposure,
                                    outTab_mr$eaf.exposure, outTab_mr$samplesize.exposure)

    outTab_mr$R2.outcome  <- calc_r2(outTab_mr$beta.outcome, outTab_mr$se.outcome,
                                    outTab_mr$eaf.outcome, outTab_mr$samplesize.outcome)

    outTab_mr$steiger_dir <- (outTab_mr$R2.exposure > outTab_mr$R2.outcome)

    nsnp_pre <- nrow(outTab_mr)
    n_drop   <- sum(!outTab_mr$steiger_dir, na.rm = TRUE)

    outTab_mr <- outTab_mr[outTab_mr$steiger_dir & !is.na(outTab_mr$steiger_dir), ]

    if (nrow(outTab_mr) == 0) stop("No SNPs after Steiger filtering")

    mr_res <- TwoSampleMR::mr(outTab_mr)
    mr_res <- as.data.frame(mr_res)

    mr_ivw  <- mr_res[mr_res$method == "Inverse variance weighted", , drop = FALSE]
    mr_wald <- mr_res[mr_res$method == "Wald ratio", , drop = FALSE]

    if (nrow(mr_ivw) == 1) {
      pick <- mr_ivw
    } else if (nrow(mr_wald) == 1) {
      pick <- mr_wald
    } else {
      pick <- mr_res[1, , drop = FALSE]
    }

    or_tab <- TwoSampleMR::generate_odds_ratios(pick)

    heterTab <- tryCatch(TwoSampleMR::mr_heterogeneity(outTab_mr), error = function(e) NULL)
    pleioTab <- tryCatch(TwoSampleMR::mr_pleiotropy_test(outTab_mr), error = function(e) NULL)

    Q_val <- NA_real_; Q_p <- NA_real_
    if (!is.null(heterTab) && nrow(heterTab) > 0) {
      heter_ivw <- heterTab[heterTab$method == "Inverse variance weighted", , drop = FALSE]
      if (nrow(heter_ivw) == 1) {
        Q_val <- heter_ivw$Q
        Q_p   <- heter_ivw$Q_pval
      }
    }

    egger_int <- NA_real_; egger_p <- NA_real_
    if (!is.null(pleioTab) && nrow(pleioTab) == 1) {
      egger_int <- pleioTab$egger_intercept
      egger_p   <- pleioTab$pval
    }

    result$method[i]         <- pick$method
    result$nsnp_presteiger[i] <- nsnp_pre
    result$nsnp[i]           <- pick$nsnp
    result$b[i]              <- pick$b
    result$se[i]             <- pick$se
    result$pval[i]           <- pick$pval

    result$OR[i]      <- or_tab$or
    result$OR_lci95[i] <- or_tab$or_lci95
    result$OR_uci95[i] <- or_tab$or_uci95

    result$Q[i]       <- Q_val
    result$Q_pval[i]  <- Q_p
    result$egger_intercept[i] <- egger_int
    result$egger_pval[i]      <- egger_p
    result$steiger_kept[i]    <- nrow(outTab_mr)
    result$steiger_dropped[i] <- n_drop

  }, error = function(e) {
    message(sprintf("Gene %s (%d/%d) error: %s", g, i, length(genes), e$message))
  })
}

message(sprintf("P<0.05 genes: %d", sum(result$pval < 0.05, na.rm = TRUE)))

write.csv(
  result,
  file = "/public/home/hongxming/sequoia/migraine/res/mr_results_genes_mi_pqtl_all_with_steiger_heter_pleio_decode_0001_new.csv",
  row.names = FALSE
)

