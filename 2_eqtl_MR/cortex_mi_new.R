rm(list = ls())

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(TwoSampleMR)
})

eqtl_prefix <- "/public/home/hongxming/sequoia/migraine/data/eqtl_brain/2021-07-23-cortex-EUR-80PCs-chr"

gwas_file <- "/public/home/hongxming/sequoia/migraine/meta/generic-metal/goodone/METAANALYSIS1.TBL"

bfile_1kg_eur <- "/public/home/hongxming/Godmc/clump/1kg.v3/EUR"

N_exposure <- 2683

ncase_outcome    <- 106331
ncontrol_outcome <- 1665639

drop_outcome_gwsig <- FALSE
outcome_gwsig_p    <- 5e-08

clump_r2 <- 0.001
clump_kb <- 10000

pthresh_strict <- 5e-8
pthresh_relax  <- 5e-8

get_N_eff <- function(ncase, ncontrol){
  4 / (1/ncase + 1/ncontrol)
}

calc_r2 <- function(beta, se, eaf, n){
  num <- 2 * (beta^2) * eaf * (1 - eaf)
  den <- num + 2 * (se^2) * n * eaf * (1 - eaf)
  r2  <- num / den
  return(r2)
}

get_ivw_random_available <- function(){
  ml <- tryCatch(TwoSampleMR::mr_method_list(), error = function(e) NULL)
  if (is.null(ml)) return(FALSE)
  txt <- paste(capture.output(print(ml)), collapse = "\n")
  any(grepl("random", txt, ignore.case = TRUE)) && any(grepl("ivw", txt, ignore.case = TRUE))
}

ivw_random_supported <- get_ivw_random_available()

chr_data_list <- vector("list", 22)
for (chr in 1:22) {
  file_path <- paste0(eqtl_prefix, chr, ".txt.gz")
  chr_data <- fread(file_path, sep = "\t")
  chr_data <- subset(chr_data, MetaP < pthresh_relax)
  chr_data_list[[chr]] <- chr_data
}
combined_data <- rbindlist(chr_data_list)
rm(chr_data_list)

load("/public/home/hongxming/sequoia/migraine/data/sig_genes.Rdata")
mi_genes <- unique(mi_genes)
mi_genes <- mi_genes[mi_genes %in% combined_data$GeneSymbol]
combined_data <- subset(combined_data, GeneSymbol %in% mi_genes)

combined_data$SNP <- sapply(strsplit(combined_data$SNP, ":"), function(x) x[3])

combined_data$other_allele <- sapply(seq_len(nrow(combined_data)), function(i) {
  alleles <- unlist(strsplit(combined_data$SNPAlleles[i], "/"))
  ea <- combined_data$SNPEffectAllele[i]
  other <- alleles[alleles != ea]
  if (length(other) == 0) return(NA_character_)
  other[1]
})

snp_MS_raw <- fread(gwas_file)

snp_MS <- snp_MS_raw %>%
  dplyr::rename(
    SNP = MarkerName,
    beta.outcome = Effect,
    se.outcome   = StdErr,
    pval.outcome = `P-value`,
    eaf.outcome  = Freq1,
    effect_allele.outcome = Allele1,
    other_allele.outcome  = Allele2
  ) %>%
  dplyr::mutate(
    id.outcome = "mi",
    outcome    = "mi"
  ) %>%
  dplyr::distinct(SNP, .keep_all = TRUE)

N_out_eff <- get_N_eff(ncase_outcome, ncontrol_outcome)

result <- data.frame(
  gene = mi_genes,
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

for (i in seq_along(mi_genes)) {
  g <- mi_genes[i]

  tryCatch({

    exposure_data1 <- combined_data %>%
      dplyr::filter(GeneSymbol == g) %>%
      dplyr::transmute(
        SNP = SNP,
        beta.exposure = as.numeric(MetaBeta),
        se.exposure   = as.numeric(MetaSE),
        pval.exposure = as.numeric(MetaP),
        effect_allele.exposure = SNPEffectAllele,
        other_allele.exposure  = other_allele,
        eaf.exposure  = as.numeric(SNPEffectAlleleFreq),
        exposure      = g,
        id.exposure   = g,
        samplesize.exposure = N_exposure
      ) %>%
      dplyr::distinct(SNP, .keep_all = TRUE)

    if (nrow(exposure_data1) == 0) stop("No eQTL rows for this gene")

    exposure_data <- exposure_data1 %>% dplyr::filter(pval.exposure < pthresh_strict)
    if (nrow(exposure_data) <= 1) {
      exposure_data <- exposure_data1 %>% dplyr::filter(pval.exposure < pthresh_relax)
    }
    if (nrow(exposure_data) == 0) stop("No SNPs after p-thresholding")

    expo_clump <- ieugwasr::ld_clump(
      dplyr::tibble(rsid = exposure_data$SNP, pval = exposure_data$pval.exposure),
      clump_r2  = clump_r2,
      clump_p   = 1,
      clump_kb  = clump_kb,
      plink_bin = plinkbinr::get_plink_exe(),
      bfile     = bfile_1kg_eur,
      pop       = "EUR"
    )
    exposure_data <- exposure_data %>% dplyr::filter(SNP %in% expo_clump$rsid)
    if (nrow(exposure_data) == 0) stop("No SNPs after clumping")

    exposure_data$R2 <- calc_r2(exposure_data$beta.exposure, exposure_data$se.exposure,
                               exposure_data$eaf.exposure, exposure_data$samplesize.exposure)
    exposure_data$F  <- exposure_data$R2 * (exposure_data$samplesize.exposure - 2) / (1 - exposure_data$R2)
    exposure_data <- exposure_data %>% dplyr::filter(!is.na(F) & F > 10)
    if (nrow(exposure_data) == 0) stop("No SNPs after F>10 filtering")

    a <- intersect(exposure_data$SNP, snp_MS$SNP)
    exposure_data <- exposure_data %>% dplyr::filter(SNP %in% a) %>% dplyr::distinct(SNP, .keep_all = TRUE)
    outcome_data  <- snp_MS %>% dplyr::filter(SNP %in% a) %>% dplyr::distinct(SNP, .keep_all = TRUE)
    if (nrow(exposure_data) == 0 || nrow(outcome_data) == 0) stop("No overlapping SNPs with outcome")

    dat_harmed <- TwoSampleMR::harmonise_data(exposure_data, outcome_data, action = 2)
    if (isTRUE(drop_outcome_gwsig)) {
      dat_harmed <- dat_harmed[as.numeric(dat_harmed$pval.outcome) > outcome_gwsig_p, ]
    }

    outTab_mr <- dat_harmed[dat_harmed$mr_keep == TRUE, ]
    outTab_mr <- as.data.frame(outTab_mr)
    rownames(outTab_mr) <- NULL
    if (nrow(outTab_mr) == 0) stop("No SNPs after harmonise/mr_keep")

    outTab_mr$samplesize.exposure <- N_exposure
    outTab_mr$samplesize.outcome  <- N_out_eff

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

    mr_res <- TwoSampleMR::mr(outTab_mr)
    mr_res <- as.data.frame(mr_res)

    mr_ivw  <- mr_res[mr_res$method == "Inverse variance weighted", , drop = FALSE]
    mr_wald <- mr_res[mr_res$method == "Wald ratio", , drop = FALSE]

    mr_ivw_random <- mr_res[grepl("^Inverse variance weighted", mr_res$method) & grepl("random", mr_res$method, ignore.case = TRUE), , drop = FALSE]

    pick <- NULL
    if (nrow(mr_wald) == 1 && nrow(outTab_mr) == 1) {
      pick <- mr_wald
    } else {

      if (!is.na(Q_p) && Q_p < 0.05 && nrow(mr_ivw_random) >= 1) {
        pick <- mr_ivw_random[1, , drop = FALSE]
      } else if (nrow(mr_ivw) == 1) {
        pick <- mr_ivw
      } else if (nrow(mr_ivw_random) >= 1) {
        pick <- mr_ivw_random[1, , drop = FALSE]
      } else if (nrow(mr_res) >= 1) {
        pick <- mr_res[1, , drop = FALSE]
      }
    }

    if (is.null(pick) || nrow(pick) == 0) stop("No MR result could be selected")

    # OR（适用于二分类 outcome）
    or_tab <- TwoSampleMR::generate_odds_ratios(pick)

    ## ---- 写结果 ----
    result$method[i]          <- pick$method
    result$nsnp_presteiger[i] <- nsnp_pre
    result$nsnp[i]            <- pick$nsnp
    result$b[i]               <- pick$b
    result$se[i]              <- pick$se
    result$pval[i]            <- pick$pval

    result$OR[i]              <- or_tab$or
    result$OR_lci95[i]        <- or_tab$or_lci95
    result$OR_uci95[i]        <- or_tab$or_uci95

    result$Q[i]               <- Q_val
    result$Q_pval[i]          <- Q_p
    result$egger_intercept[i] <- egger_int
    result$egger_pval[i]      <- egger_p

    result$steiger_kept[i]    <- nrow(outTab_mr)
    result$steiger_dropped[i] <- n_drop

  }, error = function(e) {
    message(sprintf("Gene %s (%d/%d) error: %s", g, i, length(mi_genes), e$message))
  })
}

message(sprintf("P<0.05 genes: %d", sum(result$pval < 0.05, na.rm = TRUE)))

write.csv(
  result,
  file = "/public/home/hongxming/sequoia/migraine/res/mr_eqtl_cortex_mi_new_with_steiger_heter_pleio_new.csv",
  row.names = FALSE
)
