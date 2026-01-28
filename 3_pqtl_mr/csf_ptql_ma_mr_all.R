rm(list = ls())

load('/public/home/hongxming/sequoia/migraine/data/mi_target.Rdata')

source("/public/home/hongxming/sequoia/migraine/data/eaf值获取.R")
library(MendelianRandomization)
library(TwoSampleMR)
library(MVMR)
library(VariantAnnotation)
library(gwasglue)
library(data.table)
library(dplyr)
library(tidyr)
snp_MS_res <- data.table::fread("/public/home/hongxming/sequoia/migraine/meta/generic-metal/METAANALYSIS1.TBL")
result <- data.frame(targets = targets, method = NA, nsnp = NA, b = NA, pval = NA, Q = NA, Q_pval = NA, stringsAsFactors = FALSE)
for (i in 1:length(targets)) {
  tryCatch({
    exposure_data1 <- fread(pqtl_path)
    exposure_data1 <- exposure_data1%>%
      dplyr::rename(beta.exposure=beta,
                    se.exposure=se,
                    pval.exposure=pval,
                    effect_allele.exposure=effect_allele,
                    other_allele.exposure=other_allele,
                    SNP = SNP,
                    eaf.exposure = eaf) 
    exposure_data <- exposure_data1 %>%
      dplyr::filter(pval.exposure < 1e-07)
    exposure_data <- exposure_data %>%
      dplyr::select(SNP,beta.exposure,se.exposure,pval.exposure,effect_allele.exposure,other_allele.exposure,eaf.exposure)
    exposure_data$exposure <- targets[i]
    exposure_data$"id.exposure" <- targets[i]
    exposure_data$samplesize.exposure <- 835
    expo_clump <- ieugwasr::ld_clump(dplyr::tibble(rsid=exposure_data$SNP, pval=exposure_data$pval.exposure),
                                     clump_r2 = 0.001,
                                     clump_p = 1,
                                     clump_kb = 10000,
                                     plink_bin = plinkbinr::get_plink_exe(),
                                     bfile = "/public/home/hongxming/Godmc/clump/1kg.v3/EUR",pop = "EUR")
    exposure_data <- exposure_data%>%
      dplyr::filter(SNP%in%expo_clump$rsid)
    dat <- exposure_data
    dat$beta.exposure <- as.numeric(dat$beta.exposure)
    dat$se.exposure <- as.numeric(dat$se.exposure)
    dat <- SNP2eaf(dat)
    dat$R2<-(2*dat$beta.exposure*dat$beta.exposure*dat$eaf.exposure*(1-dat$eaf.exposure)/(2*dat$beta.exposure*dat$beta.exposure*dat$eaf.exposure*(1-dat$eaf.exposure)+2*dat$se.exposure*dat$se.exposure*dat$samplesize.exposure*dat$eaf.exposure*(1-dat$eaf.exposure)))     #????R2
    dat$F<-dat$R2*(dat$samplesize.exposure-2)/(1-dat$R2) 
    outTab_F=dat[as.numeric(dat$F)>10,]
    exposure_dat <- outTab_F
    snp_MS <- snp_MS_res %>%
      dplyr::rename(SNP = "MarkerName") %>% dplyr::rename(effect_allele.exposure = Allele1,
                                                          other_allele.exposure = Allele2)
    a <- intersect(exposure_dat$SNP,snp_MS$SNP)
    exposure_dat <- exposure_dat%>%
      dplyr::filter(SNP%in%a)%>%
      distinct(SNP,.keep_all = T)
    exposure_dat$"id.exposure" <- exposure_dat$exposure
    snp_MS <- snp_MS%>%
      dplyr::filter(SNP %in% a)%>%
      distinct(SNP,.keep_all = T)
    snp_MS <- snp_MS%>%
      dplyr::mutate("id.outcome"="mi",
                    outcome="mi")%>%
      dplyr::rename(beta.outcome=Effect,
                    se.outcome=StdErr,
                    pval.outcome=`P-value`,
                    eaf.outcome=Freq1,
                    effect_allele.outcome=effect_allele.exposure,
                    other_allele.outcome=other_allele.exposure)
    dat_harmed=harmonise_data(exposure_dat, snp_MS)
    dat_harmed=dat_harmed[as.numeric(dat_harmed$pval.outcome)>5e-08,]
    outTab_mr=dat_harmed[dat_harmed$mr_keep=="TRUE",]
    rownames(outTab_mr) <- NULL
    mrResult =mr(outTab_mr)
    mrTab=generate_odds_ratios(mrResult)
    heterTab <- tryCatch(
      TwoSampleMR::mr_heterogeneity(outTab_mr),
      error = function(e) NULL
    )
    result[i,2] <- ifelse(nrow(mrTab)==5,mrTab[3,5],mrTab[1,5])
    result[i,3] <- ifelse(nrow(mrTab)==5,mrTab[3,6],mrTab[1,6])
    result[i,4] <- ifelse(nrow(mrTab)==5,mrTab[3,7],mrTab[1,7])
    result[i,5] <- ifelse(nrow(mrTab)==5,mrTab[3,9],mrTab[1,9])
    result[i,6] <- ifelse(!is.null(heterTab) && nrow(heterTab) > 0,heterTab[2,6],NA)
    result[i,7] <- ifelse(!is.null(heterTab) && nrow(heterTab) > 0,heterTab[2,8],NA)
    
  }, error = function(e) {print(paste("error",i,sep=" "))})
}
result
write.csv(result,file = '/public/home/hongxming/sequoia/migraine/res/mr_results_csf_pqtl_migraine_new.csv')
write.csv(result,file = '/public/home/hongxming/sequoia/migraine/res/mr_results_csf_pqtl_ma_new.csv')
