library(data.table)
library(dplyr)
library(ieugwasr)
library(plinkbinr)
library(TwoSampleMR)
mvp_g <- data.table::fread('/public/home/hongxming/sequoia/migraine/data/GCST90475837.tsv.gz')
colnames(mvp_g)
mvp_g$samplesize <- 437667
mvp_g$beta <- log(mvp_g$odds_ratio)
z_abs <- qnorm(mvp_g$p_value / 2, lower.tail = FALSE)
mvp_g$z <- sign(mvp_g$beta) * z_abs
mvp_g$se <- abs(mvp_g$beta) / pmax(abs(mvp_g$z), .Machine$double.eps)
# mvp_g <- subset(mvp_g,abs(beta) <= 10 & se <= 10 & !is.na(se))
mvp_g <- data.frame(mvp_g)
mvp_g <- mvp_g[complete.cases(mvp_g),]
mvp_g = TwoSampleMR::format_data(
  mvp_g,  type="outcome",
  snp_col = "rsid",
  beta_col = "beta",
  se_col = "se",
  effect_allele_col = "effect_allele",
  other_allele_col = "other_allele",
  pval_col = "p_value",
  eaf_col = "effect_allele_frequency",
  chr_col = "chromosome",
  pos_col = "base_pair_location",
  samplesize_col = "samplesize")
mvp_g$outcome = 'migraine_mvp'
mvp_g$id.outcome = 'migraine_mvp'
write.table(mvp_g, '/public/home/hongxming/sequoia/migraine/meta/generic-metal/mvp_g_qc.txt', sep='\t', quote=FALSE, row.names=FALSE)

