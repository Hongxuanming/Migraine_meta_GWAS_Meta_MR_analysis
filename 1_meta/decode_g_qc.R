library(data.table)
library(dplyr)
library(ieugwasr)
library(plinkbinr)
library(TwoSampleMR)
decode_g <- data.table::fread('/public/home/hongxming/sequoia/migraine/data/Migrain_all.cl.txt.gz')
colnames(decode_g)
decode_g$samplesize <- 1334303
decode_g$beta <- log(decode_g$OR)
z_abs <- qnorm(decode_g$P / 2, lower.tail = FALSE)
decode_g$z <- sign(decode_g$beta) * z_abs
decode_g$se <- abs(decode_g$beta) / pmax(abs(decode_g$z), .Machine$double.eps)
# decode_g <- subset(decode_g,abs(beta) <= 10 & se <= 10 & !is.na(se))
decode_g <- decode_g[complete.cases(decode_g),]
decode_g = TwoSampleMR::format_data(
  decode_g,  type="outcome",
  snp_col = "rsID",
  beta_col = "beta",
  se_col = "se",
  effect_allele_col = "EA",
  other_allele_col = "OA",
  pval_col = "P",
  eaf_col = "EAFrq",
  chr_col = "Chr",
  pos_col = "PosB38",
  samplesize_col = "samplesize")
write.table(decode_g, '/public/home/hongxming/sequoia/migraine/meta/generic-metal/decode_g_qc.txt', sep='\t', quote=FALSE, row.names=FALSE)

