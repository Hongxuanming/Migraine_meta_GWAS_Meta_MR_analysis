############################################################
## Coloc: brain eQTL (gene expression, quant)  vs  migraine GWAS (cc)
## Outcome GWAS: METAANALYSIS1.TBL
## eQTL files: 2021-07-23-<tissue>-EUR-80PCs-chr*.txt.gz
############################################################

rm(list = ls())
library(data.table)
library(dplyr)
library(coloc)
library(SNPlocs.Hsapiens.dbSNP144.GRCh37)
library(GenomicRanges)

tissue <- "basalganglia"

eqtl_dir     <- "/public/home/hongxming/sequoia/migraine/data/eqtl_brain"
eqtl_pattern <- "2021-07-23-%s-EUR-30PCs-chr%d.txt.gz"

mig_file   <- "/public/home/hongxming/sequoia/migraine/meta/generic-metal/METAANALYSIS1.TBL"
genes_rdata <- "/public/home/hongxming/sequoia/migraine/data/sig_genes.Rdata"

out_dir <- "/public/home/hongxming/sequoia/migraine/res"
out_prefix <- file.path(out_dir, sprintf("coloc_eqtl_%s_migraine", tissue))

flank   <- 500000

N_eqtl  <- 208
cases   <- 106331
ctrls   <- 1665639
N_mig   <- cases + ctrls
s_mig   <- cases / N_mig

min_snps      <- 50
p_eqtl_filter <- NULL 

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

########################
load(genes_rdata)
if (!exists("mi_genes")) stop("Rdata 里没找到对象 mi_genes")

########################
eqtl_cols <- c("GeneSymbol","SNP","SNPAlleles","SNPEffectAllele","SNPEffectAlleleFreq",
               "MetaBeta","MetaSE","MetaP")

eqtl_list <- vector("list", 22)

for (chr in 1:22) {
  f <- file.path(eqtl_dir, sprintf(eqtl_pattern, tissue, chr))
  message("Reading eQTL chr", chr, ": ", f)

  dt <- fread(f, sep = "\t", select = eqtl_cols, showProgress = FALSE)

  if (!is.null(p_eqtl_filter)) dt <- dt[MetaP < p_eqtl_filter]

  dt <- dt[GeneSymbol %chin% mi_genes]
  if (nrow(dt) == 0) {
    eqtl_list[[chr]] <- NULL
    next
  }

  tmp <- tstrsplit(dt$SNP, ":", fixed = TRUE, fill = NA)
  dt[, chr := gsub("^chr", "", tmp[[1]])]
  dt[, pos := as.integer(tmp[[2]])]
  dt[, SNP := tmp[[3]]]

  dt <- dt[!is.na(SNP) & grepl("^rs", SNP)]
  dt[, MetaP := as.numeric(MetaP)]
  dt[, MetaBeta := as.numeric(MetaBeta)]
  dt[, MetaSE := as.numeric(MetaSE)]
  dt[, SNPEffectAlleleFreq := as.numeric(SNPEffectAlleleFreq)]

  setorder(dt, GeneSymbol, SNP, MetaP)
  dt <- unique(dt, by = c("GeneSymbol","SNP"))

  eqtl_list[[chr]] <- dt
}

eqtl_all <- rbindlist(eqtl_list, fill = TRUE)
rm(eqtl_list)
mi_genes2 <- intersect(mi_genes, unique(eqtl_all$GeneSymbol))
message("Genes in eQTL: ", length(mi_genes2))

########################
gwas2 <- fread(mig_file, showProgress = FALSE)
gwas2 <- gwas2[, .(SNP = MarkerName,
                   ea2 = Allele1,
                   oa2 = Allele2,
                   eaf2 = Freq1,
                   p2 = `P-value`,
                   beta2 = Effect,
                   se2 = StdErr)]

gwas2 <- gwas2[grepl("^rs", SNP)]
gwas2[, `:=`(p2 = as.numeric(p2),
             beta2 = as.numeric(beta2),
             se2 = as.numeric(se2),
             eaf2 = as.numeric(eaf2))]

eqtl_snps <- unique(eqtl_all$SNP)
gwas2 <- gwas2[SNP %chin% eqtl_snps]
rm(eqtl_snps)

snps <- SNPlocs.Hsapiens.dbSNP144.GRCh37
rs_vec <- unique(gwas2$SNP)
loc <- snpsById(snps, rs_vec, ifnotfound = "drop")

pos_df <- data.frame(
  SNP = mcols(loc)$RefSNP_id,
  chr = as.character(seqnames(loc)),
  pos = start(loc),
  stringsAsFactors = FALSE
)

gwas2 <- gwas2 %>%
  left_join(pos_df, by = "SNP") %>%
  as.data.table()

gwas2 <- gwas2[!is.na(chr) & !is.na(pos)]
gwas2[, chr := gsub("^chr", "", chr)]
gwas2[, pos := as.integer(pos)]

########################
run_coloc_one_gene <- function(gene, eqtl_dt, gwas_dt,
                               flank = 5e5,
                               N_eqtl = 2683,
                               N_mig = 1,
                               s_mig = 0.1,
                               min_snps = 50) {

  eg <- eqtl_dt[GeneSymbol == gene & !is.na(chr) & !is.na(pos)]
  if (nrow(eg) == 0) return(NULL)

  lead <- eg[which.min(MetaP)]
  chr0 <- as.character(lead$chr[1])
  cen  <- as.integer(lead$pos[1])

  region_start <- max(0L, cen - as.integer(flank))
  region_end   <- cen + as.integer(flank)

  eg_reg <- eg[chr == chr0 & pos >= region_start & pos <= region_end]
  gw_reg <- gwas_dt[chr == chr0 & pos >= region_start & pos <= region_end]

  if (nrow(eg_reg) == 0 || nrow(gw_reg) == 0) return(NULL)

  common <- intersect(eg_reg$SNP, gw_reg$SNP)
  if (length(common) < min_snps) return(NULL)

  eg_reg <- eg_reg[SNP %chin% common]
  gw_reg <- gw_reg[SNP %chin% common]

  setorder(eg_reg, SNP)
  setorder(gw_reg, SNP)
  gw_reg <- gw_reg[match(eg_reg$SNP, gw_reg$SNP)]

  maf1 <- pmin(eg_reg$SNPEffectAlleleFreq, 1 - eg_reg$SNPEffectAlleleFreq)
  maf2 <- pmin(gw_reg$eaf2, 1 - gw_reg$eaf2)

  dataset1 <- list(
    beta    = eg_reg$MetaBeta,
    varbeta = (eg_reg$MetaSE)^2,
    snp     = eg_reg$SNP,
    MAF     = maf1,
    N       = N_eqtl,
    type    = "quant"
  )

  dataset2 <- list(
    beta    = gw_reg$beta2,
    varbeta = (gw_reg$se2)^2,
    snp     = gw_reg$SNP,
    MAF     = maf2,
    N       = N_mig,
    type    = "cc",
    s       = s_mig
  )

  ## coloc
  res <- coloc.abf(dataset1, dataset2)

  out <- data.table(
    gene         = gene,
    chr          = chr0,
    region_start = region_start,
    region_end   = region_end,
    lead_eqtl_SNP = lead$SNP,
    lead_eqtl_p   = lead$MetaP,
    min_mig_p     = min(gw_reg$p2, na.rm = TRUE),
    nsnp_common   = length(common),
    PP_H0 = as.numeric(res$summary["PP.H0.abf"]),
    PP_H1 = as.numeric(res$summary["PP.H1.abf"]),
    PP_H2 = as.numeric(res$summary["PP.H2.abf"]),
    PP_H3 = as.numeric(res$summary["PP.H3.abf"]),
    PP_H4 = as.numeric(res$summary["PP.H4.abf"])
  )

  return(list(summary = out, full = res))
}

coloc_sum_list <- list()
coloc_full_list <- list()

for (g in mi_genes2) {
  message("Coloc gene: ", g)
  tmp <- tryCatch(
    run_coloc_one_gene(
      gene = g,
      eqtl_dt = eqtl_all,
      gwas_dt = gwas2,
      flank = flank,
      N_eqtl = N_eqtl,
      N_mig = N_mig,
      s_mig = s_mig,
      min_snps = min_snps
    ),
    error = function(e) NULL
  )

  if (is.null(tmp)) next
  coloc_sum_list[[g]]  <- tmp$summary
  coloc_full_list[[g]] <- tmp$full
}

coloc_summary <- rbindlist(coloc_sum_list, fill = TRUE)

coloc_summary <- coloc_summary[order(-PP_H4)]
fwrite(coloc_summary, paste0(out_prefix, "_ma_summary.csv"))

coloc_hits <- coloc_summary[PP_H4 > 0.75]
fwrite(coloc_hits, paste0(out_prefix, "_ma_hits_PP4gt0.75.csv"))
