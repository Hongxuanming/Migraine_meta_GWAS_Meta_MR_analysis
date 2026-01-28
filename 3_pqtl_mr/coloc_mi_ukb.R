rm(list = ls())

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(coloc)
  library(SNPlocs.Hsapiens.dbSNP144.GRCh37)
  library(GenomicRanges)
})

pqtl_dir   <- "/public/home/hongxming/sequoia/clump/data/ukb_ppp_pqtl_original"
pqtl_label <- "ukbppp_plasma"
mig_file   <- "/public/home/hongxming/sequoia/migraine/meta/generic-metal/goodone/METAANALYSIS1.TBL"
genes_rdata <- "/public/home/hongxming/sequoia/migraine/data/mi_sig_p_genes_forcoloc.Rdata"

out_dir    <- "/public/home/hongxming/sequoia/migraine/res"
out_prefix <- file.path(out_dir, sprintf("coloc_pqtl_%s_migraine", pqtl_label))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

flank   <- 500000 

N_pqtl  <- 54219
cases   <- 106331
ctrls   <- 1665639
N_mig   <- cases + ctrls
s_mig   <- cases / N_mig

min_snps <- 50 
PP4_thr  <- 0.75

dbsnp_chunk <- 50000

load(genes_rdata)

file_gene <- vapply(all_files, parse_gene_from_fname, FUN.VALUE = character(1))
file_dt <- data.table(file = all_files, gene = file_gene)
file_dt <- file_dt[!is.na(gene)]
file_dt[, gene := as.character(gene)]

file_dt <- file_dt[gene %chin% genes_ukbppp]


message("Matched pQTL files: ", nrow(file_dt), " / genes: ", length(unique(file_dt$gene)))

.pick_col <- function(nms_lower, candidates_lower) {
  hit <- intersect(candidates_lower, nms_lower)
  if (length(hit) == 0) return(NA_character_)
  hit[[1]]
}

read_one_pqtl_file <- function(f, gene_name) {
  dt0 <- tryCatch(
    fread(f, showProgress = FALSE),
    error = function(e) NULL
  )
  if (is.null(dt0) || nrow(dt0) == 0) return(NULL)
  
  nms <- names(dt0)
  nms_lower <- tolower(nms)
  
  col_snp  <- .pick_col(nms_lower, c("snp","rsid","markername","variant","rs","rs_id"))
  col_beta <- .pick_col(nms_lower, c("beta","effect","b"))
  col_se   <- .pick_col(nms_lower, c("se","stderr","stderrormean","sebeta","stderror","stderrs","stderr_beta","stderrb","stderrb1","stderr_b","stderr_b1","stderr_betahat","stderrhat","stderr_"))
  col_p    <- .pick_col(nms_lower, c("pval","p","pvalue","p-value","p_value","metap"))
  col_ea   <- .pick_col(nms_lower, c("effect_allele","allele1","a1","alt","ea"))
  col_oa   <- .pick_col(nms_lower, c("other_allele","allele2","a2","ref","oa"))
  col_eaf  <- .pick_col(nms_lower, c("eaf","freq1","af","freq","allelefreq","effect_allele_freq","alt_af","af_alt"))
  
  must <- c(col_snp, col_beta, col_se, col_p)
  if (any(is.na(must))) {
    message("Skip (missing core cols): ", basename(f))
    return(NULL)
  }
  if (is.na(col_ea) || is.na(col_oa) || is.na(col_eaf)) {
    message("Skip (missing allele/eaf cols): ", basename(f))
    return(NULL)
  }
  
  get_orig_name <- function(lower_name) nms[match(lower_name, nms_lower)]
  
  dt <- data.table(
    gene          = gene_name,
    SNP           = as.character(dt0[[ get_orig_name(col_snp) ]]),
    beta1         = as.numeric(dt0[[ get_orig_name(col_beta) ]]),
    se1           = as.numeric(dt0[[ get_orig_name(col_se) ]]),
    p1            = as.numeric(dt0[[ get_orig_name(col_p) ]]),
    ea1           = toupper(as.character(dt0[[ get_orig_name(col_ea) ]])),
    oa1           = toupper(as.character(dt0[[ get_orig_name(col_oa) ]])),
    eaf1          = as.numeric(dt0[[ get_orig_name(col_eaf) ]])
  )
  
  dt <- dt[!is.na(SNP) & !is.na(beta1) & !is.na(se1) & !is.na(p1) & !is.na(eaf1)]
  dt
}

pq_list <- vector("list", nrow(file_dt))
for (i in seq_len(nrow(file_dt))) {
  f <- file_dt$file[i]
  g <- file_dt$gene[i]
  if (i %% 200 == 0) message("Reading ", i, "/", nrow(file_dt), " ...")
  pq_list[[i]] <- read_one_pqtl_file(f, g)
}
pq <- rbindlist(pq_list, fill = TRUE)
rm(pq_list)


pq <- pq[gene %chin% genes_ukbppp]
pq <- pq[grepl("^rs", SNP)]
pq <- pq[!is.na(beta1) & !is.na(se1) & !is.na(p1) & !is.na(eaf1)]
setorder(pq, gene, SNP, p1)
pq <- unique(pq, by = c("gene","SNP"))


genes2 <- intersect(genes_ukbppp, unique(pq$gene))
message("Genes in pQTL: ", length(genes2))

genes2 <- intersect(genes_ukbppp, unique(pq$gene))
message("Genes in pQTL: ", length(genes2))

gwas0 <- fread(mig_file, showProgress = FALSE)

need_cols2 <- c("MarkerName","Allele1","Allele2","Freq1","P-value","Effect","StdErr")
miss_cols2 <- setdiff(need_cols2, colnames(gwas0))

gwas <- gwas0[, .(
  SNP   = as.character(MarkerName),
  ea2   = toupper(as.character(Allele1)),
  oa2   = toupper(as.character(Allele2)),
  eaf2  = as.numeric(Freq1),
  p2    = as.numeric(`P-value`),
  beta2 = as.numeric(Effect),
  se2   = as.numeric(StdErr)
)]
gwas <- gwas[grepl("^rs", SNP)]
gwas <- gwas[!is.na(beta2) & !is.na(se2) & !is.na(p2)]

pq_snps <- unique(pq$SNP)
gwas <- gwas[SNP %chin% pq_snps]
rm(pq_snps)

snps <- SNPlocs.Hsapiens.dbSNP144.GRCh37

get_pos_dbsnp <- function(rs_vec, chunk = 50000) {
  rs_vec <- unique(rs_vec)
  rs_vec <- rs_vec[grepl("^rs", rs_vec)]
  if (length(rs_vec) == 0) return(data.table(SNP=character(), chr=character(), pos=integer()))
  
  out_list <- vector("list", ceiling(length(rs_vec) / chunk))
  idx <- 1L
  
  for (i in seq(1, length(rs_vec), by = chunk)) {
    v <- rs_vec[i:min(i + chunk - 1L, length(rs_vec))]
    loc <- snpsById(snps, v, ifnotfound = "drop")
    
    if (length(loc) == 0) {
      out_list[[idx]] <- NULL
    } else {
      out_list[[idx]] <- data.table(
        SNP = mcols(loc)$RefSNP_id,
        chr = gsub("^chr", "", as.character(seqnames(loc))),
        pos = as.integer(start(loc))
      )
    }
    idx <- idx + 1L
  }
  
  out <- rbindlist(out_list, fill = TRUE)
  unique(out, by = "SNP")
}

extract_rs <- function(x) {
  x <- as.character(x)
  m <- regexpr("rs[0-9]+", x, perl = TRUE)
  out <- ifelse(m > 0, regmatches(x, m), NA_character_)
  out
}

pq[, SNP := extract_rs(SNP)]
pq <- pq[!is.na(SNP) & grepl("^rs[0-9]+$", SNP)]

setorder(pq, gene, SNP, p1)
pq <- unique(pq, by = c("gene","SNP"))

gwas[, SNP := extract_rs(SNP)]
gwas <- gwas[!is.na(SNP) & grepl("^rs[0-9]+$", SNP)]

all_snps <- unique(c(pq$SNP, gwas$SNP))
pos_df <- get_pos_dbsnp(all_snps, chunk = dbsnp_chunk)

pq   <- merge(pq,   pos_df, by = "SNP", all.x = TRUE)
gwas <- merge(gwas, pos_df, by = "SNP", all.x = TRUE)

pq   <- pq[!is.na(chr) & !is.na(pos)]
gwas <- gwas[!is.na(chr) & !is.na(pos)]


is_palindromic <- function(a1, a2) {
  (a1 == "A" & a2 == "T") | (a1 == "T" & a2 == "A") |
    (a1 == "C" & a2 == "G") | (a1 == "G" & a2 == "C")
}

harmonise_pqtl_gwas <- function(pq_reg, gwas_reg, maf_tol = 0.08) {

  stopifnot(nrow(pq_reg) == nrow(gwas_reg))
  stopifnot(all(pq_reg$SNP == gwas_reg$SNP))
  
  dt <- data.table(
    SNP   = pq_reg$SNP,
    ea1   = pq_reg$ea1, oa1 = pq_reg$oa1, eaf1 = pq_reg$eaf1, beta1 = pq_reg$beta1, se1 = pq_reg$se1, p1 = pq_reg$p1,
    ea2   = gwas_reg$ea2, oa2 = gwas_reg$oa2, eaf2 = gwas_reg$eaf2, beta2 = gwas_reg$beta2, se2 = gwas_reg$se2, p2 = gwas_reg$p2
  )

  ok_base <- function(x) x %in% c("A","C","G","T")
  keep_base <- ok_base(dt$ea1) & ok_base(dt$oa1) & ok_base(dt$ea2) & ok_base(dt$oa2)
  dt <- dt[keep_base]
  if (nrow(dt) == 0) return(NULL)

  same <- (dt$ea1 == dt$ea2 & dt$oa1 == dt$oa2)
  swap <- (dt$ea1 == dt$oa2 & dt$oa1 == dt$ea2)

  dt[swap, `:=`(beta2 = -beta2, eaf2 = 1 - eaf2)]

  dt <- dt[same | swap]
  if (nrow(dt) == 0) return(NULL)

  pal <- is_palindromic(dt$ea1, dt$oa1)
  if (any(pal)) {
    maf1 <- pmin(dt$eaf1, 1 - dt$eaf1)
    maf2 <- pmin(dt$eaf2, 1 - dt$eaf2)
    bad_pal <- pal & (maf1 > 0.42 | maf2 > 0.42 | abs(dt$eaf1 - dt$eaf2) > maf_tol)
    dt <- dt[!bad_pal]
  }

  dt <- dt[!is.na(eaf1) & !is.na(eaf2)]
  if (nrow(dt) == 0) return(NULL)
  
  return(dt)
}

run_coloc_one_gene_pqtl <- function(gene_id, pq_dt, gwas_dt,
                                    flank = 5e5,
                                    N_pqtl = 1,
                                    N_mig = 1,
                                    s_mig = 0.1,
                                    min_snps = 50) {
  
  pg <- pq_dt[gene == gene_id & !is.na(chr) & !is.na(pos)]
  if (nrow(pg) == 0) return(NULL)

  lead <- pg[which.min(p1)]
  chr0 <- as.character(lead$chr[1])
  cen  <- as.integer(lead$pos[1])
  
  region_start <- max(0L, cen - as.integer(flank))
  region_end   <- cen + as.integer(flank)
  
  pg_reg <- pg[chr == chr0 & pos >= region_start & pos <= region_end]
  gw_reg <- gwas_dt[chr == chr0 & pos >= region_start & pos <= region_end]
  
  if (nrow(pg_reg) == 0 || nrow(gw_reg) == 0) return(NULL)
  
  common <- intersect(pg_reg$SNP, gw_reg$SNP)
  if (length(common) < min_snps) return(NULL)
  
  pg_reg <- pg_reg[SNP %chin% common]
  gw_reg <- gw_reg[SNP %chin% common]
  
  setorder(pg_reg, SNP)
  setorder(gw_reg, SNP)
  gw_reg <- gw_reg[match(pg_reg$SNP, gw_reg$SNP)]
  
  harm <- harmonise_pqtl_gwas(pg_reg, gw_reg)
  if (is.null(harm) || nrow(harm) < min_snps) return(NULL)
  
  maf1 <- pmin(harm$eaf1, 1 - harm$eaf1)
  maf2 <- pmin(harm$eaf2, 1 - harm$eaf2)
  
  dataset1 <- list(
    beta    = harm$beta1,
    varbeta = (harm$se1)^2,
    snp     = harm$SNP,
    MAF     = maf1,
    N       = N_pqtl,
    type    = "quant"
  )
  
  dataset2 <- list(
    beta    = harm$beta2,
    varbeta = (harm$se2)^2,
    snp     = harm$SNP,
    MAF     = maf2,
    N       = N_mig,
    type    = "cc",
    s       = s_mig
  )
  
  res <- coloc.abf(dataset1, dataset2)
  
  out <- data.table(
    gene          = gene_id,
    chr           = chr0,
    region_start  = region_start,
    region_end    = region_end,
    lead_pqtl_SNP = lead$SNP,
    lead_pqtl_p   = lead$p1,
    min_mig_p     = min(gw_reg$p2, na.rm = TRUE),
    nsnp_common_raw  = length(common),
    nsnp_common_used = nrow(harm),
    PP_H0 = as.numeric(res$summary["PP.H0.abf"]),
    PP_H1 = as.numeric(res$summary["PP.H1.abf"]),
    PP_H2 = as.numeric(res$summary["PP.H2.abf"]),
    PP_H3 = as.numeric(res$summary["PP.H3.abf"]),
    PP_H4 = as.numeric(res$summary["PP.H4.abf"])
  )
  
  return(list(summary = out, full = res))
}

coloc_sum_list  <- list()
coloc_full_list <- list()

for (g in genes2) {
  message("Coloc gene: ", g)
  
  tmp <- tryCatch(
    run_coloc_one_gene_pqtl(
      gene_id = g,
      pq_dt = pq,
      gwas_dt = gwas,
      flank = flank,
      N_pqtl = N_pqtl,
      N_mig = N_mig,
      s_mig = s_mig,
      min_snps = min_snps
    ),
    error = function(e) { message("  error: ", e$message); NULL }
  )
  
  if (is.null(tmp)) next
  coloc_sum_list[[g]]  <- tmp$summary
  coloc_full_list[[g]] <- tmp$full
}

coloc_summary <- rbindlist(coloc_sum_list, fill = TRUE)

coloc_summary <- coloc_summary[order(-PP_H4)]

fwrite(coloc_summary, paste0(out_prefix, "_summary_ukb_mi_new.csv"))

coloc_hits <- coloc_summary[PP_H4 > PP4_thr]
fwrite(coloc_hits, paste0(out_prefix, sprintf("_hits_PP4gt%.2f_ukb_mi_new.csv", PP4_thr)))

saveRDS(coloc_full_list, paste0(out_prefix, "_full.rds"))

