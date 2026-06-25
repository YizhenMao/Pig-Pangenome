library(tidyverse)
library(coloc)
library(data.table)
library(future)
library(furrr)
library(dplyr)
library(argparse)

# Create argument parser
parser <- ArgumentParser(description = "Single gene colocalization analysis using GWAS and eQTL data")

# Required arguments
parser$add_argument("--query", required = TRUE,
                   help = "Gene ID to analyze")
parser$add_argument("--gwas", required = TRUE,
                   help = "Path to GWAS summary statistics file")
parser$add_argument("--eqtl", required = TRUE,
                   help = "Path to eQTL summary statistics file")
parser$add_argument("--tis", required = TRUE,
                   help = "Tissue name")
parser$add_argument("--trt", required = TRUE,
                   help = "Trait name")
parser$add_argument("--outdir", required = TRUE,
                   help = "Output directory")

# Optional arguments for eQTL column names
parser$add_argument("--eqtl_pval", default = "pval_nominal")
parser$add_argument("--eqtl_beta", default = "slope")
parser$add_argument("--eqtl_se", default = "slope_se")
parser$add_argument("--eqtl_gene", default = "phenotype_id")
parser$add_argument("--eqtl_rsid", default = "variant_id")
parser$add_argument("--eqtl_n", default = "ma_samples")
parser$add_argument("--eqtl_maf", default = "af")

# Optional arguments for GWAS column names
parser$add_argument("--gwas_pval", default = "P")
parser$add_argument("--gwas_beta", default = "BETA")
parser$add_argument("--gwas_se", default = "SE")
parser$add_argument("--gwas_chr", default = "CHR")
parser$add_argument("--gwas_pos", default = "POS")
parser$add_argument("--gwas_ea", default = "A2")
parser$add_argument("--gwas_nea", default = "A1")
parser$add_argument("--gwas_n", default = "N")
parser$add_argument("--gwas_maf", default = "AF1")
parser$add_argument("--gwas_varid", default = "SNP")

parser$add_argument("--pp4_threshold", type = "double", default = 0.01)
parser$add_argument("--verbose", action = "store_true")

args <- parser$parse_args()

# Validate input files
if (!file.exists(args$gwas)) stop("GWAS file not found: ", args$gwas)
if (!file.exists(args$eqtl)) stop("eQTL file not found: ", args$eqtl)

if (!dir.exists(args$outdir)) dir.create(args$outdir, recursive = TRUE)


write_empty_result_and_exit <- function(reason) {

  if (args$verbose) {
    cat("[SKIP]", reason, "\n")
  }

  summary_file <- file.path(
    args$outdir,
    paste0("SUMMARY.", args$query, ".", args$tis, ".coloc.res")
  )

  empty_summary <- data.frame(
    Tissue = args$tis,
    Gene = args$query,
    Trait = args$trt,
    nsnps = 0,
    PP0 = NA,
    PP1 = NA,
    PP2 = NA,
    PP3 = NA,
    PP4 = NA,
    n_significant_snps = 0,
    top_snp = NA,
    top_snp_pp4 = NA,
    Reason = reason
  )

  fwrite(empty_summary, summary_file, sep = "\t")
  quit(save = "no", status = 0)
}

# Read data
gwas <- fread(args$gwas)
eqtl <- fread(args$eqtl)

# Standardize
gwas_std <- gwas %>%
  rename(
    chromosome = !!args$gwas_chr,
    position = !!args$gwas_pos,
    effect_allele = !!args$gwas_ea,
    non_effect_allele = !!args$gwas_nea,
    pvalue = !!args$gwas_pval,
    effect_size = !!args$gwas_beta,
    standard_error = !!args$gwas_se,
    sample_size = !!args$gwas_n,
    frequency = !!args$gwas_maf,
    variant_id = !!args$gwas_varid
  )

eqtl_std <- eqtl %>%
  rename(
    rsid = !!args$eqtl_rsid,
    phenotype_id = !!args$eqtl_gene,
    pval_nominal = !!args$eqtl_pval,
    slope = !!args$eqtl_beta,
    slope_se = !!args$eqtl_se,
    ma_samples = !!args$eqtl_n,
    af = !!args$eqtl_maf
  )


if (!args$query %in% eqtl_std$phenotype_id) {
  write_empty_result_and_exit("Gene not found in eQTL")
}

gene <- eqtl_std[eqtl_std$phenotype_id == args$query, ]


if (nrow(gene) == 0) {
  write_empty_result_and_exit("No eQTL variants for gene")
}

gwas_coloc <- gwas_std
gwas_coloc$rsid <- paste0(
  gwas_coloc$chromosome, "_",
  gwas_coloc$position, "_",
  gwas_coloc$effect_allele, "_",
  gwas_coloc$non_effect_allele
)

gwas_coloc_sig <- gwas_coloc[gwas_coloc$rsid %in% gene$rsid, ]


if (nrow(gwas_coloc_sig) == 0) {
  write_empty_result_and_exit("No overlapping SNPs between GWAS and eQTL")
}

gene.coloc <- list(
  pvalues = gene$pval_nominal,
  beta = gene$slope,
  varbeta = gene$slope_se^2,
  snp = gene$rsid,
  type = "quant",
  N = unique(gene$ma_samples)[1],
  MAF = gene$af
)

gwas.coloc <- list(
  pvalues = gwas_coloc_sig$pvalue,
  beta = gwas_coloc_sig$effect_size,
  varbeta = gwas_coloc_sig$standard_error^2,
  snp = gwas_coloc_sig$rsid,
  type = "quant",
  N = unique(gwas_coloc_sig$sample_size)[1],
  MAF = gwas_coloc_sig$frequency
)

coloc_result <- coloc.abf(gene.coloc, gwas.coloc)

coloc_result$results$rsid <- coloc_result$results$snp

coloc_detailed <- coloc_result$results %>%
  mutate(
    Gene = args$query,
    Tissue = args$tis,
    Trait = args$trt
  ) %>%
  arrange(desc(SNP.PP.H4))

fwrite(
  coloc_detailed,
  file.path(args$outdir, paste0("ALLSNP.", args$query, ".", args$tis, ".coloc.res")),
  sep = "\t"
)

summary_result <- data.frame(
  Tissue = args$tis,
  Gene = args$query,
  Trait = args$trt,
  nsnps = coloc_result$summary[1],
  PP0 = coloc_result$summary[2],
  PP1 = coloc_result$summary[3],
  PP2 = coloc_result$summary[4],
  PP3 = coloc_result$summary[5],
  PP4 = coloc_result$summary[6],
  n_significant_snps = sum(coloc_detailed$SNP.PP.H4 > args$pp4_threshold),
  top_snp = coloc_detailed$rsid[1],
  top_snp_pp4 = coloc_detailed$SNP.PP.H4[1]
)

fwrite(
  summary_result,
  file.path(args$outdir, paste0("SUMMARY.", args$query, ".", args$tis, ".coloc.res")),
  sep = "\t"
)
