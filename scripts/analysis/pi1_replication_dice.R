#!/usr/bin/env Rscript

# pi1 replication of our discovery eQTL in the external DICE (2018) eQTL dataset
#   (Storey's pi1 on matched gene-variant pairs, per discovery subset x DICE cell type)
# Usage: Rscript pi1_replication_dice.R <discovery_subset> <result_dir>
#   (run inside an R environment providing tidyverse, data.table, qvalue)
# Part of the caQTL study code release. Paths shown as /PATH/TO/... are placeholders; edit for your environment.

library(tidyverse)
library(data.table)
library(qvalue)

disc_name <- commandArgs(trailingOnly = TRUE)[1]
result_dir <- commandArgs(trailingOnly = TRUE)[2]

dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
QTL_file <- paste0("/PATH/TO/eQTL/", disc_name, "/permutation/", disc_name, ".all.cis_qtl.FDR0.05.tsv.gz")

# non variable directories and files
rsid_file <- "/PATH/TO/genotype/all_variants_for_QTL.tsv.gz"
rep_dir <- "/PATH/TO/DICE_eQTL_2018"

rep_files <- c(
  "CD4_T-cell_naive_QTD000479.all.tsv.gz",
  "CD4_T-cell_anti-CD3-CD28_QTD000484.all.tsv.gz",
  "Th1_memory_QTD000449.all.tsv.gz",
  "Th2_memory_QTD000454.all.tsv.gz",
  "Th1-17_memory_QTD000459.all.tsv.gz",
  "Th17_memory_QTD000444.all.tsv.gz",
  "Tfh_memory_QTD000439.all.tsv.gz",
  "Treg_naive_QTD000469.all.tsv.gz",
  "Treg_memory_QTD000464.all.tsv.gz",
  "CD8_T-cell_naive_QTD000489.all.tsv.gz",
  "CD8_T-cell_anti-CD3-CD28_QTD000494.all.tsv.gz",
  "NK-cell_naive_QTD000509.all.tsv.gz",
  "B-cell_naive_QTD000474.all.tsv.gz",
  "monocyte_naive_QTD000504.all.tsv.gz",
  "monocyte_CD16_naive_QTD000499.all.tsv.gz"
)

disc_raw <- fread(QTL_file)
rs_ref <- fread(rsid_file)

disc <- merge(
  disc_raw,
  rs_ref[, .(variant_id, rsid)],
  by = "variant_id",
  all.x = TRUE
)
disc[, rsid := ifelse(rsid == ".", variant_id, rsid)]

disc$gene_id <- sub("\\..*", "", disc$phenotype_id)
rm(rs_ref)
rm(disc_raw)

out_list <- vector("list", length(rep_files))

for (i in seq_along(rep_files)) {
  rep_file <- rep_files[i]
  message("Processing: ", rep_file)

  rep_raw <- fread(file.path(rep_dir, rep_file))
  setDT(rep_raw)

  rep <- disc[
    rep_raw,
    on = .(rsid, gene_id),
    nomatch = 0
  ][, names(rep_raw), with = FALSE]

  merged <- merge(
    disc,
    rep[, .(gene_id, rsid, pval_rep = pvalue, beta_rep = beta)],
    by = c("gene_id", "rsid")
  )

  n_tested <- nrow(merged)

  pi1 <- NA_real_
  if (n_tested > 0) {
    pvec <- merged$pval_rep
    pvec <- pvec[!is.na(pvec)]

    if (length(pvec) > 0) {
      qobj <- qvalue(pvec, lambda = seq(0.05, 0.9, 0.05))
      pi1 <- 1 - qobj$pi0
    }
  }

  cell_type <- sub("\\.all\\.tsv\\.gz$", "", basename(rep_file))

  print(paste(cell_type, "number of tested gene_SNP pairs =", n_tested))
  out_list[[i]] <- data.table(
    discovery = disc_name,
    cell_type = cell_type,
    pi1 = pi1,
    n_tested = n_tested
  )

  rm(rep_raw, rep, merged)
  gc()
}

result <- rbindlist(out_list, use.names = TRUE, fill = TRUE)

fwrite(result, file.path(result_dir, paste0(disc_name, "_pi1_summary.tsv")), sep = "\t")
