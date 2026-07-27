#!/usr/bin/env Rscript

# Overlap of our discovery eQTL with the external OASIS eQTL dataset
#   (shared significant eGenes per cell type, both discovery- and replication-based rates)
# Part of the caQTL study code release. Paths shown as /PATH/TO/... are placeholders; edit for your environment.

library(tidyverse)
library(data.table)
library(rtracklayer)

disc_name <- commandArgs(trailingOnly = TRUE)[1]
result_dir <- commandArgs(trailingOnly = TRUE)[2]

dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
QTL_file <- paste0("/PATH/TO/eQTL/", disc_name, "/permutation/", disc_name, ".all.cis_qtl.FDR0.05.tsv.gz")

# non variable directories and files
# rsid_file <- "/PATH/TO/genotype/all_variants_for_QTL.tsv.gz"
genes <- readGFF("/PATH/TO/reference/GENCODE/gencode.v39.GRCh38.genes.gtf") %>% as_tibble() %>%
    filter(type=="gene") %>%
    mutate(
        pos_tss=ifelse(strand=="+", start, end)
    ) %>%
    select(gene_id, pos_tss, gene_name) %>% distinct(gene_name, .keep_all=TRUE)

rep_dir <- "/PATH/TO/OASIS_2025"
rep_files <- c(
  "B_Memory_PC15_MAF0.05_Cell.10_top_assoc_chr1_23.txt.gz",
  "CD8_CTL_PC15_MAF0.05_Cell.10_top_assoc_chr1_23.txt.gz",
  "Pro_T_PC15_MAF0.05_Cell.10_top_assoc_chr1_23.txt.gz",
  "B_Naive_PC15_MAF0.05_Cell.10_top_assoc_chr1_23.txt.gz",
  "CD8_Memory_PC15_MAF0.05_Cell.10_top_assoc_chr1_23.txt.gz",
  "Treg_PC15_MAF0.05_Cell.10_top_assoc_chr1_23.txt.gz",
  "CD14_Mono_PC15_MAF0.05_Cell.10_top_assoc_chr1_23.txt.gz",
  "CD8_Naive_PC15_MAF0.05_Cell.10_top_assoc_chr1_23.txt.gz",
  "cDC_PC15_MAF0.05_Cell.10_top_assoc_chr1_23.txt.gz",
  "CD16_Mono_PC15_MAF0.05_Cell.10_top_assoc_chr1_23.txt.gz",
  "MAIT_PC15_MAF0.05_Cell.10_top_assoc_chr1_23.txt.gz",
  "gdT_PC15_MAF0.05_Cell.10_top_assoc_chr1_23.txt.gz",
  "CD4_CTL_PC15_MAF0.05_Cell.10_top_assoc_chr1_23.txt.gz",
  "NK_CD56bright_PC15_MAF0.05_Cell.10_top_assoc_chr1_23.txt.gz",
  "pDC_PC15_MAF0.05_Cell.10_top_assoc_chr1_23.txt.gz",
  "CD4_Memory_PC15_MAF0.05_Cell.10_top_assoc_chr1_23.txt.gz",
  "NK_CD56dim_PC15_MAF0.05_Cell.10_top_assoc_chr1_23.txt.gz",
  "CD4_Naive_PC15_MAF0.05_Cell.10_top_assoc_chr1_23.txt.gz",
  "PB_PC15_MAF0.05_Cell.10_top_assoc_chr1_23.txt.gz"
)

disc_raw <- fread(QTL_file) %>%
    select(phenotype_id, variant_id, pval_nominal, slope, pval_perm, qval)
disc <- disc_raw %>%
  left_join(genes, by = c("phenotype_id" = "gene_id"))

disc$gene_id <- sub("\\..*", "", disc$phenotype_id)

out_list <- vector("list", length(rep_files))

for (i in seq_along(rep_files)) {
  rep_file <- rep_files[i]
  message("Processing: ", rep_file)

  rep_raw <- fread(file.path(rep_dir, rep_file))
  rep_raw <- rep_raw[!grepl("^chrX", variant_id)]

  rep_tested_phenotype_ids <- unique(rep_raw$phenotype_id)
  disc_in_rep <- disc %>%
    filter(gene_id %in% rep_tested_phenotype_ids)

  rep <- rep_raw %>%
    select(phenotype_id, gene, variant_id, qval, slope) %>%
    filter(qval < 0.05)

  n_disc_gene_ids <- uniqueN(disc_in_rep$gene_id)
  n_rep_phenotype_ids <- uniqueN(rep$phenotype_id)
  overlap_gene_ids <- intersect(unique(disc_in_rep$gene_id), unique(rep$phenotype_id))
  n_overlap_gene_ids <- length(overlap_gene_ids)
  overlap_rate_disc <- n_overlap_gene_ids / n_disc_gene_ids
  overlap_rate_rep <- n_overlap_gene_ids / n_rep_phenotype_ids

  cell_type <- sub("_PC15_MAF0\\.05_Cell\\.10_top_assoc_chr1_23\\.txt\\.gz$", "", basename(rep_file))

  print(paste(cell_type, "number of overlapping gene IDs =", n_overlap_gene_ids))
  out_list[[i]] <- data.table(
    discovery = disc_name,
    cell_type = cell_type,
    overlap_rate_disc = overlap_rate_disc,
    overlap_rate_rep = overlap_rate_rep
  )

  rm(rep_raw, rep_tested_phenotype_ids, disc_in_rep, overlap_gene_ids)
  gc()
}

result <- rbindlist(out_list, use.names = TRUE, fill = TRUE)

fwrite(result, file.path(result_dir, paste0(disc_name, "_overlap_summary.tsv")), sep = "\t")
