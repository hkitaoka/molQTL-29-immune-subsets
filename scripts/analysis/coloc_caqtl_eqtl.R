#!/usr/bin/env Rscript

# Colocalization between caQTL and eQTL signals within a 1 Mb window (coloc.abf).
# Part of the caQTL study code release. Paths shown as /PATH/TO/... are placeholders; edit for your environment.

eqtl_out <- commandArgs(trailingOnly = TRUE)[1]
caqtl_out <- commandArgs(trailingOnly = TRUE)[2]
subset_id <- commandArgs(trailingOnly = TRUE)[3]
qtl_sample_size <- as.numeric(commandArgs(trailingOnly = TRUE)[4])
file_out <- commandArgs(trailingOnly = TRUE)[5]


# https://github.com/INTERVAL-RNAseq/manuscript-scripts/blob/main/independent_coloc_pipeline.R
library(coloc)
library(tidyverse)
library(arrow)
library(rtracklayer)

#############################

#file_lead <- "/PATH/TO/GWAS_sumstats/sumstats_echochil/atopic_dermatitis_cum_4y_lead.tsv.gz"

# subset_id <- args$subset_id  # B01
# qtl_sample_size <- args$qtl_sample_size  # 70
# file_out <- args$file_out
# subset_id <- "B01"

# eqtl_out <- "/PATH/TO/Work/Phase1/RNA/cis_eQTL_29subsets_20241225/cis_eQTL_29subsets"
# caqtl_out <- "/PATH/TO/project/ATAC/ATAC_pipeline_29subsets_20250203/caQTL_pipeline_output/cis_caQTL"

window <- 250000

# load variant info used in QTL
df_variant_forQTL <- read_table("/PATH/TO/project/Genotype/all_variants_forQTL.tsv", col_names=T) %>%
    as_tibble()

# load eQTL lead variants
file_eqtl_lead <- file.path(eqtl_out, subset_id, "permutation", paste0(subset_id, ".all.cis_qtl.FDR0.05.tsv.gz"))
df_eqtl_lead <-  read.table(file_eqtl_lead, header = TRUE) %>%
  as_tibble() %>%
  filter(str_detect(variant_id, "^[^:]+:[^:]+:[^:]+:[^:]+$")) %>%
  mutate(variant_id2 = variant_id) %>%
  separate(variant_id2, into = c("chr", "pos", "nea", "ea"), sep = ":") %>%
  mutate(chr = as.numeric(chr),
         pos = as.numeric(pos),
         beta = slope,
         se = slope_se,
         p_value = pval_nominal ) %>%
  select(phenotype_id, chr, pos, ea, nea, beta, se, variant_id)

# initialize coloc result
df_coloc_results <- tibble(
    eqtl_lead_variant=character(), gene_id=character(), chr=integer(), pos_variant=integer(),
    peak_id=character(),
    n_snps=integer(), PP.H0=numeric(), PP.H1=numeric(), PP.H2=numeric(), PP.H3=numeric(), PP.H4=numeric())

# per chromosome
for (i in 1:22) {
    # eQTL significant variant
    df_eqtl_lead_chr <- df_eqtl_lead %>% filter(chr==i)
    if (nrow(df_eqtl_lead_chr)==0) {next}

    # eQTL sumstats
    file_eqtl_nominal <- paste0(eqtl_out, "/", subset_id, "/nominal/", subset_id, ".cis_qtl_pairs.chr", i, ".parquet")
    df_eqtl <- read_parquet(file_eqtl_nominal) %>% left_join(df_variant_forQTL, by="variant_id")

    # caQTL sumstats
    file_caqtl_nominal <- paste0(caqtl_out, "/", subset_id, "/nominal_1Mbp/", subset_id, ".cis_qtl_pairs.chr", i, ".parquet")
    df_caqtl <- read_parquet(file_caqtl_nominal) %>% left_join(df_variant_forQTL, by="variant_id")

    # per significant eQTL
    for (j in seq_len(nrow(df_eqtl_lead_chr))) {
        gene_id_lead <- df_eqtl_lead_chr[[j, "phenotype_id"]]
        variant_id_lead <- df_eqtl_lead_chr[[j, "variant_id"]]
        # rsid_read <- df_gwas_lead_chr[[j, "rs_id"]]
        pos_lead <- df_eqtl_lead_chr[[j, "pos"]]
        ea_lead <- df_eqtl_lead_chr[[j, "ea"]]
        nea_lead <- df_eqtl_lead_chr[[j, "nea"]]

        elements <- df_caqtl %>% filter(variant_pos==pos_lead & ref==nea_lead & alt==ea_lead) %>% select(phenotype_id) %>% pull()

        for (element in elements) {
            df_eqtl_region <- df_eqtl %>% filter(phenotype_id==gene_id_lead & pos_lead-window<variant_pos & variant_pos<pos_lead+window) %>% distinct(variant_id, .keep_all=TRUE)
            df_caqtl_region <- df_caqtl %>% filter(phenotype_id==element & pos_lead-window<variant_pos & variant_pos<pos_lead+window) %>% distinct(variant_id, .keep_all=TRUE)

            input_eqtl <- df_eqtl_region %>% rename(snp=variant_id, position=variant_pos, beta=slope) %>% mutate(varbeta=slope_se^2, MAF=pmin(af, 1-af)) %>% select(snp, position, beta, varbeta, MAF) %>% filter(!is.na(beta) & !is.na(varbeta)) %>% as.list()
            input_eqtl$type <- "quant"
            #input_qtl$sdY <- 1
            input_eqtl$N <- qtl_sample_size
            input_caqtl <- df_caqtl_region %>% rename(snp=variant_id, position=variant_pos, beta=slope) %>% mutate(varbeta=slope_se^2, MAF=pmin(af, 1-af)) %>% select(snp, position, beta, varbeta, MAF) %>% filter(!is.na(beta) & !is.na(varbeta)) %>% as.list()
            input_caqtl$type <- "quant"
            #input_qtl$sdY <- 1
            input_caqtl$N <- qtl_sample_size

            coloc_output <- coloc.abf(input_eqtl, input_caqtl)
            n_snps <- coloc_output$summary["nsnps"]
            PP.H0 <- coloc_output$summary["PP.H0.abf"]
            PP.H1 <- coloc_output$summary["PP.H1.abf"]
            PP.H2 <- coloc_output$summary["PP.H2.abf"]
            PP.H3 <- coloc_output$summary["PP.H3.abf"]
            PP.H4 <- coloc_output$summary["PP.H4.abf"]

            df_coloc_results <- df_coloc_results %>%
                add_row(
                    eqtl_lead_variant=variant_id_lead, gene_id=gene_id_lead, chr=i, pos_variant=pos_lead,
                    peak_id=element,
                    n_snps=n_snps, PP.H0=PP.H0, PP.H1=PP.H1, PP.H2=PP.H2, PP.H3=PP.H3, PP.H4=PP.H4
                    )
        }
    }
}
warnings()

# merge gene info
genes <- readGFF("/PATH/TO/reference/GENCODE/gencode.v39.GRCh38.genes.gtf") %>% as_tibble() %>%
    filter(type=="gene") %>%
    mutate(
        pos_tss=ifelse(strand=="+", start, end)
    ) %>%
    select(gene_id, pos_tss, gene_name) %>% distinct(gene_name, .keep_all=TRUE)

df_coloc_results <- df_coloc_results %>% left_join(genes, by="gene_id") %>% select(eqtl_lead_variant, pos_variant, gene_id, pos_tss, gene_name, everything())

# write
write_tsv(df_coloc_results, file_out)
