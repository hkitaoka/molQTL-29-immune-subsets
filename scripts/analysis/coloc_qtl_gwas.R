#!/usr/bin/env Rscript

# Colocalize caQTL signals with GWAS summary statistics using the coloc package.
# Part of the caQTL study code release. Paths shown as /PATH/TO/... are placeholders; edit for your environment.

file_gwas <- commandArgs(trailingOnly = TRUE)[1]
file_lead <- commandArgs(trailingOnly = TRUE)[2]
subset_id <- commandArgs(trailingOnly = TRUE)[3]
qtl_sample_size <- as.numeric(commandArgs(trailingOnly = TRUE)[4])
file_out <- commandArgs(trailingOnly = TRUE)[5]
cisqtl_out <- commandArgs(trailingOnly = TRUE)[6]
window <- as.numeric(commandArgs(trailingOnly = TRUE)[7])

# https://github.com/INTERVAL-RNAseq/manuscript-scripts/blob/main/independent_coloc_pipeline.R
library(coloc)
library(tidyverse)
library(arrow)
library(rtracklayer)

#############################

#file_gwas <- "/PATH/TO/GWAS_sumstats/sumstats_GWAScatalog/GCST90018575.tsv.gz"
#file_lead <- "/PATH/TO/GWAS_sumstats/sumstats_GWAScatalog/GCST90018575_lead.tsv.gz"

# subset_id <- args$subset_id  # example subset id
# qtl_sample_size <- args$qtl_sample_size  # example sample size
# file_out <- args$file_out
# cisqtl_out <- "/PATH/TO/project/cis_caQTL"
# window <- 250000   # window is taken from the 7th command-line argument (see above)

# load GWAS sumstats
df_gwas <- read.table(file_gwas, header = TRUE) %>%
  as_tibble() %>%
  mutate(chr = as.character(chr)) %>%
  mutate(chr = if_else(grepl("^chr", chr), chr, paste0("chr", chr))) %>%
  mutate(variant_id = paste(gsub("^chr", "", chr), pos, nea, ea, sep = ":"))

df_gwas_lead <- read.table(file_lead, header = TRUE) %>%
  as_tibble() %>%
  mutate(chr = as.character(chr)) %>%
  mutate(chr = if_else(grepl("^chr", chr), chr, paste0("chr", chr))) %>%
  filter(!(chr %in% c("6", "chr6") & pos > 25e6 & pos < 34e6)) %>%
  mutate(variant_id = paste(gsub("^chr", "", chr), pos, nea, ea, sep = ":"))

# load variant info used in QTL
df_variant_forQTL <- read_table("/PATH/TO/project/Genotype/all_variants_forQTL.tsv", col_names=T) %>%
    as_tibble()

# initialize coloc result
df_coloc_results <- tibble(
    gwas_lead_variant=character(), rsid=character(), chr=integer(), pos_variant=integer(),
    gene_id=character(),
    n_snps=integer(), PP.H0=numeric(), PP.H1=numeric(), PP.H2=numeric(), PP.H3=numeric(), PP.H4=numeric())

# per chromosome
for (i in 1:22) {
    # GWAS sumstats
    df_gwas_lead_chr <- df_gwas_lead %>% filter(chr==paste0("chr", i))
    if (nrow(df_gwas_lead_chr)==0) {next}

    # QTL sumstats
    if (grepl("cis_caQTL$", cisqtl_out)) {
        file_qtl_nominal <- paste0(cisqtl_out, "/", subset_id, "/nominal_1Mbp/", subset_id, ".cis_qtl_pairs.chr", i, ".parquet")
    } else if (grepl("cis_eQTL_29subsets$", cisqtl_out)) {
        file_qtl_nominal <- paste0(cisqtl_out, "/", subset_id, "/nominal/", subset_id, ".cis_qtl_pairs.chr", i, ".parquet")
    } else {
        stop("cannot read nominal QTL file")
    }

    df_qtl <- read_parquet(file_qtl_nominal) %>% left_join(df_variant_forQTL, by="variant_id")

    # per lead snp
    for (j in seq_len(nrow(df_gwas_lead_chr))) {
        variant_id_lead <- df_gwas_lead_chr[[j, "variant_id"]]
        rsid_read <- df_gwas_lead_chr[[j, "rs_id"]]
        pos_lead <- df_gwas_lead_chr[[j, "pos"]]
        ea_lead <- df_gwas_lead_chr[[j, "ea"]]
        nea_lead <- df_gwas_lead_chr[[j, "nea"]]

        elements <- df_qtl %>% filter(variant_pos==pos_lead & ref==nea_lead & alt==ea_lead) %>% select(phenotype_id) %>% pull()

        for (element in elements) {
            df_gwas_region <- df_gwas %>% filter(chr==paste0("chr", i) & pos_lead-window<pos & pos<pos_lead+window) %>% distinct(variant_id, .keep_all=TRUE)
            df_qtl_region <- df_qtl %>% filter(phenotype_id==element & pos_lead-window<variant_pos & variant_pos<pos_lead+window) %>% distinct(variant_id, .keep_all=TRUE)

            input_gwas <- df_gwas_region %>% rename(snp=variant_id, position=pos) %>% mutate(varbeta=se^2) %>% select(snp, position, beta, varbeta) %>% filter(!is.na(beta) & !is.na(varbeta)) %>% as.list()
            input_gwas$type <- "cc"
            input_qtl <- df_qtl_region %>% rename(snp=variant_id, position=variant_pos, beta=slope) %>% mutate(varbeta=slope_se^2, MAF=pmin(af, 1-af)) %>% select(snp, position, beta, varbeta, MAF) %>% filter(!is.na(beta) & !is.na(varbeta)) %>% as.list()
            input_qtl$type <- "quant"
            #input_qtl$sdY <- 1
            input_qtl$N <- qtl_sample_size

            coloc_output <- coloc.abf(input_gwas, input_qtl)
            n_snps <- coloc_output$summary["nsnps"]
            PP.H0 <- coloc_output$summary["PP.H0.abf"]
            PP.H1 <- coloc_output$summary["PP.H1.abf"]
            PP.H2 <- coloc_output$summary["PP.H2.abf"]
            PP.H3 <- coloc_output$summary["PP.H3.abf"]
            PP.H4 <- coloc_output$summary["PP.H4.abf"]

            df_coloc_results <- df_coloc_results %>%
                add_row(
                    gwas_lead_variant=variant_id_lead, rsid=rsid_read, chr=i, pos_variant=pos_lead,
                    gene_id=element,
                    n_snps=n_snps, PP.H0=PP.H0, PP.H1=PP.H1, PP.H2=PP.H2, PP.H3=PP.H3, PP.H4=PP.H4
                    )
        }
    }
}

# merge gene info
genes <- readGFF("/PATH/TO/reference/GENCODE/gencode.v39.GRCh38.genes.gtf") %>% as_tibble() %>%
    filter(type=="gene") %>%
    mutate(
        pos_tss=ifelse(strand=="+", start, end)
    ) %>%
    select(gene_id, pos_tss, gene_name) %>% distinct(gene_name, .keep_all=TRUE)

df_coloc_results <- df_coloc_results %>% left_join(genes, by="gene_id") %>% select(gwas_lead_variant, rsid, pos_variant, gene_id, pos_tss, gene_name, everything())

# write
write_tsv(df_coloc_results, file_out)
