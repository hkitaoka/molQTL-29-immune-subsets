#!/usr/bin/env Rscript

# Enrichment of caQTL/eQTL variants across functional annotations.
# Overlaps are counted with regioneR; enrichment is reported as observed overlap-rate ratios
# (foreground / background) per annotation. This script does NOT run a permutation test or
# compute empirical p-values.
# Part of the caQTL study code release. Paths shown as /PATH/TO/... are placeholders; edit for your environment.

#--------------------------------------------------------------------------------------------------------#
# Variant annotation overlap analysis using regioneR (overlap counting only)
# env: annotation
#
# reference
# https://www.bioconductor.org/packages/release/bioc//vignettes/regioneR/inst/doc/regioneR.html
#--------------------------------------------------------------------------------------------------------#

# load library
library(tidyverse)
library(regioneR)
library(BSgenome.Hsapiens.UCSC.hg38.masked)
library(optparse)
#library(GenomicRanges)
# '%&%' <- function(a,b)paste0(a,b)

# options parser
option_list = list(
  make_option("--subset", type="character", default=FALSE,
              help="Major Six cell types: CD4T or CD8T or NK or B or MD."),
  make_option("--outdir", type="character", default=FALSE,
              help="Path of output directory"))
opt = parse_args(OptionParser(option_list=option_list))

#################### Set Variables and load Data ####################

# Report
print(paste0('Subset: ', opt$subset))
print(paste0('Output directory: ', opt$outdir))
cat('\n\n')

subset <- opt$subset
outdir <- opt$outdir

dir.create(file.path(outdir, "enrichment"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(outdir, "variants_info"), recursive = TRUE, showWarnings = FALSE)

eQTL_OUT <- "/PATH/TO/RNA/cis_eQTL_29subsets"
file_eQTL <- file.path(eQTL_OUT, subset, "permutation", paste0(subset, ".all.cis_qtl.FDR0.05.tsv.gz"))
caQTL_OUT <- "/PATH/TO/project/ATAC/cis_caQTL"
file_caQTL <- file.path(caQTL_OUT, subset, "permutation", paste0(subset, ".all.cis_qtl.FDR0.05.tsv.gz"))
file_ecoloc <- paste0("/PATH/TO/project/analysis/", subset, "_colocalized_eQTL.tsv")
file_cacoloc <- paste0("/PATH/TO/project/analysis/", subset, "_colocalized_caQTL.tsv")

#--- import base data ---#
variant <- read_table("/PATH/TO/project/Genotype/all_variants_forQTL.tsv", col_names=T) %>%
    set_names("chrom", "pos", "ID", "other_allele", "effect_allele") %>%
    mutate(start = pos, end = pos + nchar(other_allele) - 1, strand = "*", motif_length= nchar(other_allele))

#--- base annotation ---#
# MANE (Matched Annotation from NCBI and EMBL-EBI): transcript annotation
Mane.gr <- readRDS("/PATH/TO/project/analysis/reference/Mane.gr.rds")

# regulatoryBuild: Ensembl Regulatory Build (ENCODE, BLUEPRINT, FANTOM5, Roadmap Epigenomics, ...) integrated: non-coding annotation
regulatoryBuild.gr <- readRDS("/PATH/TO/project/analysis/reference/regulatoryBuild.gr.rds")

gr_list <- list()
gr_list[["CDS.gr"]] <- Mane.gr[Mane.gr$type %in% c("CDS")]  
gr_list[["five_prime_UTR.gr"]] <- Mane.gr[Mane.gr$type %in% c("five_prime_UTR")]
gr_list[["three_prime_UTR.gr"]] <- Mane.gr[Mane.gr$type %in% c("three_prime_UTR")]
gr_list[["enhancer.gr"]] <- regulatoryBuild.gr[regulatoryBuild.gr$type %in% c("enhancer")]
gr_list[["TF_binding_site.gr"]] <- regulatoryBuild.gr[regulatoryBuild.gr$type %in% c("TF_binding_site")]
gr_list[["CTCF_binding_site.gr"]] <- regulatoryBuild.gr[regulatoryBuild.gr$type %in% c("CTCF_binding_site")]
gr_list[["open_chromatin_region.gr"]] <- regulatoryBuild.gr[regulatoryBuild.gr$type %in% c("open_chromatin_region")]
gr_list[["promoter.gr"]] <- regulatoryBuild.gr[regulatoryBuild.gr$type %in% c("promoter")]

annotation_list <- c("CDS", "five_prime_UTR", "three_prime_UTR",
                     "enhancer", "TF_binding_site", "CTCF_binding_site", "open_chromatin_region", "promoter")

#---------------------------------#
#       enrichment analysis       #
#---------------------------------#

########## eQTL ##########

qtltype <- c("eQTL", "caQTL")

for (i in qtltype) {

enrich_list <- list()
top_hits_list <- list()
coloc_hits_list <- list()
noncoloc_hits_list <- list()

if(i=="eQTL"){
  filesig = file_eQTL
  filecoloc = file_ecoloc
} else if(i=="caQTL"){
  filesig = file_caQTL
  filecoloc = file_cacoloc
} else{
  filesig = ""
  filecoloc = ""
  print("no available QTL type was indicated")
}

   # read significant QTL
   permu <- read_delim((filesig),"\t",col_names=T) %>%
         mutate(ID=variant_id) %>% select(ID, slope, phenotype_id, qval, pval_nominal, start_distance)

   # read GWAS colocalized QTL
   coloc <- read_delim((filecoloc),"\t",col_names=T) %>%
         mutate(ID=variant_id) %>% select(ID, slope, phenotype_id, qval, pval_nominal, start_distance)
   noncoloc <- permu %>% filter(!ID %in% coloc$ID)

   top_gr.base <- variant %>% filter(ID %in% permu$ID)
   bg_gr.base <- variant %>% filter(!ID %in% permu$ID)   # all variants but top QTLs
   top2_gr.base <- variant %>% filter(ID %in% coloc$ID)
   top3_gr.base <- variant %>% filter(ID %in% noncoloc$ID)

   # create GR object
   top.gr <- GRanges(seqnames = top_gr.base$chrom,
              ranges = IRanges(start = top_gr.base$start, end = top_gr.base$end),
              strand = top_gr.base$strand,
              ID = top_gr.base$ID,
              motif_length = top_gr.base$motif_length)

   bg.gr <- GRanges(seqnames = bg_gr.base$chrom,
              ranges = IRanges(start = bg_gr.base$start, end = bg_gr.base$end),
              strand = bg_gr.base$strand,
              ID = bg_gr.base$ID,
              motif_length = bg_gr.base$motif_length)

   top2.gr <- GRanges(seqnames = top2_gr.base$chrom,
              ranges = IRanges(start = top2_gr.base$start, end = top2_gr.base$end),
              strand = top2_gr.base$strand,
              ID = top2_gr.base$ID,
              motif_length = top2_gr.base$motif_length)
   top3.gr <- GRanges(seqnames = top3_gr.base$chrom,
              ranges = IRanges(start = top3_gr.base$start, end = top3_gr.base$end),
              strand = top3_gr.base$strand,
              ID = top3_gr.base$ID,
              motif_length = top3_gr.base$motif_length)

   for(j in annotation_list){
      enrich_list[[paste0(j)]] <- tibble(
           cell_type=subset,annotation=j,
           top=numOverlaps(top.gr, gr_list[[paste0(j,".gr")]], count.once=T),
           bg=numOverlaps(bg.gr, gr_list[[paste0(j,".gr")]], count.once=T),
           coloc=numOverlaps(top2.gr, gr_list[[paste0(j,".gr")]], count.once=T),
           noncoloc=numOverlaps(top3.gr, gr_list[[paste0(j,".gr")]], count.once=T),
           top_num=dim(top_gr.base)[1],
           bg_num=dim(bg_gr.base)[1],
           coloc_num=dim(top2_gr.base)[1],
           noncoloc_num=dim(top3_gr.base)[1],
           )
   }

   for(j in annotation_list){
   # keep once overlap per annotation
   top.hits <- findOverlaps(top.gr, gr_list[[paste0(j, ".gr")]])
   top.hits.ID <- queryHits(top.hits) %>% unique
   coloc.hits <- findOverlaps(top2.gr, gr_list[[paste0(j, ".gr")]])
   coloc.hits.ID <- queryHits(coloc.hits) %>% unique
   noncoloc.hits <- findOverlaps(top3.gr, gr_list[[paste0(j, ".gr")]])
   noncoloc.hits.ID <- queryHits(noncoloc.hits) %>% unique

   top_hits_list[[paste0(subset,"_",j)]] <- tibble(l1=subset,qtltype=i,annotation=j,ID=top.gr$ID[top.hits.ID])
   coloc_hits_list[[paste0(subset,"_",j)]] <- tibble(l1=subset,qtltype=i,annotation=j,ID=top2.gr$ID[coloc.hits.ID])
   noncoloc_hits_list[[paste0(subset,"_",j)]] <- tibble(l1=subset,qtltype=i,annotation=j,ID=top3.gr$ID[noncoloc.hits.ID])
   }

summary <- do.call(rbind,enrich_list) %>%
      mutate(enrich_top=(top/top_num)/(bg/bg_num),
             enrich_coloc=(coloc/coloc_num)/(bg/bg_num),
             enrich_noncoloc=(noncoloc/noncoloc_num)/(bg/bg_num)) %>%
      select(cell_type, annotation, enrich_top ,enrich_coloc, enrich_noncoloc, everything())

top_hits_base <- do.call(rbind,top_hits_list)
coloc_hits_base <- do.call(rbind,coloc_hits_list)
noncoloc_hits_base <- do.call(rbind,noncoloc_hits_list)

# Export results
write.csv(summary,paste0(outdir, "/enrichment/enrichment_", i ,"_",subset,".csv"),row.names=F)

write.table(top_hits_base,paste0(outdir, "/variants_info/top_", subset,"_", i ,".txt"),quote=F,sep="\t",col.names=T,row.names=F)
write.table(coloc_hits_base,paste0(outdir, "/variants_info/coloc_", subset,"_", i,"_.txt"),quote=F,sep="\t",col.names=T,row.names=F)
write.table(noncoloc_hits_base,paste0(outdir, "/variants_info/noncoloc_", subset,"_", i,"_.txt"),quote=F,sep="\t",col.names=T,row.names=F)
}
