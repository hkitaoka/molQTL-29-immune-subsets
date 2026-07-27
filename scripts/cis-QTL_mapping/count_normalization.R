#!/usr/bin/env Rscript

#-------------------------------------------------------------------------------------------------------#
# 2025.02.03
# Hiroki Kitaoka
#-------------------------------------------------------------------------------------------------------#

subset <- commandArgs(trailingOnly = TRUE)[1]
fcount_path <- commandArgs(trailingOnly = TRUE)[2]
tsv_file <- commandArgs(trailingOnly = TRUE)[3]
out_dir <- commandArgs(trailingOnly = TRUE)[4]

library(edgeR)
library(tidyverse)

counts <- read.table(file.path(fcount_path, paste0(subset, "_all_ref_peaks.counts")), header = TRUE, sep = "\t", stringsAsFactors = FALSE, row.names=1) 
colnames(counts) <- gsub("^X", "", colnames(counts))
counts <- counts[, -c(1, 2, 3)]

dge <- DGEList(counts=as.matrix(counts), group=colnames(counts))
dge = calcNormFactors(dge, method = "TMM")
log_tmm = cpm(dge, log=T)
tmm_int <- t(apply(log_tmm, 1, function(x) qnorm((rank(x) - 0.5) / length(x))))
df <- as_tibble(cbind("peak_id"=rownames(tmm_int), tmm_int))

#removing peaks with TMM <1 (logTMM <0) in <20% of samples
tmm_remove <- log_tmm < 0
tmm_remove_count <- rowSums(tmm_remove)
n_sample <- ncol(log_tmm)
tmm_remove_rate <- tmm_remove_count / n_sample
peaks_keep <- tmm_remove_rate < 0.2
filtered_df <- df[peaks_keep, ]
nrow(filtered_df) 
nrow(df)

sample_lookup <- read.table(tsv_file, header = TRUE, stringsAsFactors = FALSE)
sample_id <- sample_lookup[[1]]
participant_id <- sample_lookup[[5]] 
filtered_df_colnames <- colnames(filtered_df)
for (i in seq_along(sample_id)) {
  filtered_df_colnames[filtered_df_colnames == sample_id[i]] <- participant_id[i]
}
colnames(filtered_df) <- filtered_df_colnames

bedtemplate <- read.table(file.path(fcount_path, paste0(subset ,"_all_ref_peaks.counts")), header = T, sep = "\t", stringsAsFactors = FALSE) %>%
               as_tibble() %>%
               mutate(peak_id = Geneid,
                      "#Chr" = Chr) %>%
               select("#Chr", Start, End, peak_id)

bed_df <- filtered_df %>% 
          inner_join(bedtemplate, by="peak_id") %>% select("#Chr", Start, End, peak_id, everything())

write.table(bed_df, file = file.path(out_dir, paste0(subset, ".expression_TMM_log_INT.bed")), sep = "\t", row.names = FALSE, col.names = T, quote = F)
system(paste0("bgzip ", out_dir, "/", subset,".expression_TMM_log_INT.bed"))
system(paste0("tabix -p bed ", out_dir, "/", subset ,".expression_TMM_log_INT.bed.gz"))