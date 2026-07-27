#!/usr/bin/env Rscript

#-------------------------------------------------------------------------------------------------------#
# 2025.02.03
# Hiroki Kitaoka
#-------------------------------------------------------------------------------------------------------#

subset <- commandArgs(trailingOnly = TRUE)[1]
tsv_file <- commandArgs(trailingOnly = TRUE)[2]
fcount_path <- commandArgs(trailingOnly = TRUE)[3]

library(tidyverse)

sample_id <- read_tsv(tsv_file) %>% select(sample_id = 1)

sample_id <- sample_id$sample_id

count_data <- lapply(sample_id, function(sample_id) {
  fcount_data <- read.table(file.path(fcount_path, sample_id, paste0(sample_id, "_ref_peaks.counts")), header = TRUE) %>% rename(!!sample_id := 7)
  fcount_data %>% select(Geneid, all_of(sample_id))
}) %>%
  reduce(full_join, by = "Geneid")

first_sample_id <- sample_id[[1]]
Geneinfo <- read.table(file.path(fcount_path, first_sample_id, paste0(first_sample_id, "_ref_peaks.counts")), header = TRUE) %>% select(Geneid, Chr, Start, End)
count_data_all <- Geneinfo %>% left_join(count_data, by = "Geneid")

dir.create(file.path(fcount_path, "All"), recursive = TRUE, showWarnings = FALSE)
write.table(count_data_all, file = file.path(fcount_path, "All", paste0(subset, "_all_ref_peaks.counts")), sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)