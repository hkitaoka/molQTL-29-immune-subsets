#!/usr/bin/env Rscript

# Generate main manuscript figure panels (per-subset bar plots of feature counts).
# Part of the caQTL study code release. Paths shown as /PATH/TO/... are placeholders; edit for your environment.
# Input count tables (per-subset feature counts) must be prepared beforehand; see the listfile paths below.

library(tidyverse)

dir.create("plot", showWarnings = FALSE, recursive = TRUE)

# Choose the input count table for the panel to plot (uncomment one):
# listfile <- "/PATH/TO/enhancer_counts.csv"
# listfile <- "/PATH/TO/project/ATAC/ATAC_pipeline_29subsets_20250203/caQTL_pipeline_output/cis_caQTL/caQTL_number.tsv"
# listfile <- "/PATH/TO/project/ATAC/ATAC_pipeline_29subsets_20250203/caQTL_pipeline_output/normalized_expression/peak_number_afterqc.tsv"
# listfile <- "list/eQTL_number.tsv"
listfile <- "list/ReapTEC_number.tsv"

df <- read.table(listfile, header = T, sep = "\t", stringsAsFactors = FALSE) %>%
    mutate(Category = case_when(
    SUBSET %in% c("T01", "T10", "T02", "T03", "T04", "T05", "T06", "T07", "T08", "T09", "T15") ~ "CD4+T",
    SUBSET %in% c("T11", "T12", "T13", "T14") ~ "CD8+T",
    SUBSET == "K01" ~ "NK",
    SUBSET %in% c("B01", "B02", "B03", "B04", "B05") ~ "B",
    SUBSET %in% c("M01", "M02", "M03", "M04") ~ "Mono",
    SUBSET %in% c("D01", "D02") ~ "DC",
    SUBSET == "N01" ~ "Neut",
    SUBSET == "P01" ~ "PBMC",
    TRUE ~ NA_character_
  ))

labels <- c("B01" = "Naive B", "B02" = "unsw memory B", "B03" = "sw memory B", "B04" = "DNB", "B05" = "Plasmablast",
              "D01" = "plasmacytoid DC", "D02" = "myeloid DC", "K01" = "NK", "M01" = "monocyte CD16+", "M02" = "monocyte CD16-",
              "M03" = "nonclassical Monocyte", "M04" = "intermediate Monocyte", "T01" = "Naive CD4", "T02" = "Th1", "T03" = "Th2",
              "T04" = "Th17", "T05" = "Tfh", "T06" = "Fra I", "T07" = "Fra II (aTreg)", "T08" = "Fra III", "T09" = "LAG3 Treg", "T10" = "Memory CD4",
              "T11" = "Naive CD8", "T12" = "CD8+ effector", "T13" = "CD8+ central memory", "T14" = "CD8+ effector memory", "T15" = "Thx",
              "N01" = "Neutrophil", "P01" = "PBMC")
subset_levels <- c("T01", "T10", "T02", "T03", "T04", "T05", "T15", "T06", "T07", "T08", "T09", "T11", "T12", "T13", "T14",
                   "K01", "B01", "B02", "B03", "B05", "B04", "M02", "M01", "M04", "M03", "D02", "D01", "N01", "P01")

category_colors <- c(
  "CD4+T" = "#0068b7",
  "CD8+T" = "#387d39",
  "NK" = "#bb5548",
  "B" = "#fcc800",
  "Mono" = "#ed6d35",
  "DC" = "#9079b6",
  "Neut" = "#942343",
  "PBMC" = "#9fa09e"
)

df$SUBSET <- factor(df$SUBSET, levels = subset_levels)

p <- ggplot(df, aes(x = SUBSET, y = enhancer_number, fill = Category)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.7), width = 0.9) +
  labs(x = "", y = "") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 10),
        axis.title = element_text(size = 12),
        legend.position = "none") +
  scale_x_discrete(labels = labels) +
  scale_fill_manual(values = category_colors)

ggsave("plot/plot_number_eGene.png", p, width = 10, height = 5)
ggsave("plot/plot_number_eGene.pdf", p, width = 10, height = 5)
# ggsave("plot/plot_number_caGene.png", p, width = 10, height = 5)
# ggsave("plot/plot_number_caGene.pdf", p, width = 10, height = 5)
# ggsave("plot/plot_number_Peak.png", p, width = 10, height = 5)
# ggsave("plot/plot_number_Peak.pdf", p, width = 10, height = 5)
ggsave("plot/plot_number_ReapTEC.png", p, width = 10, height = 5)
ggsave("plot/plot_number_ReapTEC.pdf", p, width = 10, height = 5)
