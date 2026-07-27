#!/usr/bin/env Rscript

# Nearest-gene / TSS distance distributions for eGenes and caPeaks (stats + plots).
# Part of the caQTL study code release. Paths shown as /PATH/TO/... are placeholders; edit for your environment.
# Requires a variant-to-nearest-gene table (e.g. from ANNOVAR) at variant_list/reference_nearest_gene.tsv.gz.

##########################################
########            plot          ########
##########################################

library(tidyverse)
library(data.table)
library(arrow)

plot_dir <- "plot"
dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)

ref <- fread("variant_list/reference_nearest_gene.tsv.gz", header=T) %>%
    as_tibble()

subsets_28 <- read_lines("/PATH/TO/project/ATAC/sample_list/28subsets.tsv")
subsets_29 <- read_lines("/PATH/TO/project/ATAC/sample_list/29subsets.tsv")

sig_list <- list()
nonsig_list <- list()

for (subset in subsets_29) {
# caqtl_file <- paste0("/PATH/TO/project/ATAC/cis_caQTL/", subset, "/permutation/", subset, ".all.cis_qtl.tsv.gz")
eqtl_file <- paste0("/PATH/TO/RNA/cis_eQTL_29subsets/", subset, "/permutation/", subset, ".all.cis_qtl.tsv.gz")
df <- fread(eqtl_file) %>%
  mutate(
    variant_id = str_squish(variant_id),
    variant_id = str_remove(variant_id, "[:,;]+$")
  ) %>%
  tidyr::extract(
    col = variant_id,
    into = c("Chr_raw","Pos","Ref","Alt"),
    regex = "^(?:chr)?([0-9]{1,2}|X|Y|M|MT):([0-9]+):([A-Za-z-]+):([A-Za-z-]+)$",
    remove = FALSE
  ) %>%
  mutate(
    Chr = case_when(
      Chr_raw == "X" ~ 23L,
      Chr_raw == "Y" ~ 24L,
      Chr_raw %in% c("M","MT") ~ 25L,
      TRUE ~ suppressWarnings(as.integer(Chr_raw))
    ),
    Pos = suppressWarnings(as.integer(Pos))) %>%
  select(phenotype_id, variant_id, Chr, Pos, Ref, Alt, start_distance, slope, qval) %>%
  as_tibble()

df_join <- df %>%
  left_join(ref %>% select(Otherinfo3, NearestGene, Distance),
            by = c("variant_id" = "Otherinfo3"))

sig <- df_join %>% filter (qval < 0.05)
nonsig <- df_join %>% filter (qval >= 0.05)

  sig_list[[subset]]    <- sig
  nonsig_list[[subset]] <- nonsig
}

combined_sig <- bind_rows(sig_list)
combined_nonsig <- bind_rows(nonsig_list)

wilcox.test(abs(combined_sig$Distance), abs(combined_nonsig$Distance))
median(na.omit(abs(combined_sig$Distance)))
median(na.omit(abs(combined_nonsig$Distance)))
t.test(na.omit(abs(combined_sig$Distance)), na.omit(abs(combined_nonsig$Distance)))
mean(na.omit(abs(combined_sig$Distance)))
mean(na.omit(abs(combined_nonsig$Distance)))

process_df <- function(df, label) {
  df %>%
    mutate(bin = floor(Distance / 1000) * 1000) %>%
    group_by(bin) %>%
    summarise(freq = n(), .groups = "drop") %>%
    mutate(
      percent = freq / sum(freq) * 100,
      type = label
    )}

sig_processed <- process_df(combined_sig, "Significant")
nsig_processed <- process_df(combined_nonsig, "Non-significant")

combined_df <- bind_rows(sig_processed, nsig_processed) %>%
  filter(bin != 100000)

p <- ggplot(combined_df, aes(x = bin, y = percent, color = type)) +
     geom_line(size = 0.5) +
     labs(x = "Nearest gene distance (bp)",
          y = "Density",
          color = "Group") +
     scale_color_manual(values = c("Significant" = "#ea5550", "Non-significant" = "#0075c2")) +
     scale_x_continuous(limits = c(0, 100000), labels = scales::comma_format()) +
     scale_y_log10() +
     theme_bw() +
     theme(panel.grid.major = element_blank(),
           panel.grid.minor = element_blank())

ggsave(file.path(plot_dir, paste0("nearestgene_distance_lineplot_eGene.pdf")), p, height=3, width=4.8)

############################################################
######      caQTL ##########################################
############################################################

sig_list_ca <- list()
nonsig_list_ca <- list()

for (subset in subsets_28) {
caqtl_file <- paste0("/PATH/TO/project/ATAC/cis_caQTL/", subset, "/permutation/", subset, ".all.cis_qtl.tsv.gz")

df_ca <- fread(caqtl_file) %>%
  mutate(
    variant_id = str_squish(variant_id),
    variant_id = str_remove(variant_id, "[:,;]+$")
  ) %>%
  tidyr::extract(
    col = variant_id,
    into = c("Chr_raw","Pos","Ref","Alt"),
    regex = "^(?:chr)?([0-9]{1,2}|X|Y|M|MT):([0-9]+):([A-Za-z-]+):([A-Za-z-]+)$",
    remove = FALSE
  ) %>%
  mutate(
    Chr = case_when(
      Chr_raw == "X" ~ 23L,
      Chr_raw == "Y" ~ 24L,
      Chr_raw %in% c("M","MT") ~ 25L,
      TRUE ~ suppressWarnings(as.integer(Chr_raw))
    ),
    Pos = suppressWarnings(as.integer(Pos))) %>%
  select(phenotype_id, variant_id, Chr, Pos, Ref, Alt, start_distance, slope, qval) %>%
  as_tibble()

df_join_ca <- df_ca %>%
  left_join(ref %>% select(Otherinfo3, NearestGene, Distance),
            by = c("variant_id" = "Otherinfo3"))

sig_ca <- df_join_ca %>% filter (qval < 0.05)
nonsig_ca <- df_join_ca %>% filter (qval >= 0.05)

  sig_list_ca[[subset]]    <- sig_ca
  nonsig_list_ca[[subset]] <- nonsig_ca
}

combined_sig_ca <- bind_rows(sig_list_ca)
combined_nonsig_ca <- bind_rows(nonsig_list_ca)

wilcox.test(abs(combined_sig_ca$Distance), abs(combined_nonsig_ca$Distance))
median(na.omit(abs(combined_sig_ca$Distance)))
median(na.omit(abs(combined_nonsig_ca$Distance)))
t.test(log10(na.omit(abs(combined_sig_ca$Distance))), log10(na.omit(abs(combined_nonsig_ca$Distance))))
mean(na.omit(abs(combined_sig_ca$Distance)))
mean(na.omit(abs(combined_nonsig_ca$Distance)))

sig_ca_processed <- process_df(combined_sig_ca, "Significant")
nsig_ca_processed <- process_df(combined_nonsig_ca, "Non-significant")

combined_df_ca <- bind_rows(sig_ca_processed, nsig_ca_processed) %>%
  filter(bin != 100000)

p <- ggplot(combined_df_ca, aes(x = bin, y = percent, color = type)) +
     geom_line(size = 0.5) +
     labs(x = "Nearest gene distance (bp)",
          y = "Density",
          color = "Group") +
     scale_color_manual(values = c("Significant" = "#ea5550", "Non-significant" = "#0075c2")) +
     scale_x_continuous(limits = c(0, 100000), labels = scales::comma_format()) +
     scale_y_log10() +
     theme_bw() +
     theme(panel.grid.major = element_blank(),
           panel.grid.minor = element_blank())

ggsave(file.path(plot_dir, paste0("nearestgene_distance_lineplot_caPeak.pdf")), p, height=3, width=4.8)








############################################
######### TSS distance eGene ###############
############################################

process_df_dis <- function(df, label) {
  df %>%
    mutate(bin = floor(start_distance / 5000) * 5000) %>%
    group_by(bin) %>%
    summarise(freq = n(), .groups = "drop") %>%
    mutate(
      percent = freq / sum(freq) * 100,
      type = label
    )}

sig_processed <- process_df_dis(combined_sig, "Significant")
nsig_processed <- process_df_dis(combined_nonsig, "Non-significant")

combined_df <- bind_rows(sig_processed, nsig_processed) %>%
  filter(bin != 1000000)

p <- ggplot(combined_df, aes(x = bin, y = percent, color = type)) +
     geom_line(size = 0.5) +
     labs(x = "TSS distance (bp)",
          y = "Percentage (%)",
          color = "Group") +
     scale_color_manual(values = c("Significant" = "#ea5550", "Non-significant" = "#0075c2")) +
     scale_x_continuous(limits = c(-1000000, 1000000),
                        breaks = c(-1000000, -500000, 0, 500000, 1000000),
                        labels = scales::comma_format()) +
     theme_bw() +
     theme(panel.grid.major = element_blank(),
           panel.grid.minor = element_blank())

ggsave(file.path(plot_dir, paste0("TSS_distance_lineplot_eGene.pdf")), p, height=3, width=4.5)

p <- ggplot(combined_df, aes(x = bin, y = percent, color = type)) +
     geom_line(size = 0.5) +
     labs(x = "TSS distance (bp)",
          y = "Percentage (%)",
          color = "Group") +
     scale_color_manual(values = c("Significant" = "#ea5550", "Non-significant" = "#0075c2")) +
     scale_x_continuous(limits = c(-100000, 100000),
                        breaks = c(-100000, -50000, 0, 50000, 100000),
                        labels = scales::comma_format()) +
     theme_bw() +
     theme(panel.grid.major = element_blank(),
           panel.grid.minor = element_blank())

ggsave(file.path(plot_dir, paste0("TSS_distance_lineplot_eGene_100K.pdf")), p, height=3, width=4.5)

#################################
#### Peak distance ca Peak ######
#################################

process_df_dis_ca <- function(df, label) {
  df %>%
    mutate(bin = floor(start_distance / 1000) * 1000) %>%
    group_by(bin) %>%
    summarise(freq = n(), .groups = "drop") %>%
    mutate(
      percent = freq / sum(freq) * 100,
      type = label
    )}

sig_processed <- process_df_dis_ca(combined_sig_ca, "Significant")
nsig_processed <- process_df_dis_ca(combined_nonsig_ca, "Non-significant")

combined_df <- bind_rows(sig_processed, nsig_processed) %>%
  filter(bin != 100000)

p <- ggplot(combined_df, aes(x = bin, y = percent, color = type)) +
     geom_line(size = 0.5) +
     labs(x = "TSS distance (bp)",
          y = "Percentage (%)",
          color = "Group") +
     scale_color_manual(values = c("Significant" = "#ea5550", "Non-significant" = "#0075c2")) +
     scale_x_continuous(limits = c(-100000, 100000),
                        breaks = c(-100000, -50000, 0, 50000, 100000),
                        labels = scales::comma_format()) +
     theme_bw() +
     theme(panel.grid.major = element_blank(),
           panel.grid.minor = element_blank())

ggsave(file.path(plot_dir, paste0("TSS_distance_lineplot_caPeak.pdf")), p, height=3, width=4.5)
