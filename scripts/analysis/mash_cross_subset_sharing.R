#!/usr/bin/env Rscript

# Estimate caQTL effect sharing across cell subsets with a mashr multivariate model.
# Part of the caQTL study code release. Paths shown as /PATH/TO/... are placeholders; edit for your environment.

file_rds <- commandArgs(trailingOnly = TRUE)[1]
dir_out <- commandArgs(trailingOnly = TRUE)[2]

library(ashr)
library(mashr)
library(tidyverse)
set.seed(1234)

# read RDS
dat = readRDS(file_rds)

# Create Vhat
data.temp = mash_set_data(dat$random.b,dat$random.s)
Vhat = estimate_null_correlation_simple(data.temp)

# set data
data.random = mash_set_data(dat$random.b,dat$random.s)
data.strong = mash_set_data(dat$strong.b,dat$strong.s)

U.pca = cov_pca(data.strong,5)
U.ed = cov_ed(data.strong, U.pca)

# fit mash model using random dataset
U.c = cov_canonical(data.random)
m = mash(data.random, Ulist = c(U.ed,U.c), outputlevel = 1)

# run mash
m2 = mash(data.strong, g=get_fitted_g(m), fixg=TRUE)

share_effect <- get_pairwise_sharing(m2)
share_sign <- get_pairwise_sharing(m2, factor=0)

write.table(share_effect, paste0(dir_out, "/share_effect.tsv"), sep="\t", quote=FALSE, col.names=NA)
write.table(share_sign, paste0(dir_out, "/share_sign.tsv"), sep="\t", quote=FALSE, col.names=NA)
