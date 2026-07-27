#!/bin/bash

# Stratified LD score regression (partitioned heritability) of a GWAS trait over per-subset caQTL annotations.
# Part of the caQTL study code release. Paths shown as /PATH/TO/... are placeholders; edit for your environment.

Trait_id=$1
SUMSTATS_DIR=$2
DIR_IN=$3
DIR_OUT=$4

# Activate the required conda environment before running (see README).

export PATH=/PATH/TO/tools/ldsc:$PATH

conda activate ldsc2
SUBSET_LIST=/PATH/TO/project/ATAC/sample_list/28subsets.tsv
SUMSTATS=${SUMSTATS_DIR}/${Trait_id}_munged.sumstats.gz

cat ${SUBSET_LIST} | while IFS=" " read -r SUBSET; do
    mkdir -p ${DIR_OUT}/${Trait_id}
    ldsc.py \
        --h2 ${SUMSTATS} \
        --ref-ld-chr ${DIR_IN}/${SUBSET}/chr,/PATH/TO/reference/LDscore/1000G_Phase3_EAS_baselineLD_v2.2_ldscores_create/baselineLD. \
        --w-ld-chr /PATH/TO/reference/LDscore/1000G_Phase3_EAS_weights_hm3_no_MHC/weights.EAS.hm3_noMHC. \
        --overlap-annot \
        --frqfile-chr /PATH/TO/reference/LDscore/1000G_Phase3_EAS_FRQ/1000G.EAS.QC. \
        --out ${DIR_OUT}/${Trait_id}/${SUBSET}_partitioned_h2 \
        --print-snps /PATH/TO/reference/LDscore/w_hm3.snplist.fixed
done
