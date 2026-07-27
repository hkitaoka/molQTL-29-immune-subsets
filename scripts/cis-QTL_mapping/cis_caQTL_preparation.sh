#!/bin/bash

# ===== initialize conda =====
eval "$('/path/to/miniconda3/bin/conda' 'shell.bash' 'hook' 2> /dev/null)"

# ===== load apptainer =====
module use /usr/local/package/modulefiles/
module load apptainer

# ===== set valiables =====
EXPRESSION=$1
COVARIATES=$2
N_PEER=$3
GENOTYPE=$4
DIR_OUT=$5
PREFIX_OUT=$6

export OMP_NUM_THREADS=1

# ===== create directories ===== 
mkdir -p \
    ${DIR_OUT} ${DIR_OUT}/PEER ${DIR_OUT}/permutation ${DIR_OUT}/nominal

# ===========================================
# PEER
# ===========================================

# PEER
singularity exec ~/docker/gtex_eqtl_V10.sif \
Rscript /src/run_PEER.R \
    ${EXPRESSION} \
    ${PREFIX_OUT} \
    ${N_PEER} \
    --covariates ${COVARIATES} \
    -o ${DIR_OUT}/PEER

# shape residuals for tensorQTL input
conda activate r_env
zcat ${EXPRESSION} \
    | cut -f 1-3 \
    | paste - ${DIR_OUT}/PEER/${PREFIX_OUT}.PEER_residuals.txt \
    | awk 'NR==1 {print; next} { $2 = $2 + 250; $3 = $3 - 250; print }' OFS="\t" \
    | bgzip -c \
    > ${DIR_OUT}/PEER/${PREFIX_OUT}.PEER_residuals.bed.gz
tabix -p bed ${DIR_OUT}/PEER/${PREFIX_OUT}.PEER_residuals.bed.gz
conda deactivate