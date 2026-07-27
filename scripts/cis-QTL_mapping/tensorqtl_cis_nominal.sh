#!/bin/bash

#-------------------------------------------------------------------------------------------------------#
# 2025.02.03
# Hiroki Kitaoka
#-------------------------------------------------------------------------------------------------------#

GENOTYPE=$1
DIR_OUT=$2
PREFIX_OUT=$3

export OMP_NUM_THREADS=1

module use /usr/local/package/modulefiles/
module load apptainer

for chr in {1..22}; do
    singularity exec --nv ~/docker/tensorqtl_latest.sif \
    tensorqtl \
    ${GENOTYPE}/chr${chr} \
    ${DIR_OUT}/PEER/${PREFIX_OUT}.PEER_residuals.bed.gz \
    ${DIR_OUT}/nominal/${PREFIX_OUT} \
    --dosages \
    --mode cis_nominal \
    --window 100000 \
    --seed 12345
done