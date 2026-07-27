#!/bin/bash

#-------------------------------------------------------------------------------------------------------#
# 2025.02.03
# Hiroki Kitaoka
#-------------------------------------------------------------------------------------------------------#

NAME=$1
BED=$2
OUTDIR=$3
SHIFT=$4
EXTSIZE=$5

eval "$('/path/to/miniconda3/bin/conda' 'shell.bash' 'hook' 2> /dev/null)"
conda activate atac

mkdir -p ${OUTDIR}

# ===== MACS2 =====
echo "peakcalling using BED"
macs2 callpeak -t ${BED} \
    -f BED \
    -g hs -q 0.05 --nolambda --keep-dup all \
    --call-summits \
    --nomodel --shift ${SHIFT} --extsize ${EXTSIZE} \
    --outdir ${OUTDIR} -n ${NAME} \
    2> ${OUTDIR}/${NAME}.macs2.log