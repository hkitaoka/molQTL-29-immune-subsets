#!/bin/bash

#-------------------------------------------------------------------------------------------------------#
# 2025.02.03
# Hiroki Kitaoka
#-------------------------------------------------------------------------------------------------------#

DIR_OUT=$1
SAF_FILE=$2
BAM_FILE=$3
SAMPLE_ID=$4
QTL_OUT=$5

eval "$('/path/to/miniconda3/bin/conda' 'shell.bash' 'hook' 2> /dev/null)"

# featureCounts
conda activate featcount
mkdir -p ${DIR_OUT}

featureCounts -p --countReadPairs -B -C -T 1 -F SAF\
    -a ${SAF_FILE} \
    -o ${DIR_OUT}/${SAMPLE_ID}_ref_peaks.counts \
    ${BAM_FILE}