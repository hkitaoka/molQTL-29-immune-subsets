#!/bin/bash

# HOMER de novo / known transcription-factor motif enrichment on caQTL peak regions.
# Part of the caQTL study code release. Paths shown as /PATH/TO/... are placeholders; edit for your environment.

SUBSET=$1
PEAK_FILE=$2
GENOME_REF=$3
MOTIF=$4
OUT_DIR=$5
SIZE=$6

# Activate the required conda environment before running (see README).
conda activate homer

mkdir -p HOMER/${SUBSET}
findMotifsGenome.pl ${PEAK_FILE} \
    ${GENOME_REF} \
    ${OUT_DIR} \
    -size ${SIZE} -p 4
