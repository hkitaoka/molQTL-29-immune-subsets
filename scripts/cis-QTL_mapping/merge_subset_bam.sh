#!/bin/bash

#-------------------------------------------------------------------------------------------------------#
# 2025.02.03
# Hiroki Kitaoka
#-------------------------------------------------------------------------------------------------------#

SAMPLE_LIST=$1
SUBSET=$2

mkdir -p ATAC_pipeline_output/${SUBSET}/macs2

eval "$('/path/to/miniconda3/bin/conda' 'shell.bash' 'hook' 2> /dev/null)"
conda activate atac

cat ${SAMPLE_LIST} \
    | awk -v subset="${SUBSET}" '$6 == subset {print "ATAC_pipeline_output/" $1 "/bowtie2_output/" $1 ".rm_dup_chrm.rm_blacklist.bam"}' \
    > ATAC_pipeline_output/${SUBSET}/macs2/${SUBSET}.sample_id.txt 

samtools merge -o ATAC_pipeline_output/${SUBSET}/macs2/${SUBSET}.merged.bam \
    `cat ATAC_pipeline_output/${SUBSET}/macs2/${SUBSET}.sample_id.txt`
samtools index ATAC_pipeline_output/${SUBSET}/macs2/${SUBSET}.merged.bam