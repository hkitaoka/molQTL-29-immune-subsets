#!/bin/bash

#-------------------------------------------------------------------------------------------------------#
# ATAC-seq mapping pipeline
# 2024.12.21
# Hiroki Kitaoka
#-------------------------------------------------------------------------------------------------------#

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# ####################################################################################
# ###                                                                              ###
# ###   PLEASE REWRITE FILE PATHS IN THIS SECTION ACCORDING TO YOUR ENVIRONMENT!   ###
# ###                                                                              ###
# ####################################################################################

# ===== initialize conda =====
eval "$('/path/to/miniconda3/bin/conda' 'shell.bash' 'hook' 2> /dev/null)"
conda activate atac

# ===== set valiables =====
FASTQ1=$1
FASTQ2=$2
DIR_OUT=$3
PREFIX_OUT=$4

# ex)
# FASTQ1=/path/to/fastq/SAMPLE001_R1.fastq.gz
# FASTQ2=/path/to/fastq/SAMPLE001_R2.fastq.gz
# DIR_OUT=/path/to/output/ATAC
# PREFIX_OUT=SAMPLE001

# reference
Bowtie2_REFERENCE=~/Data/bowtie2_references/bowtie2_index_GRCh38_noALT_noHLA_noDecoy
BLACKLIST=~/Data/ENCODE_blacklist/hg38-blacklist.v2.bed.gz

THREADS=8

# ===== create directories ===== 
mkdir -p \
    ${DIR_OUT} \
    ${DIR_OUT}/fastqc_output \
    ${DIR_OUT}/trimgalore_output \
    ${DIR_OUT}/bowtie2_output \
    ${DIR_OUT}/metrics

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# ============================================================
# 0. quality check (FastQC)
# ============================================================
fastqc -o ${DIR_OUT}/fastqc_output --nogroup -k 8 -t 8 ${FASTQ1}
fastqc -o ${DIR_OUT}/fastqc_output --nogroup -k 8 -t 8 ${FASTQ2}

# ============================================================
# 1. trimming (Trim Galore!) 
# ============================================================
trim_galore \
    --paired -q 0 --length 20 \
    ${FASTQ1} \
    ${FASTQ2} \
    --basename ${PREFIX_OUT} \
    --fastqc --fastqc_args "--nogroup" \
    -o ${DIR_OUT}/trimgalore_output

FASTQ1_trim="${DIR_OUT}/trimgalore_output/${PREFIX_OUT}_val_1.fq.gz"
FASTQ2_trim="${DIR_OUT}/trimgalore_output/${PREFIX_OUT}_val_2.fq.gz"

# ============================================================
# 2. mapping (bowtie2)
# ============================================================
bowtie2 \
    --maxins 2000 --threads 4 \
    --rg-id group1 --rg "SM:${PREFIX_OUT}" --rg "PL:ILLUMINA" \
    -x ${Bowtie2_REFERENCE} \
    -1 ${FASTQ1_trim} -2 ${FASTQ2_trim} \
    -S ${DIR_OUT}/bowtie2_output/${PREFIX_OUT}.sam \
    2> ${DIR_OUT}/bowtie2_output/${PREFIX_OUT}.bowtie2.log

# sam2bam and sort
samtools view -@ 2 -h -b -F 1804 -f 2 -q 30 ${DIR_OUT}/bowtie2_output/${PREFIX_OUT}.sam \
    | samtools sort -@ 2 \
    > ${DIR_OUT}/bowtie2_output/${PREFIX_OUT}.sorted.bam
samtools index ${DIR_OUT}/bowtie2_output/${PREFIX_OUT}.sorted.bam

# remove duplicates by picard MarkDuplicates
picard MarkDuplicates \
    INPUT=${DIR_OUT}/bowtie2_output/${PREFIX_OUT}.sorted.bam \
    OUTPUT=${DIR_OUT}/bowtie2_output/${PREFIX_OUT}.rm_dup.bam \
    METRICS_FILE=${DIR_OUT}/bowtie2_output/${PREFIX_OUT}.markdup_metrics.txt \
    REMOVE_DUPLICATES=true \
    ASSUME_SORTED=true \
    VALIDATION_STRINGENCY=LENIENT
samtools index ${DIR_OUT}/bowtie2_output/${PREFIX_OUT}.rm_dup.bam

# remove mitochondrial chromosome
samtools view -@ 2 -h -b ${DIR_OUT}/bowtie2_output/${PREFIX_OUT}.rm_dup.bam chr{1..22} chr{X,Y} \
    | samtools sort -@ 2 \
    > ${DIR_OUT}/bowtie2_output/${PREFIX_OUT}.rm_dup_chrm.bam
samtools index ${DIR_OUT}/bowtie2_output/${PREFIX_OUT}.rm_dup_chrm.bam

# ===== remove blacklist region =====
bedtools intersect \
    -a ${DIR_OUT}/bowtie2_output/${PREFIX_OUT}.rm_dup_chrm.bam \
    -b ${BLACKLIST} \
    -v \
    > ${DIR_OUT}/bowtie2_output/${PREFIX_OUT}.rm_dup_chrm.rm_blacklist.bam
samtools index ${DIR_OUT}/bowtie2_output/${PREFIX_OUT}.rm_dup_chrm.rm_blacklist.bam

# # remove redundant files
rm ${DIR_OUT}/bowtie2_output/${PREFIX_OUT}.sam