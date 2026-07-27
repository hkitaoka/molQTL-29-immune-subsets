#!/bin/bash

#-------------------------------------------------------------------------------------------------------#
# ATAC-seq calculating metrics pipeline
# 2025.02.03
# Hiroki Kitaoka 
#-------------------------------------------------------------------------------------------------------#


# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# ####################################################################################
# ###                                                                              ###
# ###   PLEASE REWRITE FILE PATHS IN THIS SECTION ACCORDING TO YOUR ENVIRONMENT!   ###
# ###                                                                              ###
# ####################################################################################

# directory of this script (so helper scripts are found regardless of the working directory)
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# ===== initialize conda =====
eval "$('/path/to/miniconda3/bin/conda' 'shell.bash' 'hook' 2> /dev/null)"
conda activate atac

# ===== set valiables =====
DIR_OUT=$1
PREFIX_OUT=$2

# reference
Bowtie2_REFERENCE=~/Data/bowtie2_references/bowtie2_index_GRCh38_noALT_noHLA_noDecoy
BLACKLIST=~/Data/ENCODE_blacklist/hg38-blacklist.v2.bed.gz

THREADS=8

# ============================================================
# metrics for each samples
# ============================================================

echo -e "Sample\t${PREFIX_OUT}" > ${DIR_OUT}/metrics/${PREFIX_OUT}.atac_metrics.tsv

# ===== samtools stats =====
samtools stats ${DIR_OUT}/bowtie2_output/${PREFIX_OUT}.rm_dup.bam > ${DIR_OUT}/metrics/${PREFIX_OUT}.rm_dup.stats.txt
samtools stats ${DIR_OUT}/bowtie2_output/${PREFIX_OUT}.rm_dup_chrm.rm_blacklist.bam > ${DIR_OUT}/metrics/${PREFIX_OUT}.rm_dup_chrm.rm_blacklist.stats.txt

# ===== chrM ratio =====
CNT_ALL_MT=$(samtools view -c ${DIR_OUT}/bowtie2_output/${PREFIX_OUT}.rm_dup.bam)
CNT_MT=$(samtools view -c ${DIR_OUT}/bowtie2_output/${PREFIX_OUT}.rm_dup.bam chrM)
RATIO_MT=$(awk "BEGIN {print $CNT_MT/$CNT_ALL_MT}")

# ===== calculate blacklist region ratio =====
CNT_ALL=$(samtools view -c ${DIR_OUT}/bowtie2_output/${PREFIX_OUT}.rm_dup_chrm.bam)
CNT_BL=$(samtools view -L ${BLACKLIST} ${DIR_OUT}/bowtie2_output/${PREFIX_OUT}.rm_dup_chrm.bam | wc -l)
RATIO_BL=$(awk "BEGIN {print $CNT_BL/$CNT_ALL}")

echo -e "Sample\tread_counts_before_rm_chrM\tchrM_read_counts\tchrM_ratio\tread_counts\tBlacklist_ratio\n${PREFIX_OUT}\t${CNT_ALL_MT}\t${CNT_MT}\t${RATIO_MT}\t${CNT_ALL}\t${RATIO_BL}" \
    > "${DIR_OUT}/metrics/${PREFIX_OUT}.chrM_metrics.tsv"

# ===== TSS enrichment =====
# based on ENCODE pipeline (https://github.com/ENCODE-DCC/atac-seq-pipeline/issues/50)
conda activate atac_py2
python "${SCRIPT_DIR}/tss_enrich_encode.py" \
    ${DIR_OUT}/bowtie2_output/${PREFIX_OUT}.rm_dup_chrm.rm_blacklist.bam \
    ${DIR_OUT}/metrics/${PREFIX_OUT}
conda deactivate
paste ${DIR_OUT}/metrics/${PREFIX_OUT}.chrM_metrics.tsv ${DIR_OUT}/metrics/${PREFIX_OUT}.TSS_enrichment.tsv \
    > ${DIR_OUT}/metrics/${PREFIX_OUT}.atac_metrics.tsv

# ===== PBC metrics =====
samtools sort -@ 8 -n ${DIR_OUT}/bowtie2_output/${PREFIX_OUT}.sorted.bam -o ${DIR_OUT}/bowtie2_output/${PREFIX_OUT}.name_sorted.bam

bedtools bamtobed -bedpe -i ${DIR_OUT}/bowtie2_output/${PREFIX_OUT}.name_sorted.bam \
    | awk 'BEGIN{OFS="\t"}{print $1,$2,$4,$6,$9,$10}' \
    | grep -v 'chrM' \
    | sort \
    | uniq -c \
    | awk 'BEGIN{mt=0;m0=0;m1=0;m2=0} 
             ($1==1){m1=m1+1} 
             ($1==2){m2=m2+1} 
             {m0=m0+1} 
             {mt=mt+$1} 
             END{print "TotalReadPairs\tDistinctReadPairs\tOneReadPair\tTwoReadPairs\tNRF\tPBC1\tPBC2"
                 printf "%d\t%d\t%d\t%d\t%.6f\t%.6f\t%.6f\n", mt, m0, m1, m2, m0/mt, m1/m0, m1/m2}'  \
    > ${DIR_OUT}/metrics/${PREFIX_OUT}.PBC_metrics.tsv

# remove redundant files
rm ${DIR_OUT}/bowtie2_output/${PREFIX_OUT}.sorted.bam
rm ${DIR_OUT}/bowtie2_output/${PREFIX_OUT}.sorted.bam.bai
rm ${DIR_OUT}/bowtie2_output/${PREFIX_OUT}.rm_dup.bam
rm ${DIR_OUT}/bowtie2_output/${PREFIX_OUT}.rm_dup.bam.bai
rm ${DIR_OUT}/bowtie2_output/${PREFIX_OUT}.name_sorted.bam
rm ${DIR_OUT}/metrics/${PREFIX_OUT}.chrM_metrics.tsv
rm ${DIR_OUT}/metrics/${PREFIX_OUT}.TSS_enrichment.tsv