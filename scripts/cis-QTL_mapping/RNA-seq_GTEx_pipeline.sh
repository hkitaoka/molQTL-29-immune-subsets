#!/bin/bash
# 2024.11.02 (update 2024.11.14)
# Rintaro Fujimoto


# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# ####################################################################################
# ###                                                                              ###
# ###   PLEASE REWRITE FILE PATHS IN THIS SECTION ACCORDING TO YOUR ENVIRONMENT!   ###
# ###                                                                              ###
# ####################################################################################

# ===== initialize conda =====
eval "$('/path/to/miniconda3/bin/conda' 'shell.bash' 'hook' 2> /dev/null)"
conda activate rnaseq

# ===== load apptainer =====
module use /usr/local/package/modulefiles/
module load apptainer

# ===== set valiables =====
FASTQ1=$1 
FASTQ2=$2
DIR_OUT=$3
PREFIX_OUT=$4
VCF=$5

# "DIR_OUT" must be absolute path, since MarkDuplicates does not work well with a relative path.

# ex)
# FASTQ1=/path/to/fastq/SAMPLE001_R1.fastq.gz
# FASTQ2=/path/to/fastq/SAMPLE001_R2.fastq.gz
# DIR_OUT=/path/to/output/SAMPLE001
# PREFIX_OUT=SAMPLE001
# VCF=/path/to/genotype/SAMPLE001.snps.het.vcf.gz

# reference
STAR_INDEX=~/Data/gtex-resources/STAR_genomes/star_index_GRCh38_noALT_noHLA_noDecoy_ERCC_v39_oh99
GENCODE_GTF=~/Data/gtex-resources/GENCODE/gencode.v39.GRCh38.ERCC.genes.gtf
RSEM_REFERENCE=~/Data/gtex-resources/RSEM_references/rsem_reference_GRCh38_gencode39_ercc

THREADS=8

# ===== create directories ===== 
mkdir -p \
    ${DIR_OUT} \
    ${DIR_OUT}/fastqc_output \
    ${DIR_OUT}/trimgalore_output \
    ${DIR_OUT}/star_output \
    ${DIR_OUT}/rnaseqc_output \
    ${DIR_OUT}/rsem_output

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
# 2. mapping (STAR)
# ============================================================
singularity exec ~/docker/gtex_rnaseq_V10.sif /src/run_STAR.py \
    ${STAR_INDEX} \
    ${FASTQ1_trim} \
    ${FASTQ2_trim} \
    ${PREFIX_OUT} \
    --threads ${THREADS} \
    --waspOutputMode 'SAMtag' \
    --varVCFfile ${VCF} \
    --output_dir ${DIR_OUT}/star_output

# mark duplicates (Picard)
singularity exec ~/docker/gtex_rnaseq_V10.sif /src/run_MarkDuplicates.py \
    ${DIR_OUT}/star_output/${PREFIX_OUT}.Aligned.sortedByCoord.out.bam \
    ${PREFIX_OUT}.Aligned.sortedByCoord.out.md \
    --output_dir ${DIR_OUT}/star_output

singularity exec ~/docker/gtex_rnaseq_V10.sif samtools index \
    ${DIR_OUT}/star_output/${PREFIX_OUT}.Aligned.sortedByCoord.out.md.bam

rm ${DIR_OUT}/star_output/${PREFIX_OUT}.Aligned.sortedByCoord.out.bam
rm ${DIR_OUT}/star_output/${PREFIX_OUT}.Aligned.sortedByCoord.out.bam.bai


# ============================================================
# 3. gene-level quantification and QC (RNA-SeQC)
# ============================================================
singularity exec ~/docker/gtex_rnaseq_V10.sif /src/run_rnaseqc.py \
    ${GENCODE_GTF} \
    ${DIR_OUT}/star_output/${PREFIX_OUT}.Aligned.sortedByCoord.out.md.bam \
    ${PREFIX_OUT} \
    --output_dir ${DIR_OUT}/rnaseqc_output


# ============================================================
# 4. transcript-level quantification (RSEM)
# ============================================================
singularity exec ~/docker/gtex_rnaseq_V10.sif /src/run_RSEM.py \
    ${RSEM_REFERENCE} \
    ${DIR_OUT}/star_output/${PREFIX_OUT}.Aligned.toTranscriptome.out.bam \
    ${DIR_OUT}/rsem_output/${PREFIX_OUT} \
    --threads ${THREADS}
