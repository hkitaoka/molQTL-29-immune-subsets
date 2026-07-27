#!/bin/bash

#-------------------------------------------------------------------------------------------------------#
# 2025.02.03
# Hiroki Kitaoka
#-------------------------------------------------------------------------------------------------------#

DIR_OUT=$1
PREFIX_OUT=$2

mkdir -p ${DIR_OUT}

eval "$('/path/to/miniconda3/bin/conda' 'shell.bash' 'hook' 2> /dev/null)"
conda activate atac

# sort bam by name
samtools sort -@ 4 -n ${DIR_OUT}/${PREFIX_OUT}.bam \
    > ${DIR_OUT}/tmp.sort_n.bam
# bam to bedpe
bedtools bamtobed -bedpe -i ${DIR_OUT}/tmp.sort_n.bam \
    > ${DIR_OUT}/tmp.bedpe 2> ${DIR_OUT}/bam2bedpe.log
# bedpe to bed and sort
cat ${DIR_OUT}/tmp.bedpe \
    | awk -v 'OFS=\t' '$1==$4 {print $1, $2, $6, $7, $6-$2}' \
    | LANG=C sort -V -k 1,1 -k 2,2n \
    > ${DIR_OUT}/${PREFIX_OUT}.bed
rm ${DIR_OUT}/tmp*