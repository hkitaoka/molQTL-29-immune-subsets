#!/bin/bash

#-------------------------------------------------------------------------------------------------------#
# 2025.02.03
# Hiroki Kitaoka
#-------------------------------------------------------------------------------------------------------#

GENOTYPE=$1
DIR_OUT=$2
PREFIX_OUT=$3

eval "$('/path/to/miniconda3/bin/conda' 'shell.bash' 'hook' 2> /dev/null)"
export OMP_NUM_THREADS=1

module use /usr/local/package/modulefiles/
module load apptainer

for chr in {1..22}; do
    singularity exec --nv ~/docker/tensorqtl_latest.sif \
    tensorqtl \
    ${GENOTYPE}/chr${chr} \
    ${DIR_OUT}/PEER/${PREFIX_OUT}.PEER_residuals.bed.gz \
    ${DIR_OUT}/permutation/${PREFIX_OUT}.chr${chr} \
    --dosages \
    --mode cis \
    --window 100000\
    --seed 12345
done

conda activate pytensorqtl

python -c '
import pandas as pd
import tensorqtl

df = pd.DataFrame()
for i in range(1, 23):
    tmp = pd.read_table("'${DIR_OUT}'/permutation/'${PREFIX_OUT}'.chr" + str(i) + ".cis_qtl.txt.gz")
    df = pd.concat([df, tmp], ignore_index=True)

tensorqtl.calculate_qvalues(df)
df.to_csv("'${DIR_OUT}'/permutation/'${PREFIX_OUT}'.all.cis_qtl.tsv.gz", compression="gzip", sep="\t", index=False)

df_sig = df[df["qval"]<0.05]
df_sig.to_csv("'${DIR_OUT}'/permutation/'${PREFIX_OUT}'.all.cis_qtl.FDR0.05.tsv.gz", compression="gzip", sep="\t", index=False)
'
