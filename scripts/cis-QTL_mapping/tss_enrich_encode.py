# This script calculates the read count and TSS enrichment and draws a TSS enrichment graph,
# based on the ENCODE script and Greenleaf's normalization method.
# https://github.com/ENCODE-DCC/atac-seq-pipeline/blob/master/src/encode_task_tss_enrich.py

import sys
import os
import pybedtools
import metaseq
import matplotlib.pyplot as plt
plt.switch_backend('agg')
import numpy as np

bam_file = sys.argv[1]
prefix = sys.argv[2]

file_tss = os.path.expanduser("~/Data/ATAC_pipeline/tss.bed.gz")
file_chromsize = os.path.expanduser("~/Data/ATAC_pipeline/GRCh38_EBV.chrom.sizes.tsv")

bp_edge = 2000
read_len = 100
bins = 400

tss = pybedtools.BedTool(file_tss)
tss_ext = tss.slop(b=bp_edge, g=file_chromsize)
bam = metaseq.genomic_signal(bam_file, 'bam')
# read_count =  int(bam.mapped_read_count())

# Shift to center the read on the cut site
bam_array = bam.array(tss_ext, bins=bins, shift_width=-read_len/2,
                        processes=None, stranded=True)

# normalization
num_edge_bins = int(100/(2*bp_edge/bins))
bin_means = bam_array.mean(axis=0)
avg_noise = (sum(bin_means[:num_edge_bins]) + sum(bin_means[-num_edge_bins:])) / (2*num_edge_bins)
bam_array /= avg_noise

# the highest TSS enrichment value
tss_point_val = max(bam_array.mean(axis=0))

# write read count and TSS enrichment
tss_log_file = prefix + ".TSS_enrichment.tsv"
with open(tss_log_file, 'w') as fp:
    fp.write("TSS_enrichment"+"\n"+str(tss_point_val))

# plot
fig = plt.figure()
ax = fig.add_subplot(111)
x = np.linspace(-bp_edge, bp_edge, bins)

ax.plot(x, bam_array.mean(axis=0), color='r', label='Mean')
ax.axvline(0, linestyle=':', color='k')

ax.set_xlabel('Distance from TSS (bp)')
ax.set_ylabel('TSS Enrichment')
ax.legend(loc='best')

fig.savefig(prefix + ".encode_tss_enrich.png")