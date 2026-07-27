#!/usr/bin/env python3

#-------------------------------------------------------------------------------------------------------#
# 2025.02.03
# Hiroki Kitaoka
#-------------------------------------------------------------------------------------------------------#

# ===============================================================================
# This script convert a narrowPeak file outputted from MACS2 to format for downstream analysis.
# The width of peaks are fixed to 501 bp and overlap peaks are iteratively removed using normalized p-value.
# ===============================================================================

import sys
import pandas as pd

args = sys.argv
file_in = args[1]
file_out = args[2]
colnames = ("chr", "start", "end", "name", "score", "strand", "signalValue", "pValue", "qValue", "peak")

narrow_peaks = pd.read_table(file_in, header=None, names=colnames)
print(f"loaded peaks : {len(narrow_peaks)}")

# fix width
narrow_peaks["start"] = narrow_peaks["start"] + narrow_peaks["peak"] - 250
narrow_peaks["end"] = narrow_peaks["start"] + 501
narrow_peaks["peak"] = 250

# normalize p-value
pValue_sum = sum(narrow_peaks["pValue"])
narrow_peaks["pValue"] = narrow_peaks["pValue"] / pValue_sum * 10**6

# remove overlap
indices = narrow_peaks.sort_values(by='pValue', ascending=False).index
remained = set()
removed = set()

for idx in indices:
    if idx in removed:
        continue
    remained.add(idx)
    l = 1
    while idx-l>=0 and narrow_peaks["chr"].iloc[idx] == narrow_peaks["chr"].iloc[idx-l] and narrow_peaks["start"].iloc[idx] < narrow_peaks["end"].iloc[idx-l]:
        removed.add(idx-l)
        l += 1
    r = 1
    while idx+r<len(narrow_peaks) and narrow_peaks["chr"].iloc[idx] == narrow_peaks["chr"].iloc[idx+r] and narrow_peaks["start"].iloc[idx+r] < narrow_peaks["end"].iloc[idx]:
        removed.add(idx+r)
        r += 1

print(f"remained peaks : {len(remained)}")
print(f"removed peaks : {len(removed)}")

remained = sorted(remained)
remained_peaks = narrow_peaks.iloc[remained]

remained_peaks.to_csv(file_out, sep='\t', header=False, index=False)