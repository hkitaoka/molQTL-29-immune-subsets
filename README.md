# cis-eQTL and caQTL mapping across 29 immune cell types

## Overview

This repository contains the analysis pipelines used for **cis-eQTL and caQTL mapping across 29 immune cell types**, integrating chromatin accessibility (ATAC-seq) and gene expression (RNA-seq) data.

We retrieved peripheral blood immune cells from 72 healthy Japanese individuals and divided them into 29 fluorescence-activated cell-sorted (FACS) immune cell types. We performed bulk RNA-seq and ATAC-seq to map eQTLs and caQTLs across the cell types. 

The eQTLs and caQTLs were mapped against matched genotype data using [tensorQTL](https://github.com/broadinstitute/tensorqtl), with RNA-seq processing following the [GTEx pipeline](https://github.com/broadinstitute/gtex-pipeline).

![Analysis overview](overview.png)

## Repository structure

```
scripts/
├── cis-QTL_mapping/   # eQTL & caQTL mapping pipelines (ATAC-seq, RNA-seq, tensorQTL)
└── analysis/          # downstream analysis & figures
```

## Workflow

**ATAC-seq / caQTL**
1. Read mapping and filtering — `ATAC-seq_mapping_pipeline.sh`, `ATAC-seq_metrics_pipeline.sh`
2. Peak definition per cell type — `merge_subset_bam.sh` → `merged_bam2bed.sh` → `peakcall_summits.sh` → `define_subset_peaks.py`
3. Quantification — `featureCounts.sh` → `merge_featureCounts.R` → `count_normalization.R`
4. Residual preparation — `cis_caQTL_preparation.sh` (PEER); QTL mapping — `tensorqtl_cis.sh` / `tensorqtl_cis_nominal.sh`

**RNA-seq / eQTL**
1. Read mapping and quantification — `RNA-seq_GTEx_pipeline.sh` (STAR / RNA-SeQC / RSEM)
2. QTL mapping — `tensorqtl_cis.sh` / `tensorqtl_cis_nominal.sh`

**Downstream analysis** (`scripts/analysis/`)
- Colocalization — `coloc_qtl_gwas.R` (QTL × GWAS), `coloc_caqtl_eqtl.R` (caQTL × eQTL)
- Effect sharing across cell types — `mash_cross_subset_sharing.R` (mashr)
- Partitioned heritability — `ldsc_partitioned_heritability.sh` (S-LDSC)
- Functional annotation / motif enrichment — `functional_annotation_enrichment.R`, `motif_enrichment_homer.sh`
- External replication — `cima_replication_overlap.R` (CIMA caQTL), `overlap_oasis_eqtl.R` (OASIS eQTL), `pi1_replication_dice.R` (DICE eQTL)
- Distance analyses — `gene_distance_plot.R`
- Figures — `figure_main_plots.R`

> **Note:** Paths at the top of each script (marked *"PLEASE REWRITE FILE PATHS..."*) must be adapted to your own environment (conda, reference genome, container images).

## Data availability

The RNA-seq, ATAC-seq, and scRNA-seq files will be available upon publication at a public data repository. The general eQTL and caQTL summary statistics for all tested variant-gene/peak pairs, as well as btcEnh regions identified by ReapTEC, will be accessed by applying at a public data repository. Meta-analyzed GWAS summary statistics (SLE, Graves’ disease, and hepatitis B) will be publicly deposited at a public data repository. molQTL data can be interactively and visually accessed in the IMMAGINE database (https://immagine.jp).

## Citation

Kitaoka H, Fujimoto R, Hisano S, et al, "Expression and chromatin accessibility quantitative trait loci of fluorescence-activated cell-sorted 29 immune cell types in East Asian ancestry uncovers immune-mediated disease mechanisms", In revision

## Contact

Hiroki Kitaoka: kitaokahir_at_m.u-tokyo.ac.jp, kitaoka-cib_at_umin.ac.jp
