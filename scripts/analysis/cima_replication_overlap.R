#!/usr/bin/env Rscript

# Replication overlap of our caQTL peaks against the external CIMA cohort caQTL.
# Part of the caQTL study code release. Paths shown as /PATH/TO/... are placeholders; edit for your environment.

library(data.table)

disc_name <- commandArgs(trailingOnly = TRUE)[1]
result_dir <- commandArgs(trailingOnly = TRUE)[2]

subsets <- c(
  "Atypical_Bm_ITGAX","Bn_TCL1A","CD4_CTL_GZMH","CD4_Tcm_CXCR5","CD4_Tcm_IFI44L","CD4_Tem_CCR7neg","CD4_Tfh-like_CXCR5",
  "CD4_Th1-like_GZMK","CD4_Th17-like_RORC","CD4_Th_LMNA","CD4_Th_TNFRSF11A","CD4_Tn_CCR7","CD4_Tr1_IL10","CD4_Treg_FCRL3","CD4_Treg_FOXP3",
  "CD8_CTL_GZMB","CD8_Tem_CCR7neg","CD8_Tn_CCR7","DC2_CD1C","MAIT_SLC4A10","MK_GP9","Mature_NK_dim_FCGR3A","NKT_NCR1","NK_bright_XCL1","Plasma_IGHA1",
  "Proliferative_T_MKI67","Switched_Bm_IGHDneg","Switched_Bm_IGHE","Switched_activated_Bm_CD86","Transitional_B_MME","Transitional_NK_GZMK","Unswitched_Bm_CD1C",
  "cMono_CD14","cMono_IFI44L","cMono_IL1B","gdT2_GZMH","gdT2_IL12RB2","intMono_GFRA2","ncMono_C1QA","ncMono_FCGR3A","pDC_IRF4","pre-Switched_Bm_JAM3"
)

if (is.na(result_dir)) {
  stop("Usage: Rscript cima_replication_overlap.R <disc_name|ALL> <result_dir>")
}

dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)

rep_base_dir <- "/PATH/TO/project/cis_caQTL"
rep_files <- Sys.glob(file.path(rep_base_dir, "*", "permutation", "*.all.cis_qtl.tsv.gz"))

if (length(rep_files) == 0) {
  stop("No replication files found under: ", rep_base_dir)
}

extract_chr_pos <- function(variant_ids) {
  parts <- tstrsplit(as.character(variant_ids), "[:_]", fixed = FALSE, keep = 1:2)
  data.table(
    match_chr = sub("^chr", "", parts[[1]]),
    match_pos = suppressWarnings(as.integer(parts[[2]]))
  )
}

process_discovery_subset <- function(disc_name, result_dir, rep_files) {
  disc_file <- file.path("data", "CIMA", paste0(disc_name, "_caQTL.with_ref_peak.tsv.gz"))

  if (!file.exists(disc_file)) {
    warning("Discovery file not found, skipping: ", disc_file)
    return(NULL)
  }

  disc_raw <- fread(disc_file)
  setDT(disc_raw)

  required_disc_cols <- c("ref_peak_name", "variant_id")
  missing_disc_cols <- setdiff(required_disc_cols, names(disc_raw))
  if (length(missing_disc_cols) > 0) {
    stop(
      "Discovery file is missing required columns: ",
      paste(missing_disc_cols, collapse = ", ")
    )
  }

  disc <- cbind(
    disc_raw,
    extract_chr_pos(disc_raw$variant_id)
  )

  disc <- disc[
    !is.na(ref_peak_name) & !is.na(match_chr) & !is.na(match_pos),
    .(
      disc_peak_id = ref_peak_name,
      variant_id,
      match_chr,
      match_pos,
      pval_nominal,
      pval_perm,
      pval_beta,
      slope,
      slope_se,
      study_wise_qval
    )
  ]

  out_list <- vector("list", length(rep_files))

  for (i in seq_along(rep_files)) {
    rep_file <- rep_files[i]
    message("Processing discovery=", disc_name, " replication=", rep_file)

    rep_raw <- fread(rep_file)
    setDT(rep_raw)

    required_rep_cols <- c("phenotype_id", "variant_id", "qval")
    missing_rep_cols <- setdiff(required_rep_cols, names(rep_raw))
    if (length(missing_rep_cols) > 0) {
      stop(
        "Replication file is missing required columns: ",
        paste(missing_rep_cols, collapse = ", "),
        " in ",
        rep_file
      )
    }

    rep_raw <- rep_raw[!grepl("^chrX", variant_id)]

    rep_tested_peak_ids <- unique(rep_raw$phenotype_id)
    disc_in_rep <- disc[disc_peak_id %in% rep_tested_peak_ids]

    rep_sig <- rep_raw[
      qval < 0.05,
      .(
        rep_peak_id = phenotype_id,
        variant_id,
        qval,
        slope
      )
    ]

    n_disc_peak_ids <- uniqueN(disc_in_rep$disc_peak_id)
    n_rep_peak_ids <- uniqueN(rep_sig$rep_peak_id)
    overlap_peak_ids <- intersect(unique(disc_in_rep$disc_peak_id), unique(rep_sig$rep_peak_id))
    n_overlap_peak_ids <- length(overlap_peak_ids)

    overlap_rate_disc <- if (n_disc_peak_ids > 0) n_overlap_peak_ids / n_disc_peak_ids else NA_real_
    overlap_rate_rep <- if (n_rep_peak_ids > 0) n_overlap_peak_ids / n_rep_peak_ids else NA_real_

    cell_type <- basename(dirname(dirname(rep_file)))

    message(
      "discovery=", disc_name,
      " replication=", cell_type,
      " number of overlapping peak IDs = ", n_overlap_peak_ids
    )

    out_list[[i]] <- data.table(
      discovery = disc_name,
      cell_type = cell_type,
      n_disc_peak_ids = n_disc_peak_ids,
      n_rep_peak_ids = n_rep_peak_ids,
      n_overlap_peak_ids = n_overlap_peak_ids,
      overlap_rate_disc = overlap_rate_disc,
      overlap_rate_rep = overlap_rate_rep
    )

    rm(rep_raw, rep_tested_peak_ids, disc_in_rep, rep_sig, overlap_peak_ids)
    gc()
  }

  result <- rbindlist(out_list, use.names = TRUE, fill = TRUE)
  setorder(result, -n_overlap_peak_ids, cell_type)

  fwrite(result, file.path(result_dir, paste0(disc_name, "_overlap_summary.tsv")), sep = "\t")
  result
}

disc_names <- if (disc_name %in% c("ALL", "all")) subsets else disc_name

all_results <- lapply(disc_names, process_discovery_subset, result_dir = result_dir, rep_files = rep_files)
all_results <- Filter(Negate(is.null), all_results)

if (length(all_results) == 0) {
  stop("No discovery subsets were processed.")
}

combined_result <- rbindlist(all_results, use.names = TRUE, fill = TRUE)
fwrite(combined_result, file.path(result_dir, "CIMA_overlap_summary.all_subsets.tsv"), sep = "\t")
