# ============================================================
# 5. TCGA-LUSC - TUMOR vs NORMAL ANALYSIS
#
# A: Paired tumor-normal samples (all available patients)
# B: Thesis tumor cohort vs all available normals
# C: Full TCGA-LUSC tumor cohort vs all normals
#
# Gene expression: 6 selected genes
# Mature miRNA expression: 2 selected miRNAs
# ============================================================


# ------------------------------------------------------------
# 1. LIBRARIES AND PATHS
# ------------------------------------------------------------

# Install once if necessary:
# install.packages(c("data.table", "ggplot2", "clubSandwich"))

library(data.table)
library(ggplot2)
library(clubSandwich)

base_dir <- "tumor-normal_analysis"

file_deg <- file.path(
  base_dir, "LUNG_Gene_Expression_DEG.csv"
)

file_rna <- file.path(
  base_dir, "matrix_RNAseq_LUSC.csv"
)

file_mir <- file.path(
  base_dir, "matrix_miRNAseq_LUSC.csv"
)

output_dir <- file.path(base_dir, "analysis_results")
plot_dir <- file.path(output_dir, "boxplots")

dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

# Selected features
selected_genes <- c(
  "NRCAM", "SNAI2", "ATAD2",
  "SLC7A11", "KLF9", "BUB1"
)

selected_mirnas <- c(
  "hsa-miR-218-5p"
)

# Keep original expression scale by default.
# Set TRUE only after verifying that a log2(x+1)
# transformation is appropriate for these values.
use_log2 <- FALSE


# ------------------------------------------------------------
# 2. READ THE 106 REFERENCE PATIENTS
# ------------------------------------------------------------

deg_header <- names(fread(
  file_deg,
  sep = ";",
  nrows = 0,
  check.names = FALSE
))

reference_barcodes <- deg_header[-1]
reference_patients <- substr(reference_barcodes, 1, 12)

stopifnot(length(reference_patients) == 106)
stopifnot(!anyDuplicated(reference_patients))

ref_lookup <- setNames(
  reference_barcodes,
  reference_patients
)

cat("Thesis patients:", length(reference_patients), "\n")


# ------------------------------------------------------------
# 3. TCGA BARCODE FUNCTIONS
# ------------------------------------------------------------

get_patient <- function(x) substr(x, 1, 12)
get_type <- function(x) substr(x, 14, 15)

make_sample_metadata <- function(sample_ids) {
  
  # Accept TCGA sample barcodes only
  sample_ids <- sample_ids[
    grepl("^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-", sample_ids)
  ]
  
  meta <- data.table(
    barcode = sample_ids,
    patient_id = get_patient(sample_ids),
    type = get_type(sample_ids)
  )
  
  # 01: Primary tumor; 11: Solid tissue normal
  meta <- meta[type %in% c("01", "11")]
  
  meta[, tissue := fifelse(
    type == "01", "Tumor", "Normal"
  )]
  
  meta[, in_thesis := patient_id %in% reference_patients]
  
  # Prefer the corresponding reference sample/portion
  # when available. This is especially relevant for
  # patients with multiple RNA-seq aliquots.
  
  meta[, priority := 0L]
  
  for (i in seq_len(nrow(meta))) {
    
    patient <- meta$patient_id[i]
    
    if (meta$type[i] == "01" &&
        patient %in% reference_patients) {
      
      reference <- ref_lookup[[patient]]
      
      if (meta$barcode[i] == reference) {
        meta$priority[i] <- 2L
      } else if (
        substr(meta$barcode[i], 1, 20) ==
        substr(reference, 1, 20)
      ) {
        meta$priority[i] <- 1L
      }
    }
  }
  
  # Select one sample per patient and tissue.
  # Remaining ties are resolved lexicographically
  # and documented in the audit file.
  
  setorder(meta, patient_id, tissue, -priority, barcode)
  
  duplicate_report <- meta[
    ,
    .(
      n_candidates = .N,
      candidate_barcodes = paste(barcode, collapse = " | "),
      chosen_barcode = barcode[1],
      selection_priority = priority[1]
    ),
    by = .(patient_id, tissue)
  ][n_candidates > 1]
  
  if (nrow(duplicate_report) > 0) {
    warning(
      nrow(duplicate_report),
      " patient/tissue groups have multiple samples. ",
      "Check duplicate audit files."
    )
  }
  
  unique_meta <- unique(
    meta,
    by = c("patient_id", "tissue")
  )
  
  list(
    samples = unique_meta,
    duplicates = duplicate_report
  )
}


# ------------------------------------------------------------
# 4. IMPORT EXPRESSION MATRICES
# ------------------------------------------------------------

cat("\nImporting RNA-seq...\n")

rna <- fread(
  file_rna,
  sep = ";",
  dec = ",",
  check.names = FALSE,
  showProgress = TRUE
)

cat("\nImporting mature miRNA-seq...\n")

mir <- fread(
  file_mir,
  sep = ";",
  dec = ",",
  check.names = FALSE,
  showProgress = TRUE
)

rna_meta <- make_sample_metadata(names(rna)[-1])
mir_meta <- make_sample_metadata(names(mir)[-1])

fwrite(
  rna_meta$duplicates,
  file.path(output_dir, "RNA_duplicate_audit.csv"),
  sep = ";", dec = ","
)

fwrite(
  mir_meta$duplicates,
  file.path(output_dir, "miRNA_duplicate_audit.csv"),
  sep = ";", dec = ","
)

fwrite(
  rna_meta$samples,
  file.path(output_dir, "RNA_selected_samples.csv"),
  sep = ";", dec = ","
)

fwrite(
  mir_meta$samples,
  file.path(output_dir, "miRNA_selected_samples.csv"),
  sep = ";", dec = ","
)


# ------------------------------------------------------------
# 5. EXTRACT SELECTED FEATURES
# ------------------------------------------------------------

extract_features <- function(data, meta,
                             wanted, modality) {
  
  ids <- as.character(data[[1]])
  
  if (modality == "Gene") {
    # Example original ID: NRCAM|ENSG000...
    feature_ids <- sub("\\|.*$", "", ids)
  } else {
    feature_ids <- ids
  }
  
  # Case-insensitive ID matching
  indexes <- match(
    tolower(wanted),
    tolower(feature_ids)
  )
  
  if (anyNA(indexes)) {
    stop(
      "Missing features: ",
      paste(wanted[is.na(indexes)], collapse = ", ")
    )
  }
  
  for (feature in wanted) {
    if (sum(tolower(feature_ids) == tolower(feature)) != 1) {
      stop("Ambiguous feature ID: ", feature)
    }
  }
  
  selected_cols <- meta$barcode
  
  x <- copy(data[
    indexes,
    c(names(data)[1], selected_cols),
    with = FALSE
  ])
  
  setnames(x, 1, "feature")
  x[, feature := wanted]
  
  long <- melt(
    x,
    id.vars = "feature",
    variable.name = "barcode",
    value.name = "expression",
    variable.factor = FALSE
  )
  
  long[, expression := as.numeric(expression)]
  
  long <- merge(
    long,
    meta[, .(barcode, patient_id, tissue, in_thesis)],
    by = "barcode",
    all.x = TRUE,
    sort = FALSE
  )
  
  long[, modality := modality]
  
  if (anyNA(long$expression)) {
    warning("Missing expression values in ", modality)
  }
  
  if (use_log2) {
    if (any(long$expression < 0, na.rm = TRUE)) {
      stop("Cannot apply log2(x+1) to negative expression.")
    }
    long[, expression := log2(expression + 1)]
  }
  
  long
}

gene_data <- extract_features(
  rna, rna_meta$samples, selected_genes, "Gene"
)

mirna_data <- extract_features(
  mir, mir_meta$samples, selected_mirnas, "miRNA"
)

# Remove original large matrices from memory
rm(rna, mir)
gc()


# ------------------------------------------------------------
# 6. DEFINE THE THREE ANALYSES
# ------------------------------------------------------------

make_scenarios <- function(data) {
  
  # A: truly paired tumor-normal patients
  tumor_patients <- unique(
    data[tissue == "Tumor", patient_id]
  )
  
  normal_patients <- unique(
    data[tissue == "Normal", patient_id]
  )
  
  paired_ids <- intersect(tumor_patients, normal_patients)
  
  paired <- copy(data[patient_id %in% paired_ids])
  paired[, analysis := "A_Paired"]
  
  # B: thesis tumors and ALL available normals
  thesis <- copy(data[
    (tissue == "Tumor" & in_thesis) |
      tissue == "Normal"
  ])
  thesis[, analysis := "B_Thesis"]
  
  # C: full available cohort
  full <- copy(data)
  full[, analysis := "C_Full"]
  
  rbindlist(
    list(paired, thesis, full),
    use.names = TRUE
  )
}

gene_scenarios <- make_scenarios(gene_data)
mirna_scenarios <- make_scenarios(mirna_data)

all_data <- rbindlist(
  list(gene_scenarios, mirna_scenarios)
)


# ------------------------------------------------------------
# 7. SAMPLE COUNTS
# ------------------------------------------------------------

sample_counts <- unique(
  all_data[
    ,
    .(modality, analysis, patient_id, tissue)
  ]
)[
  ,
  .(n_patients = .N),
  by = .(modality, analysis, tissue)
]

cat("\n--- SAMPLE COUNTS ---\n")
print(sample_counts)

fwrite(
  sample_counts,
  file.path(output_dir, "sample_counts.csv"),
  sep = ";", dec = ","
)


# ------------------------------------------------------------
# 8. STATISTICAL ANALYSIS
# ------------------------------------------------------------

analyze_feature <- function(d) {
  
  d <- d[is.finite(expression)]
  
  n_tumor <- sum(d$tissue == "Tumor")
  n_normal <- sum(d$tissue == "Normal")
  
  result <- data.table(
    modality = d$modality[1],
    analysis = d$analysis[1],
    feature = d$feature[1],
    n_tumor = n_tumor,
    n_normal = n_normal,
    median_tumor = median(
      d[tissue == "Tumor", expression]
    ),
    median_normal = median(
      d[tissue == "Normal", expression]
    ),
    p_value = NA_real_,
    effect = NA_real_
  )
  
  if (n_tumor < 2 || n_normal < 2) {
    return(result)
  }
  
  # No statistical comparison if expression is constant
  if (length(unique(d$expression)) < 2) {
    warning(
      "No expression variability for: ",
      d$feature[1],
      " in ",
      d$analysis[1]
    )
    return(result)
  }
  
  if (d$analysis[1] == "A_Paired") {
    
    paired_wide <- dcast(
      d,
      patient_id ~ tissue,
      value.var = "expression"
    )
    
    paired_wide <- paired_wide[
      is.finite(Tumor) & is.finite(Normal)
    ]
    
    result$effect <- median(
      paired_wide$Tumor - paired_wide$Normal
    )
    
    if (nrow(paired_wide) >= 2) {
      result$p_value <- tryCatch(
        wilcox.test(
          paired_wide$Tumor,
          paired_wide$Normal,
          paired = TRUE,
          exact = FALSE
        )$p.value,
        error = function(e) NA_real_
      )
    }
    
  } else {
    
    # Linear comparison with patient-clustered
    # robust standard errors (CR2).
    # Handles partial overlap of tumor and normal
    # patient IDs in the unpaired-style cohorts.
    
    d[, tissue := factor(
      tissue, levels = c("Normal", "Tumor")
    )]
    
    model <- lm(expression ~ tissue, data = d)
    
    test <- clubSandwich::coef_test(
      model,
      vcov = "CR2",
      cluster = d$patient_id,
      test = "Satterthwaite"
    )
    
    coefficient <- test[
      rownames(test) == "tissueTumor",
      ,
      drop = FALSE
    ]
    
    result$effect <- unname(
      coef(model)["tissueTumor"]
    )
    
    result$p_value <- coefficient$p_Satt[1]
  }
  
  result
}

groups <- split(
  all_data,
  by = c("modality", "analysis", "feature"),
  keep.by = TRUE
)

stats <- rbindlist(
  lapply(groups, analyze_feature),
  fill = TRUE
)

# Benjamini-Hochberg FDR adjustment
# across the selected features within each scenario
stats[, FDR := p.adjust(p_value, method = "BH"),
      by = analysis]

# Direction based on the estimated effect:
# A: median paired tumor-normal difference
# B/C: difference between group means
stats[, direction := fifelse(
  is.na(effect),
  "Not evaluable",
  fifelse(
    effect > 0,
    "Upregulated",
    fifelse(
      effect < 0,
      "Downregulated",
      "No estimated difference"
    )
  )
)]

stats[, significant := !is.na(FDR) & FDR < 0.05]

fwrite(
  stats,
  file.path(output_dir, "tumor_normal_results.csv"),
  sep = ";", dec = ","
)

print(stats)


# ------------------------------------------------------------
# 9. GENERATE BOX PLOTS
# ------------------------------------------------------------

plot_one_feature <- function(d, result) {
  
  d <- copy(d)
  
  d[, tissue := factor(
    tissue,
    levels = c("Normal", "Tumor")
  )]
  
  p_label <- if (is.na(result$p_value[1])) {
    "p = NA"
  } else {
    paste0("p = ", format.pval(
      result$p_value[1], digits = 3, eps = 1e-12
    ))
  }
  
  fdr_label <- if (is.na(result$FDR[1])) {
    "FDR = NA"
  } else {
    paste0("FDR = ", format.pval(
      result$FDR[1], digits = 3, eps = 1e-12
    ))
  }
  
  x_labels <- c(
    Normal = paste0("Normal\n(n=", result$n_normal[1], ")"),
    Tumor = paste0("Primary tumor\n(n=", result$n_tumor[1], ")")
  )
  
  y_label <- if (use_log2) {
    "log2(Expression + 1)"
  } else {
    "Expression"
  }
  
  ggplot(d, aes(x = tissue, y = expression, fill = tissue)) +
    geom_boxplot(
      width = 0.46,
      outlier.shape = 16,
      outlier.size = 1.1,
      alpha = 0.8
    ) +
    scale_fill_manual(
      values = c(
        Normal = "#5669e3",
        Tumor = "#f2370f"
      )
    ) +
    scale_x_discrete(labels = x_labels) +
    labs(
      title = result$feature[1],
      subtitle = paste(
        result$analysis[1],
        "|", p_label,
        "|", fdr_label
      ),
      x = NULL,
      y = y_label
    ) +
    theme_classic(base_size = 13) +
    theme(
      legend.position = "none",
      plot.title = element_text(
        face = "bold", hjust = 0.5
      ),
      plot.subtitle = element_text(
        hjust = 0.5, size = 10
      ),
      axis.text.x = element_text(
        face = "bold"
      )
    )
}

for (i in seq_len(nrow(stats))) {
  
  s <- stats[i]
  
  d <- all_data[
    modality == s$modality &
      analysis == s$analysis &
      feature == s$feature
  ]
  
  if (nrow(d) == 0) next
  
  # Skip features with no expression variability
  valid_values <- d$expression[is.finite(d$expression)]
  
  if (length(unique(valid_values)) < 2) {
    cat(
      "Skipping plot: ",
      s$feature,
      " (no expression variability)\n"
    )
    next
  }
  
  plot <- plot_one_feature(d, s)
  
  filename <- paste(
    s$analysis,
    s$modality,
    s$feature,
    sep = "_"
  )
  
  ggsave(
    file.path(plot_dir, paste0(filename, ".png")),
    plot = plot,
    width = 6,
    height = 5,
    dpi = 300
  )
}

cat("\nAnalysis completed.\n")