###################################################
#              FUNCTIONAL ENRICHMENT              #
#       ROBUST vs HIGH-CONFIDENCE GENES           #
###################################################

library(enrichR)
library(ggplot2)
library(forcats)
library(stringr)

#+------------------------------------------------+
#+                  DIRECTORIES                   +
#+------------------------------------------------+

dir_enrichr <- "GE_EnrichR"

dir_robust <- file.path(
  dir_enrichr,
  "Robust genes"
)

dir_high_confidence <- file.path(
  dir_enrichr,
  "High confidence genes"
)

# Create main directory and the two analysis folders
dir.create(
  dir_robust,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  dir_high_confidence,
  recursive = TRUE,
  showWarnings = FALSE
)

#+------------------------------------------------+
#+                 INPUT GENE LISTS               +
#+------------------------------------------------+

robust_df <- read.csv2(
  "GE_robust_candidate_genes.csv",
  stringsAsFactors = FALSE
)

high_confidence_df <- read.csv2(
  "GE_high_confidence_genes.csv",
  stringsAsFactors = FALSE
)

#Check that the expected gene-symbol column exists
if (!"gene_symbol" %in% colnames(robust_df)) {
  stop("gene_symbol column not found in robust candidate file.")
}

if (!"gene_symbol" %in% colnames(high_confidence_df)) {
  stop("gene_symbol column not found in high-confidence file.")
}

#Extract and clean gene symbols
robust_genes <- unique(robust_df$gene_symbol)

high_confidence_genes <- unique(
  high_confidence_df$gene_symbol
)


robust_genes <- robust_genes[
  !is.na(robust_genes) &
    robust_genes != ""
]

high_confidence_genes <- high_confidence_genes[
  !is.na(high_confidence_genes) &
    high_confidence_genes != ""
]

#+------------------------------------------------+
#+                  INPUT CHECKS                  +
#+------------------------------------------------+

cat(
  "Robust genes:",
  length(robust_genes),
  "\n"
)

cat(
  "High-confidence genes:",
  length(high_confidence_genes),
  "\n"
)

cat(
  "High-confidence genes contained in robust set:",
  all(high_confidence_genes %in% robust_genes),
  "\n"
)

write.table(
  robust_genes,
  file = file.path(
    dir_robust,
    "Robust_genes_gene_list.txt"
  ),
  quote = FALSE,
  row.names = FALSE,
  col.names = FALSE
)

write.table(
  high_confidence_genes,
  file = file.path(
    dir_high_confidence,
    "High_confidence_genes_gene_list.txt"
  ),
  quote = FALSE,
  row.names = FALSE,
  col.names = FALSE
)


#+------------------------------------------------+
#+                 ENRICHR DATABASES              +
#+------------------------------------------------+

available_dbs <- listEnrichrDbs()


#Show all databases relevant to this analysis
available_dbs[
  grep(
    "DisGeNET|KEGG|GO_Biological_Process|GO_Molecular_Function",
    available_dbs$libraryName
  ),
]


#Databases used for the enrichment analysis
dbs <- c(
  "DisGeNET" = "DisGeNET",
  "KEGG" = "KEGG_2026",
  "GO_Biological" = "GO_Biological_Process_2026",
  "GO_Molecular" = "GO_Molecular_Function_2026"
)


top_term <- 20


#Adjusted p-value thresholds
thresholds <- c(
  "DisGeNET" = 0.05,
  "KEGG" = 0.05,
  "GO_Biological" = 0.05,
  "GO_Molecular" = 0.05
)

#+------------------------------------------------+
#+              ENRICHMENT FUNCTION               +
#+------------------------------------------------+

run_enrichment <- function(
    gene_list,
    label,
    output_dir
) {
  
  cat("\n")
  cat("====================================\n")
  cat("Running enrichment:", label, "\n")
  cat("Input genes:", length(gene_list), "\n")
  cat("====================================\n\n")
  

  enrich_results <- enrichr(
    genes = gene_list,
    databases = unname(dbs)
  )
  
  
  enrichment_processed <- list()
  
  summary_list <- list()
  
  
  #Analyze one database at a time
  for (i in seq_along(dbs)) {
    
    db_label <- names(dbs)[i]
    db_id <- unname(dbs[i])
    
    cat(
      "\nProcessing:",
      db_label,
      "->",
      db_id,
      "\n"
    )
    
    
    annotation <- enrich_results[[db_id]]
    
    
    #No results returned
    if (
      is.null(annotation) ||
      nrow(annotation) == 0
    ) {
      
      cat("No enrichment results returned.\n")
      
      summary_list[[db_label]] <- data.frame(
        Database = db_label,
        EnrichR_library = db_id,
        Input_genes = length(gene_list),
        Total_terms = 0,
        Significant_terms = 0,
        Minimum_adjusted_p_value = NA
      )
      
      next
    }
    
    
    #Convert statistics to numeric explicitly
    annotation$P.value <- as.numeric(
      annotation$P.value
    )
    
    annotation$Adjusted.P.value <- as.numeric(
      annotation$Adjusted.P.value
    )
    
    
    #Sort by adjusted p-value
    annotation <- annotation[
      order(annotation$Adjusted.P.value),
    ]
    
    
    #Count how many input genes overlap each term
    annotation$Gene_count <- vapply(
      strsplit(
        annotation$Genes,
        ";",
        fixed = TRUE
      ),
      function(x) {
        sum(nzchar(x))
      },
      integer(1)
    )
    
    
    #EnrichR Overlap is generally: number of overlapping genes / number of genes annotated to the term
    if ("Overlap" %in% colnames(annotation)) {
      
      annotation$Gene_ratio <- sapply(
        annotation$Overlap,
        function(x) {
          
          values <- strsplit(
            x,
            "/",
            fixed = TRUE
          )[[1]]
          
          if (length(values) != 2) {
            return(NA_real_)
          }
          
          numerator <- as.numeric(values[1])
          denominator <- as.numeric(values[2])
          
          numerator / denominator
        }
      )
      
    } else {
      
      annotation$Gene_ratio <- NA_real_
      
    }
    
    
    #Adjusted p-value threshold
    thr <- thresholds[db_label]
    
    
    #Significant enrichment terms
    annotation_sig <- annotation[
      !is.na(annotation$Adjusted.P.value) &
        annotation$Adjusted.P.value < thr,
    ]
    
    
    enrichment_processed[[db_label]] <-
      annotation_sig
    
    
    #Columns to retain in exported tables
    columns_to_save <- c(
      "Term",
      "Overlap",
      "P.value",
      "Adjusted.P.value",
      "Gene_count",
      "Gene_ratio",
      "Genes"
    )
    
    columns_to_save <- intersect(
      columns_to_save,
      colnames(annotation)
    )
    
    
    #Summary information
    summary_list[[db_label]] <- data.frame(
      Database = db_label,
      EnrichR_library = db_id,
      Input_genes = length(gene_list),
      Total_terms = nrow(annotation),
      Significant_terms = nrow(annotation_sig),
      Minimum_adjusted_p_value =
        min(
          annotation$Adjusted.P.value,
          na.rm = TRUE
        )
    )
    
    
    cat(
      "Total terms:",
      nrow(annotation),
      "\n"
    )
    
    cat(
      "Significant terms (FDR <",
      thr,
      "):",
      nrow(annotation_sig),
      "\n"
    )
    
    
    #If there are no significant terms, do not create a misleading plot
    if (nrow(annotation_sig) == 0) {
      
      cat(
        "No significant terms: plot skipped.\n"
      )
      
      next
    }
    
    
    #--------------------------------------------#
    # SAVE SIGNIFICANT RESULTS
    #--------------------------------------------#
    
    write.csv2(
      annotation_sig[, columns_to_save],
      file = file.path(
        output_dir,
        paste0(
          db_label,
          "_significant_results_adj_pval_",
          thr,
          ".csv"
        )
      ),
      row.names = FALSE,
      quote = FALSE
    )
    
    #Select only the top significant terms
    if (nrow(annotation_sig) >= top_term) {
      
      annotation_top <-
        annotation_sig[1:top_term, ]
      
    } else {
      
      annotation_top <- annotation_sig
      
    }
  
    
    #--------------------------------------------#
    # DOTPLOT
    #--------------------------------------------#
    
    dotplot_enrich <- ggplot(
      annotation_top,
      aes(
        x = Gene_count,
        y = fct_reorder(
          Term,
          Gene_count
        )
      )
    ) +
      
      geom_point(
        aes(
          size = Gene_ratio,
          color = Adjusted.P.value
        )
      ) +
      
      scale_color_gradient(
        low = "red",
        high = "blue"
      ) +
      
      scale_y_discrete(
        labels = function(x) {
          str_wrap(
            x,
            width = 45
          )
        }
      ) +
      
      labs(
        title = paste(
          "Enrichment dotplot -",
          label,
          "-",
          db_label
        ),
        subtitle = paste(
          "Adjusted p-value <",
          thr
        ),
        x = "Gene count",
        y = NULL,
        color = "Adjusted p-value",
        size = "Gene ratio"
      ) +
      
      theme_bw(
        base_size = 11
      )
    
    ggsave(
      filename = file.path(
        output_dir,
        paste0(
          db_label,
          "_dotplot.png"
        )
      ),
      plot = dotplot_enrich,
      width = 8,
      height = 7,
      dpi = 300
    )
  }
  
  
  #----------------------------------------------#
  # SAVE SUMMARY
  #----------------------------------------------#
  
  summary_df <- do.call(
    rbind,
    summary_list
  )
  
  write.csv2(
    summary_df,
    file = file.path(
      output_dir,
      "enrichment_summary.csv"
    ),
    row.names = FALSE,
    quote = FALSE
  )
  
  
  return(
    enrichment_processed
  )
}

#+------------------------------------------------+
#+               ROBUST GENES                    +
#+------------------------------------------------+

enrichment_robust <- run_enrichment(
  gene_list = robust_genes,
  label = "Robust genes",
  output_dir = dir_robust
)

#+------------------------------------------------+
#+          HIGH-CONFIDENCE GENES                +
#+------------------------------------------------+

enrichment_high_confidence <- run_enrichment(
  gene_list = high_confidence_genes,
  label = "High confidence genes",
  output_dir = dir_high_confidence
)

#+------------------------------------------------+
#+                 OUTPUT CHECK                   +
#+------------------------------------------------+

cat("\nROBUST GENES FILES\n")
print(
  list.files(
    dir_robust
  )
)

cat("\nHIGH-CONFIDENCE GENES FILES\n")
print(
  list.files(
    dir_high_confidence
  )
)