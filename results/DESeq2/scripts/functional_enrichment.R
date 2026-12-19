
# ============================================================
# GSE189066 | FUNCTIONAL ENRICHMENT ANALYSIS
# Organism: Mus musculus
# Comparison: NASH vs Normal
# Methods: GO enrichment and KEGG pathway enrichment
# ============================================================

options(stringsAsFactors = FALSE)

# -------------------- 1. CONFIGURATION -----------------------

PROJECT_DIR <- normalizePath(
  "~/RNAseq_GSE189066",
  mustWork = TRUE
)

setwd(PROJECT_DIR)

DEG_FILE <- "results/DESeq2/tables/NASH_vs_Normal_significant_DEGs_master.csv"

ALL_FILE <- "results/DESeq2/tables/NASH_vs_Normal_all_DEGs.csv"

OUT_DIR <- "results/enrichment"

DIRS <- c(
  "tables",
  "plots",
  "reports",
  "GO",
  "KEGG"
)

for (d in DIRS) {
  dir.create(
    file.path(OUT_DIR, d),
    recursive = TRUE,
    showWarnings = FALSE
  )
}

# -------------------- 2. PACKAGES ----------------------------

required_packages <- c(
  "clusterProfiler",
  "org.Mm.eg.db",
  "enrichplot",
  "AnnotationDbi",
  "ggplot2"
)

missing_packages <- required_packages[
  !vapply(
    required_packages,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]

if (length(missing_packages) > 0) {
  stop(
    "Missing packages: ",
    paste(missing_packages, collapse = ", ")
  )
}

library(clusterProfiler)
library(org.Mm.eg.db)
library(enrichplot)
library(AnnotationDbi)
library(ggplot2)

# -------------------- 3. LOAD DATA ---------------------------

message("Loading DEG tables...")

deg <- read.csv(DEG_FILE)
all_deg <- read.csv(ALL_FILE)

required_deg_columns <- c(
  "gene_id",
  "padj",
  "status",
  "gene_name"
)

if (!all(required_deg_columns %in% colnames(deg))) {
  stop("Required columns missing from significant DEG table.")
}

if (!all(c("gene_id", "pvalue") %in% colnames(all_deg))) {
  stop("Required columns missing from complete DEG table.")
}

# -------------------- 4. VALIDATE DATA -----------------------

deg <- deg[
  !is.na(deg$gene_id) &
  !is.na(deg$padj) &
  deg$padj < 0.05,
]

if (anyDuplicated(deg$gene_id)) {
  stop("Duplicate gene IDs detected in significant DEGs.")
}

universe <- unique(
  all_deg$gene_id[
    !is.na(all_deg$gene_id) &
    !is.na(all_deg$pvalue) &
    is.finite(all_deg$pvalue)
  ]
)

if (length(universe) == 0) {
  stop("No valid background genes found.")
}

up_genes <- unique(
  deg$gene_id[deg$status == "Upregulated"]
)

down_genes <- unique(
  deg$gene_id[deg$status == "Downregulated"]
)

message("Significant DEGs: ", nrow(deg))
message("Upregulated: ", length(up_genes))
message("Downregulated: ", length(down_genes))
message("Background genes: ", length(universe))

# -------------------- 5. GENE MAPPING ------------------------

# GO: Ensembl identifiers are used directly.
# KEGG: Convert Ensembl IDs to Entrez IDs.

map_genes <- function(ids) {

  ids <- unique(ids)

  mapping <- bitr(
    ids,
    fromType = "ENSEMBL",
    toType = "ENTREZID",
    OrgDb = org.Mm.eg.db
  )

  mapping <- mapping[
    !is.na(mapping$ENTREZID),
  ]

  mapping <- mapping[
    !duplicated(mapping$ENSEMBL),
  ]

  mapping
}

universe_map <- map_genes(universe)
up_map <- map_genes(up_genes)
down_map <- map_genes(down_genes)

write.csv(
  universe_map,
  file.path(OUT_DIR, "tables", "background_gene_mapping.csv"),
  row.names = FALSE
)

write.csv(
  up_map,
  file.path(OUT_DIR, "tables", "upregulated_gene_mapping.csv"),
  row.names = FALSE
)

write.csv(
  down_map,
  file.path(OUT_DIR, "tables", "downregulated_gene_mapping.csv"),
  row.names = FALSE
)

# -------------------- 6. ENRICHMENT FUNCTIONS ----------------

run_go <- function(genes, label) {

  if (length(genes) < 5) {
    message("Skipping GO for ", label, ": insufficient genes.")
    return(NULL)
  }

  result <- enrichGO(
    gene = genes,
    universe = universe,
    OrgDb = org.Mm.eg.db,
    keyType = "ENSEMBL",
    ont = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    qvalueCutoff = 0.05,
    readable = TRUE
  )

  result_df <- as.data.frame(result)

  write.csv(
    result_df,
    file.path(
      OUT_DIR,
      "GO",
      paste0("GO_", label, ".csv")
    ),
    row.names = FALSE
  )

  result
}

run_kegg <- function(mapping, label) {

  if (nrow(mapping) < 5) {
    message("Skipping KEGG for ", label, ": insufficient mapped genes.")
    return(NULL)
  }

  result <- enrichKEGG(
    gene = unique(mapping$ENTREZID),
    universe = unique(universe_map$ENTREZID),
    organism = "mmu",
    keyType = "ncbi-geneid",
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    qvalueCutoff = 0.05
  )

  result_df <- as.data.frame(result)

  write.csv(
    result_df,
    file.path(
      OUT_DIR,
      "KEGG",
      paste0("KEGG_", label, ".csv")
    ),
    row.names = FALSE
  )

  result
}

# -------------------- 7. RUN GO ANALYSIS ---------------------

message("Running GO enrichment...")

go_all <- run_go(deg$gene_id, "All_DEGs")
go_up <- run_go(up_genes, "Upregulated")
go_down <- run_go(down_genes, "Downregulated")

# -------------------- 8. RUN KEGG ANALYSIS -------------------

message("Running KEGG enrichment...")

kegg_all <- run_kegg(
  map_genes(deg$gene_id),
  "All_DEGs"
)

kegg_up <- run_kegg(up_map, "Upregulated")

kegg_down <- run_kegg(down_map, "Downregulated")

# -------------------- 9. PUBLICATION PLOTS -------------------

theme_publication <- theme_classic(
  base_size = 13,
  base_family = "sans"
) +
  theme(
    plot.title = element_text(
      size = 17,
      face = "bold",
      hjust = 0.5
    ),
    plot.subtitle = element_text(
      size = 11,
      hjust = 0.5
    ),
    axis.title = element_text(
      size = 13,
      face = "bold"
    ),
    axis.text = element_text(
      size = 11,
      colour = "#303030"
    ),
    legend.title = element_text(
      size = 11,
      face = "bold"
    ),
    legend.text = element_text(size = 10),
    plot.margin = margin(15, 20, 15, 15)
  )

save_enrichment_plot <- function(
  result,
  label,
  type
) {

  if (is.null(result)) return(invisible(NULL))

  df <- as.data.frame(result)

  if (nrow(df) == 0) {
    message("No significant terms for ", label)
    return(invisible(NULL))
  }

  show_n <- min(15, nrow(df))

  p <- dotplot(
    result,
    showCategory = show_n,
    font.size = 11,
    label_format = 45
  ) +
    labs(
      title = paste(type, "Enrichment"),
      subtitle = paste("GSE189066 |", label),
      x = "Gene Ratio",
      y = NULL,
      colour = "Adjusted P-value",
      size = "Gene Count"
    ) +
    scale_colour_gradient(
      low = "#B2182B",
      high = "#2166AC",
      name = "Adjusted P-value"
    ) +
    theme_publication

  filename <- paste0(
    type, "_", label, "_dotplot"
  )

  ggsave(
    file.path(
      OUT_DIR,
      "plots",
      paste0(filename, ".pdf")
    ),
    p,
    width = 11,
    height = 8,
    device = cairo_pdf
  )

  ggsave(
    file.path(
      OUT_DIR,
      "plots",
      paste0(filename, ".png")
    ),
    p,
    width = 11,
    height = 8,
    dpi = 600,
    bg = "white"
  )

  invisible(p)
}

# -------------------- 10. EXPORT ALL PLOTS -------------------

go_results <- list(
  All_DEGs = go_all,
  Upregulated = go_up,
  Downregulated = go_down
)

kegg_results <- list(
  All_DEGs = kegg_all,
  Upregulated = kegg_up,
  Downregulated = kegg_down
)

for (nm in names(go_results)) {

  save_enrichment_plot(
    go_results[[nm]],
    nm,
    "GO"
  )
}

for (nm in names(kegg_results)) {

  save_enrichment_plot(
    kegg_results[[nm]],
    nm,
    "KEGG"
  )
}

# -------------------- 11. MAPPING REPORT ---------------------

mapping_report <- data.frame(
  Category = c(
    "Background genes",
    "Background mapped to Entrez",
    "Significant DEGs",
    "Significant DEGs mapped to Entrez",
    "Upregulated genes",
    "Upregulated mapped to Entrez",
    "Downregulated genes",
    "Downregulated mapped to Entrez"
  ),

  Count = c(
    length(universe),
    nrow(universe_map),
    nrow(deg),
    nrow(map_genes(deg$gene_id)),
    length(up_genes),
    nrow(up_map),
    length(down_genes),
    nrow(down_map)
  )
)

write.csv(
  mapping_report,
  file.path(
    OUT_DIR,
    "reports",
    "gene_mapping_summary.csv"
  ),
  row.names = FALSE
)

# -------------------- 12. ANALYSIS SUMMARY -------------------

capture.output(
  {
    cat("GSE189066 FUNCTIONAL ENRICHMENT REPORT\n")
    cat("=====================================\n\n")

    cat("Organism: Mus musculus\n")
    cat("Comparison: NASH vs Normal\n")
    cat("Significance threshold: FDR < 0.05\n\n")

    cat("Background genes:", length(universe), "\n")
    cat("Significant DEGs:", nrow(deg), "\n")
    cat("Upregulated:", length(up_genes), "\n")
    cat("Downregulated:", length(down_genes), "\n\n")

    cat("GO significant terms:\n")

    for (nm in names(go_results)) {
      obj <- go_results[[nm]]
      cat(
        nm, ":",
        if (is.null(obj)) 0 else nrow(as.data.frame(obj)),
        "\n"
      )
    }

    cat("\nKEGG significant pathways:\n")

    for (nm in names(kegg_results)) {
      obj <- kegg_results[[nm]]
      cat(
        nm, ":",
        if (is.null(obj)) 0 else nrow(as.data.frame(obj)),
        "\n"
      )
    }

    cat("\nSession information:\n")
    print(sessionInfo())

  },
  file = file.path(
    OUT_DIR,
    "reports",
    "enrichment_analysis_summary.txt"
  )
)

# -------------------- 13. OUTPUT VALIDATION ------------------

plot_files <- list.files(
  file.path(OUT_DIR, "plots"),
  pattern = "\\.(pdf|png)$",
  full.names = TRUE
)

table_files <- list.files(
  OUT_DIR,
  pattern = "\\.csv$",
  recursive = TRUE,
  full.names = TRUE
)

if (length(plot_files) == 0) {
  warning("No enrichment plots generated.")
}

if (length(table_files) == 0) {
  stop("No enrichment tables generated.")
}

if (any(file.info(c(plot_files, table_files))$size == 0)) {
  stop("One or more output files are empty.")
}

cat("\n============================================\n")
cat("FUNCTIONAL ENRICHMENT ANALYSIS COMPLETED\n")
cat("============================================\n")
cat("Background genes:", length(universe), "\n")
cat("Significant DEGs:", nrow(deg), "\n")
cat("Plots generated:", length(plot_files), "\n")
cat("Tables generated:", length(table_files), "\n")
cat("Output directory:", OUT_DIR, "\n")
cat("============================================\n")
