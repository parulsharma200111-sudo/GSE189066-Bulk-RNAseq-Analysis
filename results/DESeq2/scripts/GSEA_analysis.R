
# ============================================================
# GSEA ANALYSIS: GSE189066
# Comparison: NASH vs Normal
# Organism: Mus musculus
# ============================================================

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Mm.eg.db)
  library(AnnotationDbi)
  library(enrichplot)
  library(ggplot2)
})

# -------------------- 1. INPUT -------------------------------

input_file <- "results/DESeq2/tables/NASH_vs_Normal_all_DEGs.csv"

OUT_DIR <- "results/GSEA"

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUT_DIR, "tables"), showWarnings = FALSE)
dir.create(file.path(OUT_DIR, "plots"), showWarnings = FALSE)

deg <- read.csv(input_file, stringsAsFactors = FALSE)

required_columns <- c("gene_id", "stat")

if (!all(required_columns %in% colnames(deg))) {
  stop("Input file is missing gene_id or stat columns.")
}

# -------------------- 2. RANK GENES --------------------------

deg <- deg[
  !is.na(deg$gene_id) &
  !is.na(deg$stat) &
  is.finite(deg$stat),
]

deg <- deg[!duplicated(deg$gene_id), ]

gene_list <- deg$stat
names(gene_list) <- sub("\\..*$", "", deg$gene_id)

# Sort from highest to lowest signed Wald statistic.
gene_list <- sort(gene_list, decreasing = TRUE)

if (anyDuplicated(names(gene_list))) {
  stop("Duplicate Ensembl IDs remain in the ranked list.")
}

write.csv(
  data.frame(
    gene_id = names(gene_list),
    stat = as.numeric(gene_list)
  ),
  file.path(OUT_DIR, "tables", "ranked_gene_list.csv"),
  row.names = FALSE
)

message("Genes ranked: ", length(gene_list))

# -------------------- 3. GO BIOLOGICAL PROCESS GSEA ----------

gsea_go <- gseGO(
  geneList = gene_list,
  OrgDb = org.Mm.eg.db,
  keyType = "ENSEMBL",
  ont = "BP",
  minGSSize = 10,
  maxGSSize = 500,
  pvalueCutoff = 0.05,
  pAdjustMethod = "BH",
  verbose = FALSE
)

go_df <- as.data.frame(gsea_go)

write.csv(
  go_df,
  file.path(OUT_DIR, "tables", "GSEA_GO_BP.csv"),
  row.names = FALSE
)

# -------------------- 4. MAP GENES FOR KEGG ------------------

mapping <- bitr(
  names(gene_list),
  fromType = "ENSEMBL",
  toType = "ENTREZID",
  OrgDb = org.Mm.eg.db
)

mapping <- mapping[!is.na(mapping$ENTREZID), ]

mapping$stat <- gene_list[mapping$ENSEMBL]

# If multiple Ensembl IDs map to one Entrez ID,
# retain the entry with the largest absolute Wald statistic.
mapping <- mapping[
  order(abs(mapping$stat), decreasing = TRUE),
]

mapping <- mapping[!duplicated(mapping$ENTREZID), ]

kegg_gene_list <- mapping$stat
names(kegg_gene_list) <- mapping$ENTREZID
kegg_gene_list <- sort(kegg_gene_list, decreasing = TRUE)

if (anyDuplicated(names(kegg_gene_list))) {
  stop("Duplicate Entrez IDs remain in KEGG ranked list.")
}

write.csv(
  data.frame(
    ENTREZID = names(kegg_gene_list),
    stat = as.numeric(kegg_gene_list)
  ),
  file.path(OUT_DIR, "tables", "ranked_KEGG_gene_list.csv"),
  row.names = FALSE
)

# -------------------- 5. KEGG GSEA ---------------------------

gsea_kegg <- gseKEGG(
  geneList = kegg_gene_list,
  organism = "mmu",
  keyType = "ncbi-geneid",
  minGSSize = 10,
  maxGSSize = 500,
  pvalueCutoff = 0.05,
  pAdjustMethod = "BH",
  verbose = FALSE
)

kegg_df <- as.data.frame(gsea_kegg)

write.csv(
  kegg_df,
  file.path(OUT_DIR, "tables", "GSEA_KEGG.csv"),
  row.names = FALSE
)

# -------------------- 6. SAVE PLOTS --------------------------

if (nrow(go_df) > 0) {
  p_go <- dotplot(
    gsea_go,
    showCategory = 20,
    title = "GSEA: GO Biological Process"
  )

  ggsave(
    file.path(OUT_DIR, "plots", "GSEA_GO_BP_dotplot.pdf"),
    p_go, width = 10, height = 8
  )

  ggsave(
    file.path(OUT_DIR, "plots", "GSEA_GO_BP_dotplot.png"),
    p_go, width = 10, height = 8, dpi = 600
  )
}

if (nrow(kegg_df) > 0) {
  p_kegg <- dotplot(
    gsea_kegg,
    showCategory = 20,
    title = "GSEA: KEGG Pathways"
  )

  ggsave(
    file.path(OUT_DIR, "plots", "GSEA_KEGG_dotplot.pdf"),
    p_kegg, width = 10, height = 8
  )

  ggsave(
    file.path(OUT_DIR, "plots", "GSEA_KEGG_dotplot.png"),
    p_kegg, width = 10, height = 8, dpi = 600
  )
}

# -------------------- 7. SUMMARY -----------------------------

cat("\n========================================\n")
cat("GSEA ANALYSIS COMPLETED\n")
cat("========================================\n")
cat("Ranked genes:", length(gene_list), "\n")
cat("KEGG mapped genes:", length(kegg_gene_list), "\n")
cat("Significant GO BP terms:", nrow(go_df), "\n")
cat("Significant KEGG pathways:", nrow(kegg_df), "\n")
cat("Output directory:", OUT_DIR, "\n")
cat("========================================\n")
