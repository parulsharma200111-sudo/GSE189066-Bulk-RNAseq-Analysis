
# ============================================================
# Differential Expression Analysis using DESeq2
# Dataset: GSE189066
# Comparison: NASH vs Normal
# Organism: Mus musculus
# Reference genome: GRCm39
# Annotation: Ensembl release 116
# ============================================================

# 1. Load required package
suppressPackageStartupMessages({
    library(DESeq2)
})

cat("DESeq2 version:", as.character(packageVersion("DESeq2")), "\n")

# 2. Define input and output paths
count_file <- "results/counts/gene_count_matrix.tsv"
metadata_file <- "results/counts/sample_metadata.tsv"

output_dir <- "results/DESeq2"
table_dir <- file.path(output_dir, "tables")

# Automatically create output directories
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

# 3. Check input files
if (!file.exists(count_file)) {
    stop("Count matrix not found: ", count_file)
}

if (!file.exists(metadata_file)) {
    stop("Metadata file not found: ", metadata_file)
}

# 4. Read count matrix and metadata
count_data <- read.delim(
    count_file,
    row.names = 1,
    check.names = FALSE,
    stringsAsFactors = FALSE
)

metadata_raw <- read.delim(
    metadata_file,
    check.names = FALSE,
    stringsAsFactors = FALSE
)

cat("\nInput data loaded successfully.\n")
cat("Genes:", nrow(count_data), "\n")
cat("Samples:", ncol(count_data), "\n")

# 5. Validate gene identifiers
if (any(is.na(rownames(count_data))) ||
    any(rownames(count_data) == "")) {
    stop("Missing or empty gene identifiers detected.")
}

if (anyDuplicated(rownames(count_data))) {
    stop("Duplicate gene identifiers detected.")
}

# 6. Validate count matrix
if (!all(vapply(count_data, is.numeric, logical(1)))) {
    stop("Count matrix contains non-numeric columns.")
}

count_matrix <- as.matrix(count_data)

if (anyNA(count_matrix) || any(!is.finite(count_matrix))) {
    stop("Missing or non-finite count values detected.")
}

if (any(count_matrix < 0)) {
    stop("Negative count values detected.")
}

if (any(count_matrix != floor(count_matrix))) {
    stop("Non-integer counts detected.")
}

if (any(count_matrix > .Machine$integer.max)) {
    stop("Count values exceed the R integer limit.")
}

storage.mode(count_matrix) <- "integer"

# 7. Validate metadata structure
required_columns <- c("sample_id", "condition")

if (!all(required_columns %in% colnames(metadata_raw))) {
    stop("Metadata must contain sample_id and condition columns.")
}

if (anyDuplicated(metadata_raw$sample_id)) {
    stop("Duplicate sample IDs detected in metadata.")
}

if (any(is.na(metadata_raw$sample_id)) ||
    any(metadata_raw$sample_id == "")) {
    stop("Missing sample IDs detected.")
}

if (!setequal(colnames(count_matrix), metadata_raw$sample_id)) {
    stop("Sample IDs in count matrix and metadata do not match.")
}

# 8. Arrange metadata in the same order as count matrix
metadata_raw <- metadata_raw[
    match(colnames(count_matrix), metadata_raw$sample_id),
]

if (!all(colnames(count_matrix) == metadata_raw$sample_id)) {
    stop("Sample ordering validation failed.")
}

# 9. Define experimental conditions
if (!all(metadata_raw$condition %in% c("Normal", "NASH"))) {
    stop("Unexpected condition detected in metadata.")
}

metadata <- data.frame(
    condition = factor(
        metadata_raw$condition,
        levels = c("Normal", "NASH")
    ),
    row.names = metadata_raw$sample_id
)

if (any(table(metadata$condition) < 2)) {
    stop("At least two biological replicates per condition are required.")
}

cat("\nSample allocation:\n")
print(table(metadata$condition))

# 10. Filter low-expression genes
# Retain genes with >=10 counts in at least 3 samples

keep <- rowSums(count_matrix >= 10) >= 3

filtered_counts <- count_matrix[keep, , drop = FALSE]

cat("\nGene filtering summary:\n")
cat("Genes before filtering:", nrow(count_matrix), "\n")
cat("Genes retained:", nrow(filtered_counts), "\n")
cat("Genes removed:", sum(!keep), "\n")

if (nrow(filtered_counts) == 0) {
    stop("No genes remain after expression filtering.")
}

# 11. Create DESeq2 dataset
dds <- DESeqDataSetFromMatrix(
    countData = filtered_counts,
    colData = metadata,
    design = ~ condition
)

# Set Normal as the reference condition
dds$condition <- relevel(dds$condition, ref = "Normal")

# 12. Run DESeq2
cat("\nStarting DESeq2 analysis...\n")

dds <- DESeq(dds)

cat("\nDESeq2 analysis completed.\n")

# 13. Extract NASH versus Normal results
res <- results(
    dds,
    contrast = c("condition", "NASH", "Normal"),
    alpha = 0.05
)

# 14. Convert results to data frame
res_df <- as.data.frame(res)

res_df$gene_id <- rownames(res_df)

res_df <- res_df[
    ,
    c("gene_id", setdiff(colnames(res_df), "gene_id"))
]

# Sort by adjusted p-value
res_df <- res_df[
    order(res_df$padj, na.last = TRUE),
]

# 15. Save all differential expression results
write.csv(
    res_df,
    file = file.path(table_dir, "NASH_vs_Normal_all_DEGs.csv"),
    row.names = FALSE
)

# 16. Save normalised counts
normalized_counts <- counts(dds, normalized = TRUE)

normalized_df <- as.data.frame(normalized_counts)
normalized_df$gene_id <- rownames(normalized_df)

normalized_df <- normalized_df[
    ,
    c("gene_id", setdiff(colnames(normalized_df), "gene_id"))
]

write.csv(
    normalized_df,
    file = file.path(table_dir, "normalized_counts.csv"),
    row.names = FALSE
)

# 17. Save size factors
size_factor_df <- data.frame(
    sample_id = names(sizeFactors(dds)),
    size_factor = as.numeric(sizeFactors(dds))
)

write.csv(
    size_factor_df,
    file = file.path(table_dir, "size_factors.csv"),
    row.names = FALSE
)

# 18. Identify significant DEGs
significant <- res_df[
    !is.na(res_df$padj) & res_df$padj < 0.05,
    ,
    drop = FALSE
]

write.csv(
    significant,
    file = file.path(table_dir, "significant_DEGs.csv"),
    row.names = FALSE
)

# 19. Summarise differential expression
upregulated <- sum(significant$log2FoldChange > 0, na.rm = TRUE)
downregulated <- sum(significant$log2FoldChange < 0, na.rm = TRUE)

cat("\n====================================\n")
cat("DIFFERENTIAL EXPRESSION SUMMARY\n")
cat("====================================\n")

cat("Total genes before filtering:", nrow(count_matrix), "\n")
cat("Genes retained after filtering:", nrow(filtered_counts), "\n")
cat("Genes with available adjusted p-values:",
    sum(!is.na(res$padj)), "\n")

cat("Significant DEGs (adjusted p-value < 0.05):",
    nrow(significant), "\n")

cat("Upregulated in NASH:", upregulated, "\n")
cat("Downregulated in NASH:", downregulated, "\n")

# 20. Save complete DESeq2 object
saveRDS(
    dds,
    file = file.path(output_dir, "dds_object.rds")
)

# 21. Save software and analysis information
writeLines(
    capture.output(sessionInfo()),
    con = file.path(output_dir, "sessionInfo.txt")
)

cat("\nAll output files saved successfully.\n")
cat("Output directory:", output_dir, "\n")
