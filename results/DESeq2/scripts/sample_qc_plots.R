
# ============================================================
# Improved sample-level QC plots
# Dataset: GSE189066
# Comparison: NASH vs Normal
# ============================================================

suppressPackageStartupMessages({
    library(DESeq2)
    library(ggplot2)
    library(pheatmap)
    library(ggrepel)
})

# 1. Paths
output_dir <- "results/DESeq2/plots"
dds_file <- "results/DESeq2/dds_object.rds"

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(dds_file)) {
    stop("DESeq2 object not found.")
}

# 2. Load fitted DESeq2 object
dds <- readRDS(dds_file)

# Verify experimental design
if (!"condition" %in% colnames(colData(dds))) {
    stop("Condition column missing from DESeq2 object.")
}

cat("Samples:\n")
print(colData(dds))

# 3. VST transformation
vsd <- vst(dds, blind = FALSE)

# Consistent annotation colours
condition_colours <- list(
    condition = c(
        Normal = "#2878B5",
        NASH = "#D64F4F"
    )
)

annotation_col <- as.data.frame(
    colData(vsd)[, "condition", drop = FALSE]
)

rownames(annotation_col) <- colnames(vsd)

# ============================================================
# 4. PCA PLOT
# ============================================================

pca_data <- plotPCA(
    vsd,
    intgroup = "condition",
    ntop = 500,
    returnData = TRUE
)

percent_variance <- round(
    100 * attr(pca_data, "percentVar"),
    1
)

pca_plot <- ggplot(
    pca_data,
    aes(
        x = PC1,
        y = PC2,
        color = condition,
        label = name
    )
) +
    geom_point(size = 5, alpha = 0.9) +
    geom_text_repel(
        size = 4,
        fontface = "bold",
        box.padding = 0.6,
        point.padding = 0.5,
        max.overlaps = Inf,
        min.segment.length = 0
    ) +
    scale_color_manual(
        values = condition_colours$condition
    ) +
    scale_x_continuous(
        expand = expansion(mult = 0.18)
    ) +
    scale_y_continuous(
        expand = expansion(mult = 0.20)
    ) +
    labs(
        title = "Principal Component Analysis",
        subtitle = "RNA-seq samples: Normal versus NASH",
        x = paste0("PC1 (", percent_variance[1], "% variance)"),
        y = paste0("PC2 (", percent_variance[2], "% variance)"),
        color = "Condition"
    ) +
    theme_classic(base_size = 14) +
    theme(
        plot.title = element_text(
            face = "bold",
            size = 17
        ),
        plot.subtitle = element_text(size = 12),
        axis.title = element_text(face = "bold"),
        legend.title = element_text(face = "bold"),
        legend.position = "right",
        plot.margin = margin(15, 30, 15, 30)
    )

ggsave(
    file.path(output_dir, "PCA_plot.png"),
    pca_plot,
    width = 9,
    height = 7,
    dpi = 300,
    bg = "white"
)

ggsave(
    file.path(output_dir, "PCA_plot.pdf"),
    pca_plot,
    width = 9,
    height = 7
)

# Save PCA coordinates for inspection
write.csv(
    pca_data,
    file.path(output_dir, "PCA_coordinates.csv"),
    row.names = FALSE
)

# ============================================================
# 5. SAMPLE DISTANCE HEATMAP
# ============================================================

sample_dist <- dist(t(assay(vsd)))
sample_dist_matrix <- as.matrix(sample_dist)

rownames(sample_dist_matrix) <- colnames(vsd)
colnames(sample_dist_matrix) <- colnames(vsd)

distance_colours <- colorRampPalette(
    c("#2166AC", "#F7F7F7", "#B2182B")
)(100)

png(
    file.path(output_dir, "sample_distance_heatmap.png"),
    width = 2400,
    height = 2100,
    res = 300
)

pheatmap(
    sample_dist_matrix,
    color = distance_colours,
    clustering_distance_rows = sample_dist,
    clustering_distance_cols = sample_dist,
    clustering_method = "complete",
    annotation_col = annotation_col,
    annotation_row = annotation_col,
    annotation_colors = condition_colours,
    display_numbers = TRUE,
    number_format = "%.1f",
    fontsize = 12,
    fontsize_number = 10,
    fontsize_row = 11,
    fontsize_col = 11,
    border_color = NA,
    main = "Sample-to-sample Euclidean distance",
    angle_col = 45
)

dev.off()


# ============================================================
# 6. SAMPLE CORRELATION HEATMAP
# ============================================================

sample_cor <- cor(
    assay(vsd),
    method = "pearson"
)

# Colour scale focused on the observed correlation range
correlation_colours <- colorRampPalette(
    c("#2166AC", "#F7F7F7", "#B2182B")
)(100)

correlation_breaks <- seq(
    0.94, 1.00,
    length.out = 101
)

png(
    file.path(output_dir, "sample_correlation_heatmap.png"),
    width = 2400,
    height = 2100,
    res = 300
)

pheatmap(
    sample_cor,
    color = correlation_colours,
    breaks = correlation_breaks,

    clustering_method = "complete",

    annotation_col = annotation_col,
    annotation_row = annotation_col,
    annotation_colors = condition_colours,

    annotation_names_col = FALSE,
    annotation_names_row = FALSE,

    display_numbers = TRUE,
    number_format = "%.3f",

    fontsize = 13,
    fontsize_number = 11,
    fontsize_row = 12,
    fontsize_col = 12,

    border_color = "white",

    legend_breaks = c(0.94, 0.96, 0.98, 1.00),
    legend_labels = c("0.94", "0.96", "0.98", "1.00"),

    main = "Sample-to-sample Pearson correlation",
    angle_col = 45
)

dev.off()

# ============================================================
# 7. DISPERSION PLOT
# ============================================================

png(
    file.path(output_dir, "dispersion_plot.png"),
    width = 2400,
    height = 1900,
    res = 300
)

par(
    mar = c(5.5, 5.5, 4, 2),
    cex = 1.2
)

plotDispEsts(
    dds,
    main = "DESeq2 dispersion estimates",
    xlab = "Mean of normalized counts",
    ylab = "Dispersion"
)

dev.off()

# ============================================================
# 8. ADDITIONAL NUMERICAL DIAGNOSTICS
# ============================================================

# Sample correlation values, excluding diagonal
cor_values <- sample_cor[
    upper.tri(sample_cor)
]

correlation_summary <- data.frame(
    minimum_correlation = min(cor_values),
    maximum_correlation = max(cor_values),
    mean_correlation = mean(cor_values)
)

write.csv(
    correlation_summary,
    file.path(output_dir, "correlation_summary.csv"),
    row.names = FALSE
)

# Save sample distance matrix
write.csv(
    sample_dist_matrix,
    file.path(output_dir, "sample_distance_matrix.csv")
)

# Check dispersion outlier information if available
dispersion_outliers <- mcols(dds)$dispOutlier

if (!is.null(dispersion_outliers)) {
    cat(
        "\nGenes flagged as dispersion outliers:",
        sum(dispersion_outliers, na.rm = TRUE),
        "\n"
    )
} else {
    cat("\nDispersion outlier flag not available in this object.\n")
}

# Save VST expression matrix
write.csv(
    assay(vsd),
    file.path(output_dir, "vst_normalized_expression.csv")
)

cat("\n====================================\n")
cat("SAMPLE QC PLOTS COMPLETED\n")
cat("====================================\n")
cat("PCA variance explained:\n")
cat("PC1:", percent_variance[1], "%\n")
cat("PC2:", percent_variance[2], "%\n")
cat("Mean sample correlation:", mean(cor_values), "\n")
cat("Minimum sample correlation:", min(cor_values), "\n")
cat("Output directory:", output_dir, "\n")

