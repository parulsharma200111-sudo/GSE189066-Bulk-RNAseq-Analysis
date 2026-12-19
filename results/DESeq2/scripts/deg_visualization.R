
# ============================================================
# DEG visualization: NASH versus Normal
# Dataset: GSE189066
# ============================================================

suppressPackageStartupMessages({
    library(DESeq2)
    library(ggplot2)
    library(ggrepel)
})

input_file <- "results/DESeq2/tables/NASH_vs_Normal_all_DEGs.csv"
output_dir <- "results/DESeq2/plots"

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(input_file)) {
    stop("DESeq2 results file not found.")
}

res <- read.csv(input_file, stringsAsFactors = FALSE)

required <- c("gene_id", "baseMean", "log2FoldChange", "pvalue", "padj")

if (!all(required %in% colnames(res))) {
    stop("Required DESeq2 result columns are missing.")
}

res <- res[
    !is.na(res$padj) &
    is.finite(res$log2FoldChange),
]

# Classify genes using adjusted p-value only
res$status <- "Not significant"

res$status[res$padj < 0.05 &
           res$log2FoldChange > 0] <- "Upregulated"

res$status[res$padj < 0.05 &
           res$log2FoldChange < 0] <- "Downregulated"

res$minus_log10_padj <- -log10(
    pmax(res$padj, .Machine$double.xmin)
)

# ============================================================
# 1. Volcano plot
# ============================================================

volcano <- ggplot(
    res,
    aes(
        x = log2FoldChange,
        y = minus_log10_padj,
        color = status
    )
) +
    geom_point(alpha = 0.55, size = 1.2) +
    scale_color_manual(
        values = c(
            "Upregulated" = "#C43C39",
            "Downregulated" = "#2878B5",
            "Not significant" = "grey75"
        )
    ) +
    geom_hline(
        yintercept = -log10(0.05),
        linetype = "dashed",
        color = "black"
    ) +
    labs(
        title = "Differential gene expression",
        subtitle = "NASH versus Normal",
        x = "Log2 fold change",
        y = "-Log10 adjusted p-value",
        color = "Expression status"
    ) +
    theme_classic(base_size = 14) +
    theme(
        plot.title = element_text(face = "bold"),
        legend.position = "right"
    )

ggsave(
    file.path(output_dir, "volcano_plot.png"),
    volcano,
    width = 9,
    height = 7,
    dpi = 300
)

ggsave(
    file.path(output_dir, "volcano_plot.pdf"),
    volcano,
    width = 9,
    height = 7
)

# ============================================================
# 2. MA plot
# ============================================================

ma_plot <- ggplot(
    res,
    aes(
        x = log10(baseMean + 1),
        y = log2FoldChange,
        color = status
    )
) +
    geom_point(alpha = 0.55, size = 1.1) +
    scale_color_manual(
        values = c(
            "Upregulated" = "#C43C39",
            "Downregulated" = "#2878B5",
            "Not significant" = "grey75"
        )
    ) +
    geom_hline(
        yintercept = 0,
        linetype = "dashed",
        color = "black"
    ) +
    labs(
        title = "MA plot",
        subtitle = "NASH versus Normal",
        x = "Log10 mean normalized expression + 1",
        y = "Log2 fold change",
        color = "Expression status"
    ) +
    theme_classic(base_size = 14) +
    theme(
        plot.title = element_text(face = "bold"),
        legend.position = "right"
    )

ggsave(
    file.path(output_dir, "MA_plot.png"),
    ma_plot,
    width = 9,
    height = 7,
    dpi = 300
)

ggsave(
    file.path(output_dir, "MA_plot.pdf"),
    ma_plot,
    width = 9,
    height = 7
)

cat("Volcano and MA plots generated successfully.\n")
cat("Genes plotted:", nrow(res), "\n")
cat("Output directory:", output_dir, "\n")
