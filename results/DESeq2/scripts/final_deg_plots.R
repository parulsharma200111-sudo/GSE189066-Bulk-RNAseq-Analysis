
suppressPackageStartupMessages({
    library(ggplot2)
    library(ggrepel)
})

# Input and output
input_file <- "results/DESeq2/tables/NASH_vs_Normal_annotated_results.csv"
output_dir <- "results/DESeq2/plots"

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

df <- read.csv(input_file, stringsAsFactors = FALSE)

# Remove genes without valid statistical values
df <- df[
    !is.na(df$padj) &
    !is.na(df$shrunken_log2FC) &
    is.finite(df$shrunken_log2FC) &
    is.finite(df$padj),
]

# Define significance using original adjusted p-values
df$status <- "Not significant"

df$status[df$padj < 0.05 & df$shrunken_log2FC > 0] <- "Upregulated"
df$status[df$padj < 0.05 & df$shrunken_log2FC < 0] <- "Downregulated"

df$neg_log10_padj <- -log10(pmax(df$padj, .Machine$double.xmin))

# Select 5 strongest significant genes in each direction
up_labels <- df[df$status == "Upregulated", ]
up_labels <- head(up_labels[order(up_labels$padj), ], 5)

down_labels <- df[df$status == "Downregulated", ]
down_labels <- head(down_labels[order(down_labels$padj), ], 5)

labels <- rbind(up_labels, down_labels)

# Consistent scientific theme
scientific_theme <- theme_classic(base_size = 12) +
    theme(
        plot.title = element_text(
            size = 15, face = "bold", hjust = 0
        ),
        plot.subtitle = element_text(size = 10, color = "grey30"),
        axis.title = element_text(size = 12, face = "bold"),
        axis.text = element_text(size = 10, color = "black"),
        legend.title = element_blank(),
        legend.text = element_text(size = 10),
        legend.position = "top",
        plot.margin = margin(12, 15, 12, 12)
    )

plot_colors <- c(
    "Upregulated" = "#B2182B",
    "Downregulated" = "#2166AC",
    "Not significant" = "#C8C8C8"
)

# VOLCANO PLOT
volcano <- ggplot(
    df,
    aes(x = shrunken_log2FC, y = neg_log10_padj, color = status)
) +
    geom_point(size = 1.15, alpha = 0.68) +
    geom_hline(
        yintercept = -log10(0.05),
        linetype = "dashed",
        linewidth = 0.45,
        color = "black"
    ) +
    geom_vline(
        xintercept = 0,
        linewidth = 0.4,
        color = "grey35"
    ) +
    geom_point(
        data = labels,
        size = 1.8,
        alpha = 1
    ) +
    geom_text_repel(
        data = labels,
        aes(label = gene_name),
        size = 3.2,
        box.padding = 0.5,
        point.padding = 0.35,
        max.overlaps = Inf,
        min.segment.length = 0,
        seed = 42,
        show.legend = FALSE
    ) +
    scale_color_manual(values = plot_colors) +
    labs(
        title = "Differential gene expression",
        subtitle = "NASH versus Normal | FDR < 0.05",
        x = expression("Shrunken log"[2] * " fold change"),
        y = expression("-Log"[10] * " adjusted p-value")
    ) +
    scientific_theme

ggsave(
    file.path(output_dir, "Volcano_final.png"),
    volcano, width = 9, height = 7, dpi = 300
)

ggsave(
    file.path(output_dir, "Volcano_final.pdf"),
    volcano, width = 9, height = 7
)

# MA PLOT
ma <- ggplot(
    df,
    aes(x = log10(baseMean + 1),
        y = shrunken_log2FC,
        color = status)
) +
    geom_point(size = 1.1, alpha = 0.65) +
    geom_hline(
        yintercept = 0,
        linetype = "dashed",
        linewidth = 0.45,
        color = "black"
    ) +
    scale_color_manual(values = plot_colors) +
    labs(
        title = "MA plot",
        subtitle = "NASH versus Normal | Shrunken fold changes",
        x = expression("Log"[10] * "(mean normalized expression + 1)"),
        y = expression("Shrunken log"[2] * " fold change")
    ) +
    scientific_theme

ggsave(
    file.path(output_dir, "MA_final.png"),
    ma, width = 9, height = 7, dpi = 300
)

ggsave(
    file.path(output_dir, "MA_final.pdf"),
    ma, width = 9, height = 7
)

cat("Final plots generated successfully.\n")
cat("Genes plotted:", nrow(df), "\n")
cat("Significant upregulated:", sum(df$status == "Upregulated"), "\n")
cat("Significant downregulated:", sum(df$status == "Downregulated"), "\n")
cat("Output directory:", output_dir, "\n")
