#!/usr/bin/env Rscript

###############################################################################
# GSE189066 | Normal vs NASH mouse liver bulk RNA-seq
# Master downstream analysis, validation, annotation and publication figures
#
# Inputs expected (relative to project root):
#   results/DESeq2/dds_object.rds
#   reference/annotation/Mus_musculus.GRCm39.116.gtf
#
# Outputs:
#   results/DESeq2/tables/       annotated DE results and QC summaries
#   results/DESeq2/plots/        PDF + 600-dpi PNG figures
#   results/DESeq2/reports/      figure captions, validation report, session info
#
# Run from project root:
#   conda activate rnaseq
#   Rscript results/DESeq2/scripts/GSE189066_master_analysis.R
###############################################################################

options(stringsAsFactors = FALSE, scipen = 5)
set.seed(2026)

# ------------------------------- 1. Settings -------------------------------

PROJECT <- normalizePath(".", winslash = "/", mustWork = TRUE)
DDS_FILE <- file.path(PROJECT, "results/DESeq2/dds_object.rds")
GTF_FILE <- file.path(PROJECT, "reference/annotation/Mus_musculus.GRCm39.116.gtf")

OUT_BASE <- file.path(PROJECT, "results/DESeq2")
TABLE_DIR <- file.path(OUT_BASE, "tables")
PLOT_DIR <- file.path(OUT_BASE, "plots")
REPORT_DIR <- file.path(OUT_BASE, "reports")

dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(PLOT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(REPORT_DIR, recursive = TRUE, showWarnings = FALSE)

# Figure style: restrained journal palette, high contrast, large readable text.
COLORS <- c(
  "Normal" = "#35658A",
  "NASH" = "#B23A48",
  "Downregulated" = "#356FA3",
  "Not significant" = "#C9CDD2",
  "Upregulated" = "#B23A48"
)

BASE_FONT <- 14
FIG_DPI <- 600
LABELS_PER_DIRECTION <- 5L
FDR_CUTOFF <- 0.05

# ----------------------------- 2. Dependencies ------------------------------

required_packages <- c("DESeq2", "ggplot2", "ggrepel", "apeglm")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  stop(
    "Missing R packages: ", paste(missing_packages, collapse = ", "),
    "\nInstall them in the rnaseq environment before running this script."
  )
}

suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
  library(ggrepel)
})

# ------------------------------- 3. Helpers ---------------------------------

write_both <- function(plot, filename, width, height) {
  pdf_file <- file.path(PLOT_DIR, paste0(filename, ".pdf"))
  png_file <- file.path(PLOT_DIR, paste0(filename, ".png"))

  ggsave(pdf_file, plot, width = width, height = height,
         units = "in", device = grDevices::cairo_pdf, bg = "white")
  ggsave(png_file, plot, width = width, height = height,
         units = "in", dpi = FIG_DPI, bg = "white")

  if (!file.exists(pdf_file) || file.info(pdf_file)$size < 1000 ||
      !file.exists(png_file) || file.info(png_file)$size < 10000) {
    stop("Figure export check failed for: ", filename)
  }
  invisible(c(pdf_file, png_file))
}

theme_journal <- function(base_size = BASE_FONT) {
  theme_classic(base_size = base_size, base_family = "sans") +
    theme(
      plot.title = element_text(face = "bold", size = base_size + 4,
                                colour = "#17212B", margin = margin(b = 5)),
      plot.subtitle = element_text(size = base_size, colour = "#4D5966",
                                   margin = margin(b = 14)),
      axis.title = element_text(face = "bold", colour = "#17212B"),
      axis.text = element_text(colour = "#263238"),
      axis.line = element_line(linewidth = 0.55, colour = "#263238"),
      axis.ticks = element_line(linewidth = 0.45, colour = "#263238"),
      legend.title = element_text(face = "bold"),
      legend.text = element_text(size = base_size - 1),
      legend.position = "top",
      legend.box = "horizontal",
      plot.margin = margin(16, 24, 16, 16)
    )
}

save_caption <- function(filename, text) {
  writeLines(text, con = file.path(REPORT_DIR, paste0(filename, "_caption.txt")))
}

# -------------------------- 4. Load and validate ----------------------------

if (!file.exists(DDS_FILE)) stop("DESeq2 object not found: ", DDS_FILE)
if (!file.exists(GTF_FILE)) stop("GTF annotation not found: ", GTF_FILE)

dds <- readRDS(DDS_FILE)

if (!inherits(dds, "DESeqDataSet")) stop("Saved object is not a DESeqDataSet.")
design_text <- paste(deparse(design(dds)), collapse = "")
design_text <- gsub("\\s+", "", design_text)

if (design_text != "~condition") {
  stop("Unexpected design. Expected ~condition; found: ", design_text)
}

if (!"condition" %in% colnames(colData(dds))) {
  stop("The DESeqDataSet has no 'condition' column.")
}

condition <- droplevels(factor(colData(dds)$condition))
if (!all(c("Normal", "NASH") %in% levels(condition))) {
  stop("Expected condition levels Normal and NASH.")
}
if (any(table(condition) < 2)) {
  stop("At least two biological replicates per group are required.")
}

sample_ids <- colnames(dds)
if (is.null(sample_ids) || anyDuplicated(sample_ids)) {
  stop("Sample IDs are missing or duplicated.")
}
if (anyNA(counts(dds)) || any(counts(dds) < 0) ||
    any(counts(dds) != round(counts(dds)))) {
  stop("Raw counts must be non-negative integers without missing values.")
}

# Explicitly verify the known six-sample design.
expected <- c(
  "SRR17063347" = "Normal",
  "SRR17063348" = "Normal",
  "SRR17063349" = "Normal",
  "SRR17063350" = "NASH",
  "SRR17063351" = "NASH",
  "SRR17063352" = "NASH"
)
if (!setequal(sample_ids, names(expected))) {
  stop("Sample IDs do not match the documented six GSE189066 runs.")
}
if (!all(as.character(condition[match(names(expected), sample_ids)]) ==
         unname(expected))) {
  stop("Sample-to-condition mapping differs from the documented metadata.")
}

sample_metadata <- data.frame(
  sample_id = sample_ids,
  condition = as.character(colData(dds)$condition),
  library_size = colSums(counts(dds)),
  stringsAsFactors = FALSE
)
write.csv(sample_metadata,
          file.path(TABLE_DIR, "sample_metadata_used.csv"), row.names = FALSE)

# ------------------------ 5. Differential expression ------------------------

res <- results(
  dds,
  contrast = c("condition", "NASH", "Normal"),
  alpha = FDR_CUTOFF
)

res_shrunk <- lfcShrink(
  dds,
  coef = "condition_NASH_vs_Normal",
  type = "apeglm"
)

res_df <- as.data.frame(res)
shrunk_df <- as.data.frame(res_shrunk)

res_df$gene_id <- rownames(res_df)
shrunk_df$gene_id <- rownames(shrunk_df)

if (!identical(res_df$gene_id, shrunk_df$gene_id)) {
  stop("Gene order mismatch between original and shrunken DESeq2 results.")
}

deg <- data.frame(
  gene_id = res_df$gene_id,
  baseMean = res_df$baseMean,
  log2FoldChange = res_df$log2FoldChange,
  shrunken_log2FC = shrunk_df$log2FoldChange,
  lfcSE = res_df$lfcSE,
  stat = res_df$stat,
  pvalue = res_df$pvalue,
  padj = res_df$padj,
  stringsAsFactors = FALSE
)

deg$status <- "Not significant"
valid_fdr <- !is.na(deg$padj) & deg$padj < FDR_CUTOFF
deg$status[valid_fdr & deg$shrunken_log2FC > 0] <- "Upregulated"
deg$status[valid_fdr & deg$shrunken_log2FC < 0] <- "Downregulated"

# ---------------------------- 6. GTF annotation -----------------------------

# Extract gene attributes from GTF

gtf_attributes <- system2(
  "/usr/bin/awk",
  args = c(
    "-F",
    shQuote("\t"),
    shQuote('$0 !~ /^#/ && $3 == "gene" {print $9}'),
    shQuote(GTF_FILE)
  ),
  stdout = TRUE
)

if (length(gtf_attributes) == 0 ||
    !any(grepl("ENSMUSG", gtf_attributes, fixed = TRUE))) {
  stop("Could not extract valid Ensembl gene annotations from GTF.")
}

attrs <- gtf_attributes

extract_gtf_field <- function(x, field) {
  pattern <- paste0('(?:^|;[[:space:]]*)', field, '[[:space:]]+"([^"]*)"')
  hit <- regexec(pattern, x, perl = TRUE)
  pieces <- regmatches(x, hit)
  vapply(pieces, function(z) if (length(z) >= 2) z[2] else NA_character_,
         character(1))
}

annotation <- data.frame(
  gene_id = extract_gtf_field(attrs, "gene_id"),
  gene_name = extract_gtf_field(attrs, "gene_name"),
  gene_biotype = extract_gtf_field(attrs, "gene_biotype"),
  stringsAsFactors = FALSE
)
annotation <- annotation[!is.na(annotation$gene_id), ]
annotation <- annotation[!duplicated(annotation$gene_id), ]

deg <- merge(deg, annotation, by = "gene_id", all.x = TRUE, sort = FALSE)
deg <- deg[match(res_df$gene_id, deg$gene_id), ]

if (anyNA(deg$gene_name)) {
  warning(sum(is.na(deg$gene_name)), " genes lack gene symbols in the selected GTF.")
}
deg$label <- ifelse(
  is.na(deg$gene_name) | deg$gene_name == "",
  deg$gene_id,
  deg$gene_name
)

write.csv(deg,
          file.path(TABLE_DIR, "NASH_vs_Normal_annotated_results_master.csv"),
          row.names = FALSE)

significant <- deg[!is.na(deg$padj) & deg$padj < FDR_CUTOFF, ]
significant <- significant[order(significant$padj), ]
write.csv(significant,
          file.path(TABLE_DIR, "NASH_vs_Normal_significant_DEGs_master.csv"),
          row.names = FALSE)

# ---------------------------- 7. Summary checks -----------------------------

n_tested <- sum(!is.na(deg$padj))
n_sig <- sum(!is.na(deg$padj) & deg$padj < FDR_CUTOFF)
n_up <- sum(deg$status == "Upregulated")
n_down <- sum(deg$status == "Downregulated")

summary_lines <- c(
  "GSE189066 differential expression validation summary",
  paste("Analysis contrast: NASH versus Normal"),
  paste("Design:", paste(deparse(design(dds)), collapse = "")),
  paste("Samples:", ncol(dds)),
  paste("Normal replicates:", sum(condition == "Normal")),
  paste("NASH replicates:", sum(condition == "NASH")),
  paste("Genes in DESeq2 object:", nrow(dds)),
  paste("Genes with adjusted p-values:", n_tested),
  paste("FDR threshold:", FDR_CUTOFF),
  paste("Significant genes:", n_sig),
  paste("Upregulated in NASH:", n_up),
  paste("Downregulated in NASH:", n_down),
  paste("Genes missing GTF symbols:", sum(is.na(deg$gene_name))),
  "",
  "Interpretation note:",
  "Positive shrunken log2 fold change indicates higher expression in NASH.",
  "Negative shrunken log2 fold change indicates lower expression in NASH.",
  "Significance is defined by adjusted p-value < 0.05; no fold-change cutoff was applied.",
  "This analysis does not correct for unrecorded batch, age or sex effects.",
  "The sample metadata available for this project did not contain these covariates."
)
writeLines(summary_lines, file.path(REPORT_DIR, "analysis_validation_summary.txt"))

# ------------------------------- 8. Volcano ---------------------------------

volcano_data <- deg[!is.na(deg$padj) &
                    is.finite(deg$shrunken_log2FC), ]
volcano_data$neglog10_fdr <- -log10(
  pmax(volcano_data$padj, .Machine$double.xmin)
)

# Balanced labels: five strongest FDR-supported genes in each direction.
label_up <- volcano_data[volcano_data$status == "Upregulated", ]
label_down <- volcano_data[volcano_data$status == "Downregulated", ]
label_up <- head(label_up[order(label_up$padj), ], LABELS_PER_DIRECTION)
label_down <- head(label_down[order(label_down$padj), ], LABELS_PER_DIRECTION)
label_data <- rbind(label_up, label_down)

p_volcano <- ggplot(
  volcano_data,
  aes(x = shrunken_log2FC, y = neglog10_fdr, colour = status)
) +
  geom_point(size = 1.35, alpha = 0.68, stroke = 0) +
  geom_hline(yintercept = -log10(FDR_CUTOFF), linetype = "dashed",
             linewidth = 0.45, colour = "#424B54") +
  geom_vline(xintercept = 0, linewidth = 0.4, colour = "#69737D") +
  geom_point(data = label_data, size = 2.2, alpha = 1) +
  geom_text_repel(
    data = label_data, aes(label = label),
    size = 4.0, fontface = "italic", colour = "#17212B",
    box.padding = 0.55, point.padding = 0.35,
    min.segment.length = 0, segment.colour = "#69737D",
    segment.linewidth = 0.35, max.overlaps = Inf,
    seed = 2026
  ) +
  scale_colour_manual(values = COLORS, drop = FALSE) +
  labs(
    title = "Differential expression in NASH liver",
    subtitle = paste0("NASH versus Normal  |  FDR < ", FDR_CUTOFF,
                      "  |  shrunken effect sizes"),
    x = expression("Shrunken log"[2] * " fold change"),
    y = expression(-log[10] * "(adjusted p-value)"),
    colour = "Expression"
  ) +
  theme_journal(15) +
  guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1)))

write_both(p_volcano, "Figure_05_volcano", 10.5, 8.0)
save_caption(
  "Figure_05_volcano",
  paste0(
    "Figure 5. Differential gene expression between NASH and Normal mouse liver. ",
    "Each point represents one gene tested by DESeq2. The x-axis shows the ",
    "apeglm-shrunken log2 fold change (NASH relative to Normal), and the y-axis ",
    "shows −log10 adjusted p-value. Red points indicate genes with higher ",
    "expression in NASH (FDR < 0.05), blue points indicate lower expression in ",
    "NASH (FDR < 0.05), and grey points are not significant. The dashed horizontal ",
    "line marks FDR = 0.05. Labels identify a balanced selection of the five most ",
    "significant genes in each direction. No absolute fold-change threshold was applied."
  )
)

# -------------------------------- 9. MA plot -------------------------------

ma_data <- deg[is.finite(deg$baseMean) &
               is.finite(deg$shrunken_log2FC), ]

p_ma <- ggplot(ma_data,
               aes(x = log10(baseMean + 1),
                   y = shrunken_log2FC, colour = status)) +
  geom_point(size = 1.15, alpha = 0.58, stroke = 0) +
  geom_hline(yintercept = 0, linetype = "dashed",
             linewidth = 0.45, colour = "#424B54") +
  scale_colour_manual(values = COLORS, drop = FALSE) +
  labs(
    title = "Expression-dependent fold-change pattern",
    subtitle = "NASH versus Normal  |  apeglm-shrunken estimates",
    x = expression(log[10] * "(mean normalized count + 1)"),
    y = expression("Shrunken log"[2] * " fold change"),
    colour = "Expression"
  ) +
  theme_journal(15) +
  theme(
    legend.title = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 11),
    legend.key.size = grid::unit(0.65, "cm")
  ) +
  guides(
    colour = guide_legend(
      override.aes = list(
        size = 4,
        alpha = 1
      )
    )
  )

write_both(p_ma, "Figure_06_MA", 10.5, 8.0)
save_caption(
  "Figure_06_MA",
  paste0(
    "Figure 6. MA plot of differential expression between NASH and Normal ",
    "mouse liver. Each point represents one gene. The x-axis shows log10 of ",
    "the mean normalized count plus one, and the y-axis shows the apeglm-shrunken ",
    "log2 fold change. Red and blue points denote genes significantly increased ",
    "and decreased in NASH, respectively (FDR < 0.05); grey points are not ",
    "significant. The horizontal dashed line indicates no change in expression."
  )
)

# ------------------------------- 10. PCA ------------------------------------

vsd <- vst(dds, blind = FALSE)
pca <- plotPCA(vsd, intgroup = "condition", returnData = TRUE)
percent_var <- round(100 * attr(pca, "percentVar"), 1)
pca$sample_id <- rownames(pca)

write.csv(pca, file.path(TABLE_DIR, "PCA_coordinates_master.csv"),
          row.names = FALSE)

p_pca <- ggplot(pca, aes(PC1, PC2, colour = condition, label = sample_id)) +
  geom_point(size = 4.2, alpha = 0.95) +
  geom_text_repel(size = 4.1, colour = "#17212B",
                  box.padding = 0.55, point.padding = 0.35,
                  max.overlaps = Inf, seed = 2026) +
  scale_colour_manual(values = COLORS[c("Normal", "NASH")]) +
  labs(
    title = "Global expression structure",
    subtitle = "Variance-stabilized counts; each point is one biological sample",
    x = paste0("PC1 (", percent_var[1], "% variance)"),
    y = paste0("PC2 (", percent_var[2], "% variance)"),
    colour = "Condition"
  ) +
  theme_journal(15)

write_both(p_pca, "Figure_01_PCA", 9.5, 7.5)
save_caption(
  "Figure_01_PCA",
  paste0(
    "Figure 1. Principal component analysis of the six GSE189066 liver RNA-seq ",
    "samples using variance-stabilized counts. Each point represents one sample; ",
    "colour denotes condition. PC1 and PC2 explain ", percent_var[1], "% and ",
    percent_var[2], "% of total variance, respectively. Sample labels identify ",
    "the SRA run accessions. PCA is an exploratory visualization and does not ",
    "by itself establish the cause of group separation or exclude batch effects."
  )
)

# -------------------------- 11. Sample correlation -------------------------

vst_mat <- assay(vsd)
cor_mat <- cor(vst_mat, method = "pearson")
cor_long <- as.data.frame(as.table(cor_mat))
colnames(cor_long) <- c("Sample1", "Sample2", "Correlation")

p_cor <- ggplot(cor_long, aes(Sample1, Sample2, fill = Correlation)) +
  geom_tile(colour = "white", linewidth = 0.7) +
  geom_text(aes(label = sprintf("%.3f", Correlation)),
            size = 4.2, colour = "#17212B") +
 scale_fill_gradientn(
  colours = c("#F7FAFC", "#C6D9E6", "#6F9FBE", "#285B7E"),
  limits = c(min(cor_mat), 1),
  breaks = c(0.965, 0.975, 0.985, 0.995, 1.000),
  labels = scales::label_number(accuracy = 0.001),
  name = "Pearson correlation",
  guide = guide_colourbar(
    title.position = "top",
    title.hjust = 0.5,
    direction = "horizontal",
    barwidth = grid::unit(5, "cm"),
    barheight = grid::unit(0.35, "cm")
  )
) +
  coord_equal() +
  labs(title = "Pairwise sample expression correlation",
       subtitle = "Pearson correlation of variance-stabilized gene expression",
       x = NULL, y = NULL) +
  theme_journal(13) +
  theme(
  axis.text.x = element_text(angle = 35, hjust = 1, size = 10),
  axis.text.y = element_text(size = 10),
  axis.ticks = element_blank(),
  axis.line = element_blank(),
  legend.position = "top",
  legend.direction = "horizontal",
  legend.title = element_text(size = 10, face = "bold"),
  legend.text = element_text(size = 9),
  legend.key.width = grid::unit(5, "cm"),
  plot.margin = margin(15, 20, 15, 15)
)

write_both(p_cor, "Figure_02_sample_correlation", 9.5, 8.0)
write.csv(cor_mat, file.path(TABLE_DIR, "sample_correlation_matrix.csv"))
save_caption(
  "Figure_02_sample_correlation",
  paste0(
    "Figure 2. Pairwise Pearson correlations between samples, calculated from ",
    "variance-stabilized gene-level expression values. Values are printed in ",
    "each cell; darker blue indicates stronger positive correlation. The plot ",
    "is intended to assess sample-level similarity and potential outliers."
  )
)

# --------------------------- 12. Sample distances --------------------------

sample_dist <- as.matrix(dist(t(vst_mat)))
dist_long <- as.data.frame(as.table(sample_dist))
colnames(dist_long) <- c("Sample1", "Sample2", "Distance")

p_dist <- ggplot(dist_long, aes(Sample1, Sample2, fill = Distance)) +
  geom_tile(colour = "white", linewidth = 0.7) +
  geom_text(aes(label = sprintf("%.1f", Distance)),
            size = 4.2, colour = "#17212B") +
scale_fill_gradientn(
  colours = c("#F7F9FB", "#E5BFC2", "#C16C78", "#84263A"),
  limits = range(sample_dist),
  breaks = seq(0, 50, by = 10),
  labels = scales::label_number(accuracy = 1),
  name = "Euclidean distance",
  guide = guide_colourbar(
    title.position = "top",
    title.hjust = 0.5,
    direction = "horizontal",
    barwidth = grid::unit(5, "cm"),
    barheight = grid::unit(0.35, "cm")
  )
)+
  coord_equal() +
  labs(title = "Between-sample expression distances",
       subtitle = "Euclidean distance using variance-stabilized counts",
       x = NULL, y = NULL) +
  theme_journal(13) +
  theme(
  axis.text.x = element_text(angle = 35, hjust = 1, size = 10),
  axis.text.y = element_text(size = 10),
  axis.ticks = element_blank(),
  axis.line = element_blank(),
  legend.position = "top",
  legend.direction = "horizontal",
  legend.title = element_text(size = 10, face = "bold"),
  legend.text = element_text(size = 9),
  plot.margin = margin(15, 20, 15, 15)
)
write_both(p_dist, "Figure_03_sample_distance", 9.5, 8.0)
write.csv(sample_dist, file.path(TABLE_DIR, "sample_distance_matrix.csv"))
save_caption(
  "Figure_03_sample_distance",
  paste0(
    "Figure 3. Euclidean distances between samples based on variance-stabilized ",
    "gene expression. Smaller values indicate more similar expression profiles; ",
    "larger values indicate greater dissimilarity. Distances are descriptive and ",
    "should be interpreted together with PCA and sample metadata."
  )
)

# ----------------------------- 13. Dispersion -------------------------------

dispersion_file_png <- file.path(PLOT_DIR, "Figure_04_dispersion.png")
dispersion_file_pdf <- file.path(PLOT_DIR, "Figure_04_dispersion.pdf")

# 600 dpi PNG, 10 x 8 inches
grDevices::png(
  dispersion_file_png,
  width = 10,
  height = 8,
  units = "in",
  res = FIG_DPI,
  type = "cairo",
  bg = "white"
)

par(
  mar = c(5, 5.5, 3.5, 2),
  cex.axis = 0.85,
  cex.lab = 1.0,
  cex.main = 1.1
)

plotDispEsts(
  dds,
  main = "DESeq2 dispersion estimates",
  xlab = "Mean of normalized counts",
  ylab = "Dispersion"
)

dev.off()

# PDF, same physical dimensions
grDevices::cairo_pdf(
  dispersion_file_pdf,
  width = 10,
  height = 8,
  family = "sans",
  bg = "white"
)

par(
  mar = c(5, 5.5, 3.5, 2),
  cex.axis = 0.85,
  cex.lab = 1.0,
  cex.main = 1.1
)

plotDispEsts(
  dds,
  main = "DESeq2 dispersion estimates",
  xlab = "Mean of normalized counts",
  ylab = "Dispersion"
)

dev.off()

if (!file.exists(dispersion_file_png) || !file.exists(dispersion_file_pdf) ||
    file.info(dispersion_file_png)$size < 10000 ||
    file.info(dispersion_file_pdf)$size < 1000) {
  stop("Dispersion plot export check failed.")
}
save_caption(
  "Figure_04_dispersion",
  paste0(
    "Figure 4. DESeq2 mean-dispersion relationship. Black points represent ",
    "gene-wise dispersion estimates, the red curve represents the fitted ",
    "dispersion trend, and blue points represent final moderated dispersion ",
    "estimates used for inference. This plot is used to inspect the fitted ",
    "negative-binomial dispersion model."
  )
)

# ---------------------------- 14. Cook's checks ----------------------------

cooks <- assays(dds)[["cooks"]]
cooks_summary <- data.frame(
  sample_id = colnames(dds),
  max_cooks = apply(cooks, 2, max, na.rm = TRUE),
  genes_cooks_gt_1 = colSums(cooks > 1, na.rm = TRUE)
)
write.csv(cooks_summary,
          file.path(TABLE_DIR, "cooks_distance_summary.csv"),
          row.names = FALSE)

# Record sample-level normalized library sizes.
norm_mat <- counts(dds, normalized = TRUE)
norm_summary <- data.frame(
  sample_id = colnames(dds),
  condition = as.character(colData(dds)$condition),
  library_size = colSums(counts(dds)),
  normalized_count_sum = colSums(norm_mat),
  median_normalized_gene_count = apply(norm_mat, 2, median)
)
write.csv(norm_summary,
          file.path(TABLE_DIR, "normalized_expression_summary.csv"),
          row.names = FALSE)

# --------------------------- 15. Output manifest ---------------------------

caption_files <- list.files(REPORT_DIR, pattern = "_caption\\.txt$",
                            full.names = TRUE)
figure_files <- list.files(PLOT_DIR,
                           pattern = "^Figure_.*\\.(pdf|png)$",
                           full.names = TRUE)
table_files <- list.files(TABLE_DIR, pattern = "master|matrix|summary|coordinates",
                          full.names = TRUE)

manifest <- data.frame(
  file = c(figure_files, table_files, caption_files),
  bytes = file.info(c(figure_files, table_files, caption_files))$size,
  stringsAsFactors = FALSE
)
write.csv(manifest, file.path(REPORT_DIR, "output_manifest.csv"),
          row.names = FALSE)

expected_figures <- c(
  "Figure_01_PCA", "Figure_02_sample_correlation",
  "Figure_03_sample_distance", "Figure_04_dispersion",
  "Figure_05_volcano", "Figure_06_MA"
)
for (f in expected_figures) {
  for (ext in c("pdf", "png")) {
    path <- file.path(PLOT_DIR, paste0(f, ".", ext))
    if (!file.exists(path) || file.info(path)$size == 0) {
      stop("Required output missing or empty: ", path)
    }
  }
}
if (length(caption_files) != length(expected_figures)) {
  stop("One or more figure captions are missing.")
}

capture.output(sessionInfo(),
               file = file.path(REPORT_DIR, "sessionInfo_master.txt"))

cat("\n============================================================\n")
cat("GSE189066 MASTER ANALYSIS COMPLETED\n")
cat("============================================================\n")
cat("Samples:", ncol(dds), "\n")
cat("Genes in DESeq2 object:", nrow(dds), "\n")
cat("Genes with adjusted p-values:", n_tested, "\n")
cat("Significant genes (FDR < 0.05):", n_sig, "\n")
cat("Upregulated in NASH:", n_up, "\n")
cat("Downregulated in NASH:", n_down, "\n")
cat("Figures exported as PDF and 600-dpi PNG:", length(expected_figures), "\n")
cat("Tables:", TABLE_DIR, "\n")
cat("Figures:", PLOT_DIR, "\n")
cat("Reports and captions:", REPORT_DIR, "\n")
cat("Output manifest:", file.path(REPORT_DIR, "output_manifest.csv"), "\n")
cat("============================================================\n")
