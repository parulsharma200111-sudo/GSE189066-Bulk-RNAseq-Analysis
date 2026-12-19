suppressPackageStartupMessages({
    library(DESeq2)
})

gtf_file <- "reference/annotation/Mus_musculus.GRCm39.116.gtf"
input_file <- "results/DESeq2/tables/NASH_vs_Normal_shrunken_results.csv"

# Read GTF gene records only
gtf <- read.delim(
    gtf_file,
    header = FALSE,
    sep = "\t",
    comment.char = "#",
    quote = "",
    stringsAsFactors = FALSE
)

genes <- gtf[gtf$V3 == "gene", ]

# Extract gene_id and gene_name
gene_id <- sub('.*gene_id "([^"]+)".*', '\\1', genes$V9)
gene_name <- sub('.*gene_name "([^"]+)".*', '\\1', genes$V9)

annotation <- unique(data.frame(
    gene_id = gene_id,
    gene_name = gene_name
))

# Read shrunken DESeq2 results
res <- read.csv(input_file, stringsAsFactors = FALSE)

# Match annotation
res_annotated <- merge(
    res,
    annotation,
    by = "gene_id",
    all.x = TRUE,
    sort = FALSE
)

# Put gene_id first and gene_name second
res_annotated <- res_annotated[
    , c("gene_id", "gene_name",
        setdiff(names(res_annotated), c("gene_id", "gene_name"))
    )
]

write.csv(
    res_annotated,
    "results/DESeq2/tables/NASH_vs_Normal_annotated_results.csv",
    row.names = FALSE
)

cat("Annotation completed.\n")
cat("Genes in DESeq2 results:", nrow(res), "\n")
cat("Annotated genes:", sum(!is.na(res_annotated$gene_name)), "\n")
cat("Missing gene names:", sum(is.na(res_annotated$gene_name)), "\n")
