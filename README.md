# Bulk RNA-seq Analysis: Mouse Liver Normal vs NASH

## Project Overview

Bulk RNA-seq analysis of mouse liver samples from normal and NASH conditions using the public GEO dataset GSE189066.

## Dataset

- GEO: [GSE189066](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE189066)
- Organism: Mus musculus
- Tissue: Liver
- Groups: Normal and NASH
- Samples: 6 (3 per group)
- Sequencing: Paired-end Illumina HiSeq 2500
- Reference genome: GRCm39
- Annotation: Ensembl release 116

## Sample Information

| GEO Sample | SRA Run | Condition |
|---|---|---|
| GSM5694177 | SRR17063347 | Normal |
| GSM5694176 | SRR17063348 | Normal |
| GSM5694175 | SRR17063349 | Normal |
| GSM5694174 | SRR17063350 | NASH |
| GSM5694173 | SRR17063351 | NASH |
| GSM5694172 | SRR17063352 | NASH |

## Workflow

1. Dataset acquisition and metadata review
2. Raw read quality control using FastQC
3. QC report aggregation using MultiQC
4. Read alignment using HISAT2
5. BAM sorting and indexing using SAMtools
6. Gene quantification using featureCounts
7. Differential expression analysis using DESeq2
8. GO and KEGG over-representation analysis
9. Gene Set Enrichment Analysis (GSEA)
10. Visualization and result interpretation

## Key Results

- 15,174 genes tested.
- 6,811 genes with adjusted p-value < 0.05.
- 3,273 genes upregulated in NASH.
- 3,538 genes downregulated in NASH.
- PCA, sample correlation, and sample distance analyses were performed.
- GO, KEGG, and GSEA analyses were conducted.

Positive log2 fold change represents higher expression in NASH relative to Normal.

## Repository Contents

- `metadata/`: GEO metadata and sample mapping.
- `results/DESeq2/scripts/`: R analysis scripts.
- `results/DESeq2/tables/`: Differential expression and related tables.
- `results/DESeq2/plots/`: QC and differential expression figures.
- `results/enrichment/`: GO and KEGG enrichment results.
- `results/GSEA/`: GSEA tables and plots.
- `results/multiqc/`: MultiQC report.
- `results/qc/`: QC-related summaries.

## Software

FastQC, MultiQC, HISAT2, SAMtools, featureCounts, R, and DESeq2.

## Data Availability and Reproducibility

Raw FASTQ files, reference genome files, and large intermediate BAM files are not included due to storage requirements. The repository contains metadata, analysis scripts, processed count data, result tables, reports, and figures.

## Limitations

The analysis includes only three biological replicates per condition. Potential covariates such as age, sex, and batch were not included in the reported design. Results should therefore be interpreted with these limitations in mind. Enrichment results indicate statistical associations and do not independently establish pathway activation or causality.
