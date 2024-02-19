This report contains the results of Derv’s single-cell RNA-seq analysis.

## Overview

The data was analysed using Bioconductor. Most of the methods used here
are based on those described in the free e-book [Orchestrating
Single-Cell Analysis](https://bioconductor.org/books/3.16/OSCA/).

## Cell numbers are different between groups

The number of cells per sample is significantly lower in the
post-vaccination samples. To be honest, this suggests that the samples
were handled differently. If that is the case, we might not be able to
say with confidence that the differences we see are biological.

This plot describes the number of cells per sample:

![](OUTPUT/plots/cells_per_sample.png)

Based on the percentage of mitochondrial reads, there does not appear to
be a difference in the quality of the pre- and post-vaccine samples
post-QC, which is reassuring.

![](OUTPUT/plots/pct_mito.png)

## Cell types

Conor did CITE-seq on these samples, which means that the cells were
labelled with Antibody-Derived Tags (ADTs). Following QC + integration,
I clustered the cells, and I examined the expression of ADTs per cluster
to identify cell types (see the heatmap below).

![](OUTPUT/plots/adt_expression_per_cluster.png) Here is a UMAP plot
coloured by cell type:

![](OUTPUT/plots/umap_cell_type.png)

This [PDF](OUTPUT/plots/cell_type_per_sample.pdf) shows the number of
cells per sample for each of the detected cell types.

## Pseudobulk analysis

To identify changes in gene expression for each cell type, I did
pseudobulk analysis. For an in depth explanation of pseudobulk analysis
see
[here](https://bioconductor.org/books/3.16/OSCA.multisample/multi-sample-comparisons.html).
Briefly, pseudobulk analysis involves two steps:

1.  aggregating gene expression across cells for each sample
2.  comparing gene expression between groups

For each cell type, I only included individuals in pseudobulk analysis
if they had at least 10 cells per sample at each time point. Samples
that met this criteria are listed in this [Excel
file](OUTPUT/tables/number_of_cells_per_sample.xlsx).

The results of the pseudobulk analysis are compiled this [Excel
file](OUTPUT/tables/differential_expression_analysis.xlsx).

On the volcano plots below, blue genes are down-regulated
post-vaccination, whereas orange genes are up-regulated
post-vaccination.

![](OUTPUT/plots/volcano.png)

I did gene set enrichment analysis (GSEA) to investigate if groups of
genes with related functions were changed between groups. The results of
GSEA are compiled in this [Excel file](OUTPUT/tables/gsea.xlsx), and
enriched pathways are visualised in this
[PDF](OUTPUT/plots/gsea_hmap.pdf).

## Genes differentially expressed by monocytes

![](OUTPUT/plots/monocyte_degs.png)

## Trained immunity marker genes

There were no statistically significant differences in the expression of
trained immunity marker genes by monocytes post-vaccination.

![](OUTPUT/plots/genes_of_interest.png)

## Changes in cell type relative abundances

![](OUTPUT/plots/boxplot.png)
