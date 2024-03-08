<style type="text/css">
  #TOC {
    max-width: fit-content;
    white-space: nowrap;
  }
  
  div:has(> #TOC) {
    display: flex;
    flex-direction: row-reverse;
}
</style>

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

![](plots/cells_per_sample.png)

Based on the percentage of mitochondrial reads, there does not appear to
be a difference in the quality of the pre- and post-vaccine samples
post-QC, which is reassuring.

![](plots/pct_mito.png)

## Cell types

Conor did CITE-seq on these samples, which means that the cells were
labelled with Antibody-Derived Tags (ADTs). Following QC + integration,
I clustered the cells, and I examined the expression of ADTs per cluster
to identify cell types (see the heatmap below).

![](plots/adt_expression_per_cluster.png) Here is a UMAP plot coloured
by cell type:

![](plots/umap_cell_type.png)

This [PDF](plots/cell_type_per_sample.pdf) shows the number of cells per
sample for each of the detected cell types.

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
file](tables/number_of_cells_per_sample.xlsx).

The results of the pseudobulk analysis are compiled this [Excel
file](tables/differential_expression_analysis.xlsx).

On the volcano plots below, blue genes are down-regulated
post-vaccination, whereas orange genes are up-regulated
post-vaccination.

![](plots/volcano.png)

I did gene set enrichment analysis (GSEA) to investigate if groups of
genes with related functions were changed between groups. The results of
GSEA are compiled in this [Excel file](tables/gsea.xlsx), and enriched
pathways are visualised in this [PDF](plots/gsea_hmap.pdf).

## Genes differentially expressed by monocytes

![](plots/monocyte_degs.png)

## Trained immunity marker genes

There were no statistically significant differences in the expression of
trained immunity marker genes by monocytes post-vaccination.

![](plots/genes_of_interest.png)

## Changes in cell type relative abundances

The box plot shows the relative abundances of the cell types. I did
pairwise Wilcoxon rank sum tests to determine if vaccination induced
changes (the *p*-values are shown on the plot).

![](plots/cell_type_relab.png)

## Changes in protein expression

I ran the pseudobulk analysis on the antibody-derived tags (ADTs), but
nothing came up as significant. I decided to just look at the
log<sub>2</sub> fold change of each ADT.

I made box plots to show “differentially expressed” ADTs, which I
defined as:

1.  ADTs which changed consistently across all individuals
    post-vaccination.
2.  ADTs which had an absolute log<sub>2</sub> fold change ≥0.5.

This [PDF](plots/differentially_expressed_adts.pdf) contains box plots
showing the average expression per sample of ADTs which met the above
criteria.

The box plot below shows the “differentially expressed” expressed ADTs
in monocytes.

![](plots/de_adts_monocytes.png)

## Cell-cell interactions

I used CellChat to study cell-cell interactions pre- and
post-vaccination.

The network plot below shows differential interactions in the “*ex
vivo*” and “stimulated” datasets. Orange edges indicate interactions
that are increased post-vaccination, whereas blue edges indicate
interactions that are decreased post-vaccination. The thickness of the
edges is proportional to the number of interactions.

![](plots/cellchat/diff_interactions.png)

The network plots below show signalling networks for each pathway where
≥1 differential interaction was detected in the “*ex vivo*” dataset.

<embed src="plots/cellchat/cell_cell_com_net.exvivo.pdf" width="100%" height="500" type="application/pdf" />

Similarly, the network plots below show signalling networks for each
pathway where ≥1 differential interaction was detected in the
“stimulated” dataset.

<embed src="plots/cellchat/cell_cell_com_net.stim.pdf" width="100%" height="500" type="application/pdf" />

The stacked bar chart below shows the relative information flow for
significant pathways. Note that in CellChat, [the information flow for a
given signaling pathway is defined by the sum of communication
probability among all pairs of cell groups in the inferred
network](https://www.nature.com/articles/s41467-021-21246-9#:~:text=The%20information%20flow%20for%20a%20given%20signaling%20pathway%20is%20defined%20by%20the%20sum%20of%20communication%20probability%20among%20all%20pairs%20of%20cell%20groups%20in%20the%20inferred%20network.).

![](plots/cellchat/information_flow.png)

The bubble plot below shows ligand-receptor pairs for which the strength
of the interaction changed following vaccination.

![](plots/cellchat/diff_ligand_receptor_pairs.png)

The heat maps below summarise the incoming and outgoing signalling
patterns for each cell type pre- and post-vaccination.

<embed src="plots/cellchat/signalling_patterns.pdf" width="100%" height="500" type="application/pdf" />

## OLINK analysis

I analysed the OLINK results using
[OlinkAnalyze](https://cran.r-project.org/web/packages/OlinkAnalyze/vignettes/Vignett.html).

![](plots/olink/pca.png)

![](plots/olink/de_assays_boxplot.png)

![](plots/olink/de_assays_heatmap.png)

## Next steps

-   Do sub-clustering on the monocytes
-   Visualise the expression of non-significant genes with high
    log<sub>2</sub> fold changes
-   <s>Use CellChat to identify differential interactions between
    monocytes and other cell types pre- and post-vaccination</s>
