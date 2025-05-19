make_pretty_boxplot <- function(p, xlab, ylab) {
  p +
    geom_boxplot(outlier.shape = NA) +
    geom_line(aes(group = subject_id), colour = "grey") +
    geom_point(aes(fill = timepoint), pch = 21, show.legend = FALSE) +
    scale_fill_manual(values = get_pal()) +
    theme_bw(base_size = 12.5) +
    theme(axis.title = element_text(face = "bold"),
          panel.grid = element_blank(),
          strip.text = ggtext::element_markdown()) +
    labs(x = xlab, y = ylab)
}

fix_nam <- function(x) {
  x %>%
    mutate(pool = recode(
      pool,
      "exvivo" = "*Ex vivo*",
      "stim" = "Stimulated"
    )) %>%
    mutate(timepoint = timepoint %>%
             recode("pre" = "Pre-vax", "post" = "Post-vax") %>%
             factor(levels = c("Pre-vax", "Post-vax")))
}

run_singler <- function(sce) {
  
  merge_order <- list(get_merge_order(1:8), get_merge_order(9:16))
  
  g_rna <- scran::buildSNNGraph(sce, use.dimred = "corrected")
  clusters_rna <- igraph::cluster_louvain(g_rna, resolution = 0.25)
  sce$cluster_rna <- as.character(clusters_rna$membership)
  
  ref <- celldex::MonacoImmuneData()
  
  pred <- SingleR::SingleR(test = sce,
                           ref = ref,
                           labels = ref$label.fine,
                           assay.type.test = 1,
                           clusters = sce$cluster_rna,
                           BPPARAM = BiocParallel::MulticoreParam(12))
  
  label_fine <- pred %>%
    as.data.frame() %>%
    rownames_to_column("cluster_rna") %>%
    select(cluster_rna, pruned.labels) %>%
    dplyr::rename(label_fine = 2)
  
  SummarizedExperiment::colData(sce) <- SummarizedExperiment::colData(sce) %>%
    as.data.frame() %>%
    rownames_to_column("cell") %>%
    inner_join(label_fine, by = "cluster_rna") %>%
    column_to_rownames("cell") %>%
    S4Vectors::DataFrame()
  
  return(sce)
  
}

get_tm_signatures <- function() {
  
  TM1 <- c("CALHM6",
           "HES4",
           "CXCL10",
           "TNF",
           "CD69",
           "IFIT2")
  
  TM2 <- c("CXCL1",
           "CXCL2",
           "CXCL3",
           "THBS1",
           "SLC7A11",
           "CCL20",
           "F3",
           "CSF3")
  
  TM3 <- c("CCL2",
           "IFI6",
           "IFI44L",
           "CCL7")
  
  TM4 <- c("ZEB2",
           "ACTG1",
           "PFN1",
           "LYZ",
           "S100A9",
           "OLR1",
           "S100A8",
           "ZFAS1")
  
  tm_signatures <- list(TM1 = TM1, TM2 = TM2, TM3 = TM3, TM4 = TM4)
  
  return(tm_signatures)
  
}

viz_tm_signatures <- function(sce, meta) {
  
  res <- sce %>%
    UCell::ScoreSignatures_UCell(features = get_tm_signatures()) %>%
    SingleCellExperiment::altExp("UCell") %>%
    SummarizedExperiment::assay() %>%
    t() %>%
    as.data.frame() %>%
    rownames_to_column("cell") %>%
    as_tibble()
  
  p_inp <- res %>%
    pivot_longer(!cell, names_to = "signature", values_to = "score") %>%
    group_by(cell) %>%
    filter(score > 0 & score == max(score)) %>%
    ungroup() %>%
    select(1, 2) %>%
    inner_join(meta, by = "cell") %>%
    group_by(subject_id, timepoint, pool, signature) %>%
    tally() %>%
    ungroup() %>%
    group_by(subject_id, timepoint, pool) %>%
    mutate(perc = 100 * n / sum(n)) %>%
    ungroup() %>%
    mutate(signature = gsub("_UCell", "", signature)) %>%
    fix_nam()
  
  p <- ggplot(p_inp, aes(x = timepoint, y = log1p(perc))) +
    facet_grid(signature ~ pool, scales = "free_y")
  
  make_pretty_boxplot(p, xlab = "Time point", ylab = "log(%)")
  
}

viz_monocyte_classes <- function(sce) {
  
  p_inp <- sce@colData %>%
    as.data.frame() %>%
    filter(grepl("monocytes", label_fine)) %>%
    group_by(subject_id, timepoint, pool, label_fine) %>%
    tally() %>%
    ungroup() %>%
    mutate(alias = sprintf("%s_%s_%s", pool, timepoint, subject_id)) %>%
    inner_join(num_cel_per_sam[,c(9, 6, 7)], by = "alias") %>%
    dplyr::rename(num_monocytes = 5, total_monocytes = 7, total_cells = 8) %>%
    mutate(perc = 100 * num_monocytes / total_monocytes) %>%
    fix_nam() %>%
    mutate(pool = sprintf("**%s**", pool)) %>%
    mutate(label_fine = sprintf("**%s**", gsub("Non ", "Non-", label_fine)))
  
  p <- ggplot(p_inp, aes(x = timepoint, y = perc)) +
    facet_grid(label_fine ~ pool, scales = "free")
  
  make_pretty_boxplot(p, "Time point", "Percentage of monocytes (%)")
  
}

make_mono_umap <- function(sce, meta) {
  
  mono_umap <- sce %>%
    SingleCellExperiment::reducedDim("UMAP", withDimnames = TRUE) %>%
    as.data.frame() %>%
    rownames_to_column("cell")
  
  p_inp <- inner_join(mono_umap, meta, by = "cell") %>%
    fix_nam()
  
  ggplot(p_inp, aes(x = UMAP1, y = UMAP2)) +
    geom_point(aes(colour = label_fine, fill = label_fine),
               pch = 21,
               alpha = 0.5) +
    facet_grid(timepoint ~ pool) +
    theme_bw(base_size = 12.5) +
    theme(legend.title = element_text(face = "bold"),
          panel.grid = element_blank(),
          plot.title = element_text(face = "bold"),
          strip.text = ggtext::element_markdown(face = "bold")) +
    labs(colour = "Cell type", fill = "Cell type")
    
}

run_monocyte_analysis <- function(sce) {

  num_cel_per_sam <- read_delim("output/tables/number_of_cells_per_sample.tsv") %>%
    filter(cell_type_manual == "Monocytes" & n > 10) %>%
    mutate(alias = sprintf("%s_%s_%s", pool, timepoint, subject_id))
  
  keep <- num_cel_per_sam %>%
    group_by(pool, subject_id) %>%
    tally() %>%
    ungroup() %>%
    filter(n == 2) %>%
    mutate(subject_id_x_pool = paste0(subject_id, "_", pool)) %>%
    pull(subject_id_x_pool)
  
  cells <- sce %>%
    SummarizedExperiment::colData() %>%
    as.data.frame() %>%
    filter(cell_type_manual == "Monocytes") %>%
    rownames_to_column("cell") %>%
    select(cell, subject_id, timepoint, pool) %>%
    as_tibble() %>%
    filter(paste0(subject_id, "_", pool) %in% keep) %>%
    pull(cell)
  
  sce <- sce[, cells] %>%
    run_singler() %>%
    scater::runUMAP()
  
  meta <- sce@colData %>%
    as.data.frame() %>%
    rownames_to_column("cell") %>%
    as_tibble()
  
  p1 <- viz_tm_signatures(sce, meta)
  p2 <- viz_monocyte_classes(sce)
  p3 <- make_mono_umap(sce, meta)
  
  ggsave("output/plots/monocyte_tm_signatures.png", p1, width = 5, height = 7.5)
  ggsave("output/plots/monocyte_abundances.png", p2, width = 5, height = 5)
  ggsave("output/plots/monocyte_umap.png", p3, width = 7.5, height = 5)
  
}
