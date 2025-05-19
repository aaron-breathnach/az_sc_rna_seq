library(SignatuR)
data(SignatuR)

sig_m1 <- GetSignature(SignatuR$Hs$Programs$M1_macrophage)
sig_m2 <- GetSignature(SignatuR$Hs$Programs$M2_macrophage)
sig <- c(sig_m1, sig_m2)

viz_tm_signatures <- function(sce) {
  
  res <- sce %>%
    UCell::ScoreSignatures_UCell(features = sig) %>%
    SingleCellExperiment::altExp("UCell") %>%
    SummarizedExperiment::assay() %>%
    t() %>%
    as.data.frame() %>%
    rownames_to_column("cell") %>%
    as_tibble() %>%
    dplyr::rename(M1 = 2, M2 = 3)
  
  sce@colData <- sce@colData %>%
    as.data.frame() %>%
    rownames_to_column("cell") %>%
    as_tibble() %>%
    inner_join(res, by = "cell") %>%
    column_to_rownames("cell") %>%
    S4Vectors::DataFrame()
  
  scater::plotUMAP(sce, colour_by = "M2")
  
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