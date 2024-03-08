olink_stats <- function(dat, metadata, out_dir = "output") {
  
  outdir <- sprintf("%s/plots/olink", out_dir)
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  
  pal <- c("T1" = "#1B9E77", "T2" = "#D95F02", "T3" = "#7570B3")
  
  subject_ids <- metadata %>%
    group_by(orig_code) %>%
    tally() %>%
    filter(n == 3) %>%
    pull(orig_code)
  
  df <- dat %>%
    filter(orig_code %in% subject_ids)
  
  res <- OlinkAnalyze::olink_lmer_posthoc(
    df = df,
    variable = "timepoint",
    random = "orig_code",
    effect = "timepoint"
  )
  
  filename_t1 <- sprintf("%s/tables/olink_lmer.tsv", out_dir)
  write_tsv(res, filename_t1)
  
  assays <- res %>%
    filter(Adjusted_pval <= 0.05) %>%
    pull(Assay)
  
  p_inp <- df %>%
    filter(Assay %in% assays)
  
  npx <- p_inp %>%
    filter(Assay %in% assays) %>%
    group_by(Assay) %>%
    summarise(max_npx = max(NPX), min_npx = min(NPX), delta = max_npx - min_npx) %>%
    ungroup()
  
  ann <- res %>%
    filter(Assay %in% assays) %>%
    select(Assay, contrast, Adjusted_pval) %>%
    mutate(x_pos = case_when(contrast == "T1 - T2" ~ 1.5,
                             contrast == "T1 - T3" ~ 2.0,
                             contrast == "T2 - T3" ~ 2.5)) %>%
    inner_join(npx, by = "Assay") %>%
    mutate(`.y.` = "NPX") %>%
    mutate(group1 = gsub(" .*", "", contrast)) %>%
    mutate(group2 = gsub(".* ", "", contrast)) %>%
    mutate(p = NA) %>%
    dplyr::rename(p.adj = Adjusted_pval) %>%
    mutate(p.format = scales::scientific(p.adj)) %>%
    rstatix::add_significance(p.col = "p.adj", output.col = "p.signif") %>%
    mutate(method = "lmer_posthoc") %>%
    mutate(y.position = case_when(
      contrast == "T1 - T2" ~ max_npx + (0.25 * delta),
      contrast == "T1 - T3" ~ max_npx + (0.75 * delta),
      contrast == "T2 - T3" ~ max_npx + (0.50 * delta),
    )) %>%
    select(Assay, .y., group1, group2, p, p.adj, p.format, p.signif, method, y.position) 
  
  p1 <- ggplot(p_inp, aes(x = timepoint, y = NPX)) +
    facet_wrap(~Assay, scales = "free_y") +
    geom_line(aes(group = orig_code), colour = "grey") +
    geom_boxplot(fill = NA, outlier.shape = NA) +
    geom_point(aes(fill = timepoint), pch = 21, show.legend = FALSE) +
    theme_bw() +
    theme(panel.grid = element_blank(),
          strip.text = element_text(face = "bold"),
          axis.title = element_text(face = "bold")) +
    labs(x = "Time point") +
    ggpubr::stat_pvalue_manual(data = ann, label = "p.signif") +
    scale_y_continuous(expand = expansion(mult = c(0.1, 0.15))) +
    scale_fill_manual(values = pal)
  
  filename_p1 <- sprintf("%s/de_assays_boxplot.png", outdir)
  
  ggsave(filename_p1, p1, width = 12.5, height = 12.5)
  
  mean_expr <- df %>%
    filter(Assay %in% assays) %>%
    group_by(Assay, timepoint) %>%
    summarise(NPX = mean(NPX)) %>%
    ungroup() %>%
    pivot_wider(names_from = "timepoint", values_from = "NPX") %>%
    column_to_rownames("Assay")
  
  filename_p2 <- sprintf("%s/de_assays_heatmap.png", outdir)
  
  pheatmap::pheatmap(mean_expr,
                     cellwidth = 25,
                     cellheight = 10,
                     scale = "row",
                     filename = filename_p2)
  
  tmp <- OlinkAnalyze::olink_pca_plot(df)
  pca_inp <- tmp[[1]][[1]] %>%
    inner_join(metadata, by = "SampleID")
  
  xlab <- tmp[[1]][[9]]$x
  ylab <- tmp[[1]][[9]]$y
  
  p3 <- ggplot(pca_inp, aes(PCX, PCY)) +
    geom_point(aes(colour = timepoint, shape = orig_code), size = 3) +
    theme_bw(base_size = 12.5) +
    labs(x = xlab, y = ylab, colour = "Time point", shape = "Subject ID") +
    theme(axis.title = element_text(face = "bold"),
          legend.title = element_text(face = "bold"),
          panel.grid = element_blank()) +
    scale_colour_manual(values = pal)
  
  filename_p3 <- sprintf("%s/pca.png", outdir)
  
  ggsave(filename_p3, p3, width = 5, height = 4)
  
}

run_olink_stats <- function(xlsx, out_dir = "output", rerun = FALSE) {
  
  filename <- sprintf("%s/tables/olink_lmer.tsv", out_dir)
  
  run <- filename %>%
    file.exists() %>%
    isFALSE()
  
  if (run | rerun) {
    
    cols <-  c("SampleID",
               "Index",
               "OlinkID",
               "UniProt",
               "Assay",
               "MissingFreq",
               "Panel",
               "Panel_Version",
               "PlateID",
               "QC_Warning",
               "LOD",
               "NPX")   
    
    metadata <- readxl::read_xlsx(xlsx) %>%
      mutate(timepoint = factor(timepoint, levels = c("T1", "T2", "T3")))
    
    dat <- readxl::read_xlsx(xlsx,
                             sheet = 2) %>%
      select(any_of(cols)) %>%
      filter(!grepl("control", Assay)) %>%
      inner_join(metadata, by = "SampleID")
    
    excl <- dat %>%
      group_by(Assay) %>%
      filter(all(QC_Warning == "EXCLUDED")) %>%
      pull(Assay) %>%
      unique()
    
    dat <- dat %>%
      filter(!Assay %in% excl)
    
    olink_stats(dat, metadata, out_dir)
    
  }
}
