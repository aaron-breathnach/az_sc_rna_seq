get_gsea_inputs <- function(de, gs_cat = "H", gs_sub = NULL) {
  
  dat <- de %>%
    select(gene, logFC) %>%
    setNames(c("gene_id", "logFC"))
  
  gene_list <- dat$logFC
  names(gene_list) <- dat$gene_id
  gene_list <- sort(gene_list, decreasing = TRUE)
  
  gene_set <- msigdbr::msigdbr(species = "Homo sapiens",
                               category = gs_cat,
                               subcategory = gs_sub) %>%
    dplyr::select(3:6)
  
  output <- list("gene_list" = gene_list, "gene_set" = gene_set)
  
  return(output)
  
}

run_gsea <- function(de) {
  
  gsea_inputs <- get_gsea_inputs(de)
  
  gene_list   <- gsea_inputs$gene_list
  gene_set    <- gsea_inputs$gene_set
  
  clusterProfiler::GSEA(gene_list,
                        TERM2GENE = gene_set[, c(1, 2)],
                        pvalueCutoff = 1) %>%
    slot("result") %>%
    as_tibble()
  
}

gsea_hmap <- function(gsea, gene_set, stats, log_cpm, sample_ids, subtitle = NULL) {
  
  gois <- gsea %>%
    filter(ID == gene_set) %>%
    pull(core_enrichment) %>%
    str_split("/") %>%
    unlist() %>%
    unique()
  
  n <- length(gois)
  
  if (n > 50) {
    
    gois <- stats %>%
      filter(gene %in% gois) %>%
      top_n(50, abs(logFC)) %>%
      pull(gene)
    
  }
    
  gois_log_cpm <- log_cpm[gois, sample_ids] %>%
    as.data.frame() %>%
    rownames_to_column("gene") %>%
    pivot_longer(!gene, names_to = "sample_id", values_to = "expr") %>%
    group_by(gene) %>%
    mutate(z_score = scale(expr))
  
  hclust_inp <- gois_log_cpm %>%
    select(sample_id, gene, z_score) %>%
    pivot_wider(names_from = "gene", values_from = "z_score") %>%
    column_to_rownames("sample_id")
  
  x_ord <- hclust_inp %>%
    dist() %>%
    hclust() %>%
    .$labels
  
  y_ord <- hclust_inp %>%
    t() %>%
    dist() %>%
    hclust() %>%
    .$labels
  
  gois_log_cpm$sample_id <- factor(gois_log_cpm$sample_id, levels = x_ord)
  gois_log_cpm$gene <- factor(gois_log_cpm$gene, levels = y_ord)
  
  ggplot(gois_log_cpm, aes(x = sample_id, y = gene)) +
    geom_tile(aes(fill = z_score), colour = "black") +
    scale_fill_gradient2(low = "blue", mid = "white", high = "red") +
    scale_x_discrete(expand = expansion(mult = c(0, 0))) +
    scale_y_discrete(expand = expansion(mult = c(0, 0)), position = "right") +
    theme_bw(base_size = 12.5) +
    theme(axis.text.y = element_text(face = "italic"),
          axis.text.x = element_text(hjust = 0, angle = 90),
          legend.title = ggtext::element_markdown(),
          axis.title = element_text(face = "bold"),
          plot.title = element_text(face = "bold"),
          plot.subtitle = ggtext::element_markdown()) +
    labs(title = gene_set,
         subtitle = subtitle,
         x = "Sample ID",
         y = "Gene",
         fill = "***z*-score**")
  
}

make_gsea_hmap <- function(gsea, counts, stats, sample_ids, subtitle = NULL) {
  
  sig_gene_sets <- gsea %>%
    filter(p.adjust <= 0.05)
  
  gene_sets <- sig_gene_sets$ID
  
  log_cpm <- log1p(counts / (colSums(counts) / 1e6))
  
  gene_sets %>%
    purrr::map(function(gene_set) gsea_hmap(gsea,
                                            gene_set,
                                            stats,
                                            log_cpm,
                                            sample_ids,
                                            subtitle))
  
}

make_volcano_plot <- function(de) {
  
  if (!is.null(de)) {
    
    cell_type <- unique(de$cell_type)
    
    experiment <- ifelse(unique(de$experiment) == "stim", "Stimulated", "*Ex vivo*")
    
    title <- sprintf("**%s: %s**", experiment, cell_type)
    
    de <- de %>%
      mutate(sig = case_when(FDR <= 0.05 & logFC <= -2 ~ "Pre-vax",
                             FDR <= 0.05 & logFC >= +2 ~ "Post-vax",
                             FDR > 0.05 | abs(logFC) < 2 ~ "N.S."))
    
    ann <- de %>%
      filter(FDR <= 0.05 & abs(logFC) >= 2)
    
    y_intercept <- ann %>%
      filter(PValue == max(PValue)) %>%
      pull(PValue) %>%
      log10() * - 1
    
    pal <- c("N.S." = "grey",
             "Pre-vax" = "midnightblue",
             "Post-vax" = "orangered")
    
    ggplot(de, aes(x = logFC, y = -log10(PValue))) +
      geom_hline(yintercept = y_intercept, colour = "lightgrey", linetype = "dashed") +
      geom_vline(xintercept = c(-2, 2), colour = "lightgrey", linetype = "dashed") +
      geom_point(aes(colour = sig, fill = sig), pch = 21, alpha = 0.75, show.legend = FALSE) +
      ggrepel::geom_text_repel(data = ann,
                               aes(x = logFC, y = -log10(PValue), label = gene),
                               min.segment.length = 1,
                               size = 3,
                               fontface = "italic") +
      theme_classic() +
      theme(axis.title.x = ggtext::element_markdown(),
            axis.title.y = ggtext::element_markdown(),
            plot.title = ggtext::element_markdown(),
            axis.line = element_line(colour = "black"),
            panel.border = element_blank(),
            legend.position = "top",
            legend.title = element_blank(),
            legend.text = ggtext::element_markdown()) +
      scale_colour_manual(values = pal) +
      scale_fill_manual(values = pal) +
      labs(title = title,
           x = "**log<sub>2</sub> fold change**",
           y = "**-log<sub>10</sub>(*p*)**")
    
  }
}

make_boxplot <- function(num_cells) {
  
  if (!is.null(num_cells)) {
    
    cell_type <- unique(num_cells$cell_type_manual)
    experiment <- ifelse(unique(num_cells$pool) == "stim", "Stimulated", "*Ex vivo*")
    title <- sprintf("**%s: %s**", experiment, cell_type)
    
    p_inp <- num_cells %>%
      mutate(timepoint = timepoint %>% 
               recode("pre" = "Pre-vax", "post" = "Post-vax") %>%
               factor(levels = c("Pre-vax", "Post-vax")))
    
    ggplot(p_inp, aes(x = timepoint, y = perc)) +
      geom_line(aes(group = subject_id), colour = "grey") +
      geom_boxplot(fill = NA) +
      geom_point(aes(fill = timepoint), colour = "black", pch = 21, show.legend = FALSE) +
      scale_fill_manual(values = c("midnightblue", "orangered")) +
      theme_classic(base_size = 12.5) +
      theme(plot.title = ggtext::element_markdown(),
            axis.title = element_text(face = "bold"),
            legend.title = element_text(face = "bold")) +
      labs(x = "Time point",
           y = "Percentage of PBMC (%)",
           title = title)
    
  }
}

write_xlsx <- function(combined, filename, type) {
  
  wb <- openxlsx::createWorkbook()
  
  N <- 0
  
  n <- length(combined)
  
  for (i in 1:n) {
    data <- combined[[i]][["tables"]][[type]]
    if (!is.null(data)) {
      N <- N + 1
      sheet_name <- names(combined[i])
      openxlsx::addWorksheet(wb, sheetName = sheet_name)
      if (type == "stats") {
      class(data$gene_card) <- "hyperlink"
      openxlsx::writeData(wb,
                sheet = N,
                data$gene_card,
                startCol = which(colnames(data) == "gene"),
                startRow = 2)
      data <- data[, colnames(data) != "gene_card"]
      }
      openxlsx::writeData(wb, sheet = N, data)
    }
  }
  
  openxlsx::saveWorkbook(wb, filename, overwrite = TRUE)
  
}

aggregate_cells <- function(experiment, cell_type, sce, cells_per_sample, ids) {
  
  sample_ids <- cells_per_sample %>%
    filter(subject_id %in% ids & pool == experiment) %>%
    pull(sample_id) %>%
    unique()
  
  cells <- sce %>%
    SummarizedExperiment::colData() %>%
    as.data.frame() %>%
    filter(sample_id %in% sample_ids & cell_type_manual == cell_type & pool == experiment) %>%
    rownames()
  
  num_cells <- cells_per_sample %>%
    filter(subject_id %in% ids & pool == experiment & cell_type_manual == cell_type)
  
  sce <- sce[, cells]
  
  sce <- scuttle::aggregateAcrossCells(
    sce,
    id = SummarizedExperiment::colData(sce)[ , "sample_id"]
  )
  
  return(sce)
  
}

pseudobulk_analysis <- function(experiment, cell_type, sce, cells_per_sample) {
  
  ids <- get_subject_ids(experiment, cell_type, sce, cells_per_sample)
  
  n <- length(ids)
  
  if (n >= 2) {
    
    sce <- aggregate_cells(experiment, cell_type, sce, cells_per_sample, ids)
    
    counts <- SingleCellExperiment::counts(sce)
    
    samples <- SummarizedExperiment::colData(sce)
    
    dge <- edgeR::DGEList(SingleCellExperiment::counts(sce), samples = SummarizedExperiment::colData(sce))
    
    timepoint <- factor(sce$timepoint, levels = c("pre", "post"))
    subject_id <- sce$subject_id %>% droplevels()
    design <- model.matrix(~ timepoint)
    
    keep <- edgeR::filterByExpr(dge, design)
    
    dge <- edgeR::calcNormFactors(dge)
    
    dge <- edgeR::estimateDisp(dge, design)
    
    fit <- edgeR::glmQLFit(dge, design, robust = TRUE)
    
    cpm <- edgeR::cpm(dge) %>%
      as.data.frame() %>%
      rownames_to_column("gene")
    
    stats <- edgeR::glmQLFTest(fit)
    
    url <- "https://www.genecards.org/cgi-bin/carddisp.pl?gene=%s"
    
    cols <- c("experiment",
              "cell_type",
              "gene",
              "gene_card",
              "direction",
              "logFC",
              "logCPM",
              "F",
              "PValue",
              "FDR")
    
    stats <- stats$table %>%
      rownames_to_column("gene") %>%
      inner_join(cpm, by = "gene") %>%
      filter(!grepl("ENSG", gene)) %>%
      mutate(FDR = p.adjust(PValue, "BH")) %>%
      as_tibble() %>%
      arrange(FDR) %>%
      mutate(experiment = experiment, cell_type = cell_type) %>%
      select(experiment, cell_type, ncol(.), 1:ncol(.) - 1) %>%
      mutate(gene_card = sprintf(url, gene)) %>%
      mutate(direction = case_when(logFC >= 0 & FDR <= 0.05 ~ "up post-vax",
                                   logFC < 00 & FDR <= 0.05 ~ "down post-vax"))
    
    stats_a <- stats %>%
      select(all_of(cols))
    
    stats_b <- stats %>%
      select(-all_of(cols))
    
    stats <- cbind(stats_a, stats_b)
    
    ##################
    ## volcano plot ##
    ##################
    
    volcano_plot <- make_volcano_plot(stats)
    
    ##########
    ## GSEA ##
    ##########
    
    gsea <- run_gsea(stats) %>%
      mutate(experiment = experiment, cell_type = cell_type) %>%
      select(experiment, cell_type, ncol(.), 1:ncol(.) - 1)
    
    prefix <- ifelse(experiment == "stim", "Stimulated", "*Ex vivo*")
    
    subtitle <- paste0(prefix, ": ", cell_type)
    
    gsea_plot_list <- make_gsea_hmap(gsea, counts, stats, sample_ids, subtitle)
    
    ####################################
    ## percentage of cells per sample ##
    ####################################
    
    boxplot <- make_boxplot(num_cells)
    
    ############
    ## output ##
    ############
    
    tables <- list(stats = stats,
                   gsea = gsea,
                   num_cells = num_cells)
    
    plots <- list(boxplot = boxplot,
                  volcano_plot = volcano_plot,
                  gsea_plot_list = gsea_plot_list)
    
    out <- list(tables = tables, plots = plots)
    
  } else {
    
    out <- NULL
    
  }
  
  return(out)
  
}

adt_dep <- function(sce, experiment, cell_type, cells_per_sample) {
  
  adt <- SingleCellExperiment::altExp(sce)
  
  SummarizedExperiment::colData(adt) <- SummarizedExperiment::colData(sce)
  
  ids <- get_subject_ids(experiment, cell_type, adt, cells_per_sample)
  
  n <- length(ids)
  
  if (n >= 2) {
    
    adt <- aggregate_cells(experiment, cell_type, adt, cells_per_sample, ids)
    
    metadata <- get_meta(adt, recode = TRUE) %>%
      select(sample_id, pool, timepoint, subject_id) %>%
      distinct()
    
    cpm <- adt %>%
      SummarizedExperiment::assay("counts") %>%
      edgeR::cpm()
    
    cpm <- cpm[rowSums(cpm) > 0, ]
    
    n <- ncol(cpm) / 2
    
    x <- log2(cpm[, grepl("post", colnames(cpm))] + 1)
    y <- log2(cpm[, grepl("pre", colnames(cpm))] + 1)
    genes_1 <- rownames(cpm)[(rowSums(x > y) == 0) | (rowSums(x > y) == n)]
    genes_2 <- rownames(cpm)[abs((rowMeans(x) - rowMeans(y))) > 0.5]
    genes <- intersect(genes_1, genes_2)
    
    inp <- cpm %>%
      log1p() %>%
      as.data.frame() %>%
      rownames_to_column("gene") %>%
      pivot_longer(!gene, names_to = "sample_id", values_to = "expr") %>%
      inner_join(metadata, by = "sample_id") %>%
      filter(gene %in% genes)
    
    max_y <- inp %>%
      group_by(gene) %>%
      summarise(max_y = max(expr), min_y = min(expr)) %>%
      ungroup() %>%
      mutate(expr = max_y + (0.2 * (max_y - min_y)))
    
    ann <- abs((rowMeans(x) - rowMeans(y))) %>%
      as.data.frame() %>%
      rownames_to_column("gene") %>%
      filter(gene %in% genes) %>%
      dplyr::rename(label = 2) %>%
      mutate(label = sprintf("logFC = %s", round(label, 2))) %>%
      inner_join(max_y, by = "gene")
    
    title <- get_title(experiment, cell_type, "ADTs")
    
    ggplot(inp, aes(x = timepoint, y = expr)) +
      facet_wrap(~gene, scales = "free", ncol = 5) +
      geom_boxplot(outlier.shape = NA) +
      geom_line(aes(group = subject_id), colour = "grey") +
      geom_point(aes(fill = timepoint),
                 pch = 21,
                 colour = "black",
                 show.legend = FALSE) +
      geom_text(data = ann, aes(x = 1.5, y = expr, label = label)) +
      theme_bw(base_size = 12.5) +
      theme(panel.grid = element_blank(),
            plot.title = ggtext::element_markdown(face = "bold"),
            axis.title = element_text(face = "bold"),
            strip.text = element_text(face = "bold")) +
      ggtitle(title) +
      labs(x = "Time point",
           y = "log(CPM)",
           fill = "Time point") +
      scale_fill_manual(values = get_pal()) +
      scale_y_continuous(expand = expansion(mult = c(0.1, 0.175)))
    
  }
}

viz_adt_dep <- function(sce, out_dir = "output/plots", rerun = FALSE) {
  
  cells_per_sample <- get_cells_per_sample(sce)
  
  cell_types <- unique(sce$cell_type_manual)
  
  plot_list_1 <- cell_types %>%
    purrr::map(function(x) adt_dep(sce, "exvivo", x, cells_per_sample))
  
  plot_list_2 <- cell_types %>%
    purrr::map(function(x) adt_dep(sce, "stim", x, cells_per_sample))
  
  filename_1 <- sprintf("%s/differentially_expressed_adts.pdf", out_dir)
  
  pdf(filename_1, width = 10, height = 10)
  print(plot_list_1)
  print(plot_list_2)
  dev.off()
  
  p <- cowplot::plot_grid(plot_list_1[[5]],
                          plot_list_2[[5]],
                          labels = "AUTO",
                          nrow = 2,
                          scale = 0.95)
  
  filename_2 <- sprintf("%s/de_adts_monocytes.png", out_dir)
  ggsave(filename_2, p, width = 8.75, height = 7.5, bg = "white")
  
}

run_pseudobulk_analysis <- function(sce, out_dir = "output", rerun = FALSE) {
  
  out_dir_plots <- sprintf("%s/plots", out_dir)
  out_dir_tables <- sprintf("%s/tables", out_dir)
  directories <- c(out_dir_plots, out_dir_tables)
  purrr::map(directories, function(x) dir.create(path = x, showWarnings = FALSE, recursive = TRUE))
  
  run <- sprintf("%s/differential_expression_analysis.xlsx", out_dir_tables) %>%
    file.exists() %>%
    isFALSE()
  
  if (run | rerun) {
    
    cell_types <- sce$cell_type_manual %>%
      unique() %>%
      as.character()
    
    tmp_cells_per_sample <- purrr::map(cell_types, function(x) count_cells_per_sample(x, sce)) %>%
      bind_rows()
    
    n_cells_per_sample <- tmp_cells_per_sample %>%
      group_by(sample_id) %>%
      summarise(total = sum(n))
    
    cells_per_sample <- tmp_cells_per_sample %>%
      inner_join(n_cells_per_sample, by = "sample_id") %>%
      mutate(perc = 100 * n / total)
    
    suffixes <- cell_types %>%
      str_replace_all(regex("\\W+"), "_") %>%
      str_to_lower()
    
    res_stim <- cell_types %>%
      purrr::map(function(x) pseudobulk_analysis("stim", x, sce, cells_per_sample))
    
    names(res_stim) <- paste0("stim_", suffixes)
    
    res_exvivo <- cell_types %>%
      purrr::map(function(x) pseudobulk_analysis("exvivo", x, sce, cells_per_sample))
    
    names(res_exvivo) <- paste0("exvivo_", suffixes)
    
    combined <- c(res_exvivo, res_stim)
    
    ###################
    ## volcano plots ##
    ###################
    
    n <- length(combined)
    
    plot_list_1 <- purrr::map(1:n, function(x) combined[[x]]$plots$volcano_plot)
    plot_list_1 <- plot_list_1[lengths(plot_list_1) != 0]
    
    p1 <- cowplot::plot_grid(plotlist = plot_list_1, scale = 0.95, ncol = 5)
    filename_1 <- sprintf("%s/volcano.png", out_dir_plots)
    ggsave(filename_1, p1, height = 7.5, width = 20)
    
    ##############
    ## boxplots ##
    ##############
    
    plot_list_2 <- purrr::map(1:n, function(x) combined[[x]]$plots$boxplot)
    plot_list_2 <- plot_list_2[lengths(plot_list_2) != 0]
    
    p2 <- cowplot::plot_grid(plotlist = plot_list_2, scale = 0.95, ncol = 5) 
    filename_2 <- sprintf("%s/boxplot.png", out_dir_plots)
    ggsave(filename_2, p2, height = 7.5, width = 20)
    
    ###################
    ## combined plot ##
    ###################
    
    plot_list_3 <- purrr::map(1:n, function(x) combined[[x]]$plots$gsea_plot_list)
    
    filename_3 <- sprintf("%s/gsea_hmap.pdf", out_dir_plots)
    pdf(filename_3, height = 8.75, width = 5)
    print(plot_list_3)
    dev.off()
    
    ############
    ## tables ##
    ############
    
    tab_1 <- sprintf("%s/differential_expression_analysis.xlsx", out_dir_tables)
    write_xlsx(combined, tab_1, "stats")
    
    tab_2 <- sprintf("%s/gsea.xlsx", out_dir_tables)
    write_xlsx(combined, tab_2, "gsea")
    
    tab_3 <- sprintf("%s/number_of_cells_per_sample.xlsx", out_dir_tables)
    write_xlsx(combined, tab_3, "num_cells")
    
  }
}

smell_test <- function(out_dir = "output/plots", experiment, cell_type) {
  
  celltype <- cell_type %>%
    str_replace_all(regex("\\W+"), "_") %>%
    str_to_lower()
  
  sheet <- sprintf("%s_%s", experiment, celltype)
  
  inp_dir <- gsub("plots$", "tables", out_dir)
  
  xlsx <- sprintf("%s/differential_expression_analysis.xlsx", inp_dir)
  
  dat <- readxl::read_xlsx(xlsx, sheet = sheet)
  
  n <- ncol(dat)
  
  cpm <- dat %>%
    select(gene, 10:n) %>%
    column_to_rownames("gene")
  
  post <- cpm %>%
    colnames() %>%
    purrr::map(function(x) if (grepl("post", x)) x) %>%
    unlist()
  
  pre <- cpm %>%
    colnames() %>%
    purrr::map(function(x) if (grepl("pre", x)) x) %>%
    unlist()
  
  cpm_1 <- cpm[, pre]
  cpm_2 <- cpm[, post]
  x <- rowSums(cpm_1 > cpm_2) == 0 & rowSums(cpm_1 < cpm_2) == 2
  y <- rowSums(cpm_1 < cpm_2) == 0 & rowSums(cpm_1 > cpm_2) == 2
  genes <- unique(c(rownames(cpm)[x], rownames(cpm)[y]))
  
  sig <- dat %>%
    filter(abs(logFC) > 2 & FDR <= 0.05) %>%
    filter(gene %in% genes)
  
  return(sig)
  
}
