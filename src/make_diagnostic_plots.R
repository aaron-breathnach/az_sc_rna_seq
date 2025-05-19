plot_cells_per_sample <- function(cell_type, sce) {
  
  cells_per_sample <- get_cells_per_sample(sce) %>%
    filter(cell_type_manual == cell_type) %>%
    mutate(pool = recode(pool, "exvivo" = "*Ex vivo*",
                         "stim" = "Stimulated")) %>%
    mutate(timepoint = timepoint %>%
             recode("pre" = "Pre-vax", "post" = "Post-vax") %>%
             factor(levels = c("Pre-vax", "Post-vax"))) %>%
    rownames_to_column("cell") %>%
    as_tibble()
  
  ggplot(cells_per_sample, aes(x = subject_id, y = n)) +
    facet_grid(~pool) +
    geom_bar(aes(fill = timepoint),
             colour = "black",
             stat = "identity",
             position = position_dodge2(preserve = "single", padding = 0)) +
    geom_text(aes(label = scales::comma(n), group = timepoint),
              position = position_dodge(width = 0.9),
              vjust = -0.25) +
    theme_bw(base_size = 12.5) +
    theme(panel.grid = element_blank(),
          strip.text = ggtext::element_markdown(face = "bold"),
          axis.title = element_text(face = "bold"),
          legend.title = element_text(face = "bold")) +
    scale_y_continuous(labels = scales::comma, expand = expansion(mult = c(0, 0.15))) +
    labs(x = "Subject ID",
         y = sprintf("%s per sample", cell_type),
         fill = "Time point") +
    scale_fill_manual(values = get_pal())
  
}

viz_cells_per_sample <- function(sce, out_dir = "output/plots", rerun = FALSE) {
  
  filename <- sprintf("%s/cells_per_sample.png", out_dir)
  
  run <- filename %>%
    file.exists() %>%
    isFALSE()
  
  if (run | rerun) {
    
    meta <- get_meta(sce, TRUE)
    
    cells_per_sample <- meta %>%
      group_by(pool, timepoint, subject_id, sample_id) %>%
      tally() %>%
      ungroup()
    
    p1 <- ggplot(cells_per_sample, aes(x = timepoint, y = n)) +
      facet_grid(~pool) +
      geom_boxplot(outlier.shape = NA, fill = NA) +
      geom_jitter(aes(fill = subject_id),
                  width = 0.25,
                  pch = 21,
                  colour = "black") +
      theme_bw(base_size = 12.5) +
      theme(panel.grid = element_blank(),
            strip.text = ggtext::element_markdown(face = "bold"),
            axis.title = element_text(face = "bold"),
            legend.title = element_text(face = "bold")) +
      scale_y_continuous(labels = scales::comma) +
      labs(x = "Time point", y = "Cells per sample", fill = "Subject ID") +
      scale_fill_manual(values = wesanderson::wes_palette("Chevalier1"))
    
    p2 <- ggplot(cells_per_sample, aes(x = subject_id, y = n)) +
      facet_grid(~pool) +
      geom_bar(aes(fill = timepoint),
               stat = "identity",
               position = "dodge",
               colour = "black") +
      theme_bw(base_size = 12.5) +
      theme(strip.text = ggtext::element_markdown(face = "bold"),
            panel.grid = element_blank(),
            axis.title = element_text(face = "bold"),
            legend.title = element_text(face = "bold")) +
      scale_y_continuous(expand = expansion(mult = c(0, 0.1)),
                         labels = scales::comma) +
      geom_text(aes(group = timepoint, label = scales::comma(n)),
                position = position_dodge(width = 0.9),
                vjust = -1/3) +
      labs(x = "Subject ID", y = "Cells per sample", fill = "Time point") +
      scale_fill_manual(values = get_pal())
    
    monocytes_per_sample <- meta %>%
      filter(cell_type_manual == "Monocytes") %>%
      group_by(pool, timepoint, subject_id, sample_id) %>%
      tally() %>%
      ungroup()
    
    p3 <- ggplot(monocytes_per_sample, aes(x = subject_id, y = n)) +
      facet_grid(~pool) +
      geom_bar(aes(fill = timepoint),
               colour = "black",
               stat = "identity",
               position = "dodge") +
      geom_text(aes(label = n, group = timepoint),
                position = position_dodge(width = 0.9),
                vjust = -0.25) +
      theme_bw(base_size = 12.5) +
      theme(panel.grid = element_blank(),
            strip.text = ggtext::element_markdown(face = "bold"),
            axis.title = element_text(face = "bold"),
            legend.title = element_text(face = "bold")) +
      scale_y_continuous(labels = scales::comma, expand = expansion(mult = c(0, 0.15))) +
      labs(x = "Subject ID",
           y = "Monocytes per sample",
           fill = "Time point") +
      scale_fill_manual(values = get_pal())
    
    par(mar = c(1, 1, 1, 1))
    
    a <- cowplot::plot_grid(plot.new(), p1, plot.new(),
                            labels = c("", "A", ""),
                            nrow = 3,
                            rel_heights = c(1, 2, 1))
    
    b <- cowplot::plot_grid(p2, p3, labels = c("B", "C"), nrow = 2, scale = 0.95)
    
    p <- cowplot::plot_grid(a, b, nrow = 1, rel_widths = c(1, 1.5))
    
    ggsave(filename, p, width = 17.5, height = 7.5, bg = "white")
    
  }
}

viz_cell_types_per_sample <- function(sce, out_dir = "output/plots", rerun = FALSE) {
  
  filename <- sprintf("%s/cell_type_per_sample.pdf", out_dir)
  
  run <- filename %>%
    file.exists() %>%
    isFALSE()
  
  if (run | rerun) {
    
    cell_types <- unique(sce$cell_type_manual)
    
    plot_list <- purrr::map(cell_types, function(x) plot_cells_per_sample(x, sce))
    
    filename <- sprintf("%s/cell_type_per_sample.pdf", out_dir)
    
    pdf(filename, width = 7.5, height = 4)
    print(plot_list)
    dev.off()
    
  }
}

viz_adt_expression_per_cluster <- function(sce, out_dir = "output/plots", rerun = FALSE) {
  
  filename <- sprintf("%s/adt_expression_per_cluster.png", out_dir)
  
  run <- filename %>%
    file.exists() %>%
    isFALSE()
  
  if (run | rerun) {
    
    adt <- SingleCellExperiment::altExp(sce)
    clusters_adt <- adt$cluster_adt
    
    hvg <- scran::modelGeneVar(adt) %>%
      scran::getTopHVGs()
    
    se_averaged <- scuttle::sumCountsAcrossCells(adt,
                                                 adt$cluster_adt,
                                                 subset.row = hvg,
                                                 exprs_values = "logcounts",
                                                 average = TRUE)
    
    averaged <- SummarizedExperiment::assay(se_averaged)
    
    filename <- sprintf("%s/adt_expression_per_cluster.png", out_dir)
    
    pheatmap::pheatmap(averaged - rowMeans(averaged),
                       breaks = seq(-3, 3, length.out = 101),
                       cellwidth = 15,
                       cellheight = 15,
                       filename = filename)
    
  }
}

viz_pct_mt <- function(sce, out_dir = "output/plots", rerun = FALSE) {
  
  filename <- sprintf("%s/pct_mito.png", out_dir)
  
  run <- filename %>%
    file.exists() %>%
    isFALSE()
  
  if (run | rerun) {
    
    qc <- calc_qc_metrics(sce)
    
    sce$pct_mt <- qc$subsets_mt_percent
    
    p_inp <- get_meta(sce, recode = TRUE) %>%
      select(cell, subject_id, timepoint, pool, pct_mt)
    
    p <- ggplot(p_inp, aes(x = timepoint, y = pct_mt)) +
      facet_grid(pool ~ subject_id, scales = "free") +
      geom_jitter(aes(fill = timepoint),
                  colour = "white",
                  pch = 21,
                  alpha = 0.25,
                  show.legend = FALSE) +
      geom_violin(aes(fill = timepoint), alpha = 0.5) +
      geom_boxplot(fill = "white",
                   outlier.shape = NA,
                   width = 0.1,
                   show.legend = FALSE) +
      scale_fill_manual(values = get_pal()) +
      theme_bw() +
      theme(panel.grid = element_blank(),
            strip.text = element_text(face = "bold"),
            strip.text.y = ggtext::element_markdown(face = "bold"),
            axis.title = element_text(face = "bold"),
            legend.title = element_text(face = "bold")) +
      labs(x = "Subject ID", y = "Percent mito per cell", fill = "Time point")
    
    ggsave(filename, p, width = 7.5, height = 5)
    
  }
}

make_umap_plots <- function(sce, out_dir = "output/plots", rerun = FALSE) {
  
  files <- c("markers", "clusters", "cell_type")
  
  run <- files %>%
    purrr::map(function(x) sprintf("%s/umap_%s.png", out_dir, x) %>% file.exists()) %>%
    unlist() %>%
    all() %>%
    isFALSE()
  
  if (run | rerun) {
    
    genes <- c("CD4", "CD8", "CD94", "CXCR5", "CD14")
    
    markers <- SingleCellExperiment::altExp(sce) %>%
      rownames() %>%
      purrr::map(function(x) if (gsub("\\:.*", "", x) %in% genes) return(x)) %>%
      unlist()
    
    p1 <- Nebulosa::plot_density(SingleCellExperiment::altExp(sce), markers)

    file_1 <- sprintf("%s/umap_markers.png", out_dir)
    ggsave(file_1, p1, width = 10, height = 5)

    meta <- get_meta(sce, TRUE)
    
    coord <- sce %>%
      SingleCellExperiment::altExp() %>%
      SingleCellExperiment::reducedDim("UMAP", withDimnames = TRUE) %>%
      as.data.frame() %>%
      rownames_to_column("cell") %>%
      dplyr::rename("UMAP1" = 2, "UMAP2" = 3) %>%
      as_tibble() %>%
      inner_join(meta, by = "cell") %>%
      arrange(cluster_adt)
    
    ann_1 <- coord %>%
      group_by(cluster_adt) %>%
      summarise(UMAP1 = mean(UMAP1), UMAP2 = mean(UMAP2)) %>%
      ungroup() %>%
      arrange(cluster_adt)
    
    p2 <- ggplot(coord, aes(x = UMAP1, y = UMAP2)) +
      geom_point(aes(colour = str_pad(cluster_adt, 2, pad = "0"))) +
      theme_classic() +
      geom_text(data = ann_1, aes(x = UMAP1, y = UMAP2, label = cluster_adt)) +
      labs(colour = "Cluster ID")
    
    file_2 <- sprintf("%s/umap_clusters.png", out_dir)
    ggsave(file_2, p2, width = 5, height = 5)
    
    ann_2 <- coord %>%
      group_by(cell_type_manual) %>%
      summarise(UMAP1 = mean(UMAP1), UMAP2 = mean(UMAP2)) %>%
      ungroup()
    
    p3 <- ggplot(coord, aes(x = UMAP1, y = UMAP2)) +
      geom_point(aes(colour = cell_type_manual)) +
      theme_classic() +
      ggrepel::geom_text_repel(data = ann_2,
                               aes(x = UMAP1,
                                   y = UMAP2,
                                   label = cell_type_manual,
                                   colour = cell_type_manual),
                               show.legend = FALSE,
                               bg.color = "black",
                               size = 4,
                               seed = 123) +
      labs(colour = "Predicted cell type") +
      scale_colour_brewer(palette = "Spectral")
    
    file_3 <- sprintf("%s/umap_cell_type.png", out_dir)
    ggsave(file_3, p3, width = 5, height = 5)
    
  }
}

get_log_cpm <- function(out_dir, cell_type, experiment) {
  directory <- gsub("plots$", "tables", out_dir)
  filename <- sprintf("%s/differential_expression_analysis.xlsx", directory)
  celltype <- str_to_lower(str_replace_all(cell_type, regex("\\W+"), "_"))
  sheet <- sprintf("%s_%s", experiment, celltype)
  xlsx <- readxl::read_excel(filename, sheet = sheet)
  n <- ncol(xlsx)
  xlsx %>%
    select(experiment, gene, 10:n) %>%
    mutate_if(is.numeric, function(x) log1p(x))
}

viz_mean_expr <- function(sce,
                          cell_type,
                          facets,
                          ann,
                          out_dir = "output/plots",
                          experiment = NULL,
                          order = NULL,
                          title = NULL,
                          ncol = NULL) {
  
  gois <- str_replace_all(ann$gene, "\\*", "")
  
  meta <- get_meta(sce, TRUE) %>%
    select(pool, timepoint, subject_id, sample_id) %>%
    distinct()
  
  if (is.null(experiment)) experiment <- c("exvivo", "stim")
  
  log_cpm <- purrr::map(experiment, \(x) get_log_cpm(out_dir, cell_type, x) %>%
                          filter(gene %in% gois) %>%
                          pivot_longer(!c(experiment, gene), names_to = "sample_id", values_to = "expr")) %>%
    bind_rows() %>%
    mutate(gene = sprintf("*%s*", gene)) %>%
    inner_join(meta, by = "sample_id")
  
  ann_y <- log_cpm %>%
    group_by(gene, pool) %>%
    summarise(expr = max(expr) + 0.1 * (max(expr) - min(expr))) %>%
    ungroup()
  
  annotation <- inner_join(ann, ann_y, by = c("gene", "pool"))
  
  if (is.null(order)) order <- unique(log_cpm$gene)
  log_cpm$gene <- factor(log_cpm$gene, levels = order)
  annotation$gene <- factor(annotation$gene, levels = order)
  
  ggplot(log_cpm, aes(x = timepoint, y = expr)) +
    facet_wrap(facets, scales = "free_y", ncol = ncol) +
    geom_boxplot(outlier.shape = NA) +
    geom_point(aes(fill = timepoint),
               colour = "black",
               pch = 21,
               show.legend = FALSE) +
    geom_line(aes(group = subject_id), colour = "grey") +
    geom_text(data = annotation,
              aes(x = timepoint, y = expr, label = logFC),
              hjust = 0.25,
              vjust = 0) +
    geom_text(data = annotation,
              aes(x = timepoint, y = expr, label = FDR),
              hjust = 0.25,
              vjust = -1.5) +
    scale_y_continuous(expand = expansion(mult = c(0.1, 0.25))) +
    scale_fill_manual(values = get_pal()) +
    theme_bw(base_size = 12.5) +
    theme(panel.grid = element_blank(),
          strip.text.x = ggtext::element_markdown(face = "bold"),
          plot.title = ggtext::element_markdown(face = "bold"),
          axis.title = element_text(face = "bold"),
          legend.title = element_text(face = "bold")) +
    ggtitle(title) +
    labs(x = "Time point", y = "Mean log(CPM)")
  
}

get_ann <- function(experiment, cell_type, inp_dir, gois = NULL) {
  
  inp_dir <- inp_dir %>%
    str_replace("plots$", "tables")
  
  xlsx <- sprintf("%s/differential_expression_analysis.xlsx", inp_dir)
  
  celltype <- str_to_lower(str_replace_all(cell_type, regex("\\W+"), "_"))
  
  sheet <- sprintf("%s_%s", experiment, celltype)
  
  stats <- readxl::read_excel(xlsx, sheet = sheet)
  
  if (is.null(gois)) {
    
    dat <- stats %>%
      filter(FDR <= 0.05 & abs(logFC) >= 2) %>%
      top_n(-20, PValue)
    
  } else {
    
    dat <- stats %>%
      filter(gene %in% gois)
    
  }
  
  experiment <- ifelse(experiment == "stim", "Stimulated", "*Ex vivo*")
  
  dat %>%
    arrange(PValue) %>%
    arrange(desc(direction)) %>%
    select(gene, logFC, FDR, direction) %>%
    mutate(gene = sprintf("*%s*", gene)) %>%
    mutate(logFC = paste("logFC:", round(logFC, 2))) %>%
    mutate(FDR = paste("q:", scales::scientific(FDR))) %>%
    mutate(timepoint = "Pre-vax") %>%
    mutate(pool = experiment)
    
}

viz_goi <- function(sce, cell_type, out_dir = "output/plots", rerun = FALSE) {
  
  filename <- sprintf("%s/genes_of_interest.png", out_dir)
  
  run <- filename %>%
    file.exists() %>%
    isFALSE()
  
  if (run | rerun) {
    
    dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
    
    gois <- c(paste0("CXCL", 9:10), "IL1B", "IL6", "TNF", "IFNG", "HLA-DRA", "CD40")
    
    ann_a <- get_ann("stim", cell_type, out_dir, gois) %>%
      mutate(pool = "Stimulated")
    
    ann_b <- get_ann("exvivo", cell_type, out_dir, gois) %>%
      mutate(pool = "*Ex vivo*")
    
    ann <- bind_rows(ann_a, ann_b)
    
    p <- viz_mean_expr(sce, cell_type, vars(pool, gene), ann, out_dir, ncol = 7)
    
    ggsave(filename, p, width = 12.5, height = 5)
    
  }
}

viz_degs <- function(sce, experiment, cell_type, out_dir = "output/plots", rerun = FALSE) {
  
  title <- get_title(experiment, cell_type, "genes")
  
  ann <- get_ann(experiment, cell_type, out_dir)
  
  order <- ann$gene
  
  viz_mean_expr(sce,
                cell_type,
                vars(gene),
                ann,
                out_dir,
                experiment,
                order = order,
                title = title)
  
}

monocyte_degs <- function(sce, out_dir = "output/plots", rerun = FALSE) {
  
  filename <- sprintf("%s/monocyte_degs.png", out_dir)
  
  run <- filename %>%
    file.exists() %>%
    isFALSE()
  
  if (run | rerun) {
    
    experiments <- c("exvivo", "stim")
    
    plot_list <- experiments %>%
      purrr::map(function(experiment) viz_degs(sce, experiment, "Monocytes", out_dir, rerun))
    
    p <- cowplot::plot_grid(plotlist = plot_list,
                            nrow = 2,
                            scale = 0.9,
                            labels = "AUTO")
    
    ggsave(filename, p, width = 12.5, height = 23.75, bg = "white")
    
  }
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

make_relab_boxplot <- function(out_dir = "output/plots", rerun = FALSE) {
  
  outdir <- out_dir %>%
    str_split("/") %>%
    unlist() %>%
    head(-1) %>%
    tail(1)
  
  filename <- sprintf("%s/plots/cell_type_relab.png", outdir)
  
  run <- filename %>%
    file.exists() %>%
    isFALSE()
  
  if (run | rerun) {
    
    xlsx <- sprintf("%s/tables/number_of_cells_per_sample.xlsx", outdir)
    
    n <- length(readxl::excel_sheets(xlsx))
    
    dat <- 1:n %>%
      purrr::map(function(x) readxl::read_excel(xlsx, sheet = x)) %>%
      bind_rows() %>%
      mutate(timepoint = timepoint %>%
               recode("pre" = "Pre-vax", "post" = "Post-vax") %>%
               factor(levels = c("Pre-vax", "Post-vax"))) %>%
      mutate(experiment = ifelse(pool == "exvivo", "*Ex vivo*", "Stimulated")) %>%
      mutate(facet = sprintf("**%s: %s**", experiment, cell_type_manual))
    
    ann <- dat %>%
      group_by(facet) %>%
      rstatix::wilcox_test(perc ~ timepoint, paired = TRUE) %>%
      rstatix::add_y_position() %>%
      mutate(p = sprintf("p=%s", p))
    
    p <- ggplot(dat, aes(x = timepoint, y = perc)) +
      facet_wrap(~facet, scales = "free", nrow = 2) +
      geom_boxplot(outlier.shape = NA) +
      geom_line(aes(group = subject_id), colour = "grey") +
      geom_point(aes(fill = timepoint), pch = 21, show.legend = FALSE) +
      geom_text(data = ann,
                aes(x = 1.5, y = y.position, label = p)) +
      theme_bw(base_size = 12.5) +
      theme(panel.grid = element_blank(),
            strip.text = ggtext::element_markdown(),
            axis.title = element_text(face = "bold")) +
      labs(x = "Time point", y = "Percentage of PBMC (%)") +
      scale_fill_manual(values = get_pal())
    
    ggsave(filename, p, width = 11.25, height = 5)
    
  }
}

make_diagnostic_plots <- function(sce, out_dir = "output/plots", rerun) {
  viz_cell_types_per_sample(sce, out_dir, rerun)
  viz_goi(sce, "Monocytes", out_dir, rerun)
  monocyte_degs(sce, out_dir, rerun)
  viz_adt_dep(sce, out_dir, rerun)
  viz_adt_expression_per_cluster(sce, out_dir, rerun)
  make_umap_plots(sce, out_dir, rerun)
  viz_pct_mt(sce, out_dir, rerun)
  make_relab_boxplot(out_dir, rerun)
}
