library(tidyverse)

setwd("~/Desktop/SB_AZ_vax_single_cell/az_sc_rna_seq")

import_stats <- function(experiment, celltype, xlsx) {
  sheet <- sprintf("%s_%s", experiment, celltype)
  stats <- readxl::read_excel(xlsx, sheet = sheet)
  return(stats)
}

get_log_cpm_goi <- function(out_dir, cell_type, experiment, gois) {
  get_log_cpm(out_dir, cell_type, experiment) %>%
    filter(gene %in% gois) %>%
    pivot_longer(!c(experiment, gene),
                 names_to = "sample_id",
                 values_to = "expr")
}

get_ann <- function(experiment, cell_type, inp_dir, gois = NULL) {
  
  inp_dir <- inp_dir %>%
    str_replace("plots$", "tables")
  
  xlsx <- sprintf("%s/differential_expression_analysis.xlsx", inp_dir)
  
  celltype <- str_to_lower(str_replace_all(cell_type, regex("\\W+"), "_"))
  
  if (experiment == "both") {
    
    experiments <- c("exvivo", "stim") 
    
    stats <- experiments %>%
      purrr::map(function(experiment) import_stats(experiment, celltype, xlsx)) %>%
      bind_rows()
    
  } else {
    
    stats <- import_stats(experiment, celltype, xlsx)
    
  }
  
  if (is.null(gois)) {
    
    dat <- stats %>%
      filter(FDR <= 0.05)
    
  } else {
    
    dat <- stats %>%
      filter(gene %in% gois)
    
  }
  
  dat %>%
    mutate(pool = ifelse(experiment == "stim", "Stimulated", "*Ex vivo*")) %>%
    arrange(PValue) %>%
    arrange(desc(direction)) %>%
    mutate(gene = sprintf("*%s*", gene)) %>%
    mutate(logFC = paste("logFC:", round(logFC, 2))) %>%
    mutate(FDR = paste("q:", scales::scientific(FDR))) %>%
    mutate(timepoint = "Pre-vax") %>%
    select(gene, logFC, FDR, direction, logFC, FDR, timepoint, pool)
  
}

viz_mean_expr <- function(sce,
                          cell_type,
                          ann,
                          experiment = c("stim", "exvivo", "both"),
                          out_dir = "output/plots",
                          order = NULL,
                          title = NULL,
                          ncol = NULL) {
  
  gois <- str_replace_all(ann$gene, "\\*", "")
  
  meta <- get_meta(sce, TRUE)
  
  cells <- meta %>%
    filter(pool %in% experiment) %>%
    pull(cell)
  
  sce <- sce[, cells]
  
  meta <- meta %>%
    select(pool, timepoint, subject_id, sample_id) %>%
    distinct()
  
  if (experiment == "both") {
    pools <- c("exvivo", "stim")
    facets <- vars(pool, gene)
    my_list <- c("*Ex vivo*", "Stimulated")
  } else {
    pools <- experiment
    facets <- vars(gene)
    my_list <- ifelse(experiment == "exvivo", "*Ex vivo*", "Stimulated")
  }
  
  sig <- ann %>%
    filter(pool %in% my_list) %>%
    mutate(q = as.double(gsub(".* ", "", FDR))) %>%
    filter(q <= 0.05) %>%
    pull(gene)
  
  log_cpm <- pools %>%
    purrr::map(function(x) get_log_cpm_goi(out_dir, cell_type, x, gois)) %>%
    bind_rows() %>%
    mutate(gene = sprintf("*%s*", gene)) %>%
    inner_join(meta, by = "sample_id")
  
  ann_y <- log_cpm %>%
    group_by(gene, pool) %>%
    summarise(expr = max(expr) + 0.1 * (max(expr) - min(expr))) %>%
    ungroup()
  
  annotation <- inner_join(ann, ann_y, by = c("gene", "pool")) %>%
    mutate(logFC = ifelse(gene %in% sig, logFC, "")) %>%
    mutate(FDR = ifelse(gene %in% sig, FDR, ""))
  
  # if (is.null(order)) order <- unique(log_cpm$gene)
  # log_cpm$gene <- factor(log_cpm$gene, levels = order)
  # annotation$gene <- factor(annotation$gene, levels = order)
  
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
    scale_y_continuous(expand = expansion(mult = c(0.1, 0.5))) +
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

viz_goi <- function(sce, cell_type = "Monocytes", out_dir = "output/plots", rerun = FALSE) {
  
  filename <- sprintf("%s/curated_degs.png", out_dir)
  
  run <- filename %>%
    file.exists() %>%
    isFALSE()
  
  if (run | rerun) {
    
    dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
    
    anti_inflammatory <- c("F13A", "SAMHD1", "CLIC4",
                           "MSA6A", "CYBB", "EGRI",
                           "NR4A1", "CLEC12A", "IGSF6",
                           "UCP2", "HMOX1", "SLPI",
                           "ACOD1", "LILRB2", "CSF3")
    
    pro_inflammatory <- c("MNDA", "SPN", "CD36",
                          "S1008A", "S100A9", "SLAMF7")
    
    smry <- get_ann("both", cell_type, out_dir) %>%
      filter(direction == "up post-vax") %>%
      mutate(gene = gsub("\\*", "", gene)) %>%
      mutate(category = case_when(
        gene %in% anti_inflammatory ~ "Anti-inflammatory",
        gene %in% pro_inflammatory ~ "Pro-inflammatory",
        !gene %in% c(anti_inflammatory, pro_inflammatory) ~ "Other"
      )) %>%
      select(gene, category) %>%
      distinct() %>%
      group_by(category) %>%
      tally() %>%
      ungroup() %>%
      mutate(perc = 100 * n / sum(n))
    
    p_inp <- smry %>%
      filter(grepl("inflammatory", category))
    
    p <- ggplot(p_inp, aes(x = category, y = perc)) +
      geom_bar(stat = "identity",
               colour = "black",
               fill = "steelblue",
               width = 0.5) +
      geom_text(aes(label = paste0("n=", n)), vjust = -0.25) +
      scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
      theme_classic(base_size = 12.5) +
      theme(axis.title = element_text(face = "bold")) +
      labs(x = "Gene category", y = "Percentage of upregulated genes")
    
    filename <- sprintf("%s/deep_dive_smry.png", out_dir)
    ggsave(filename, p, width = 4, height = 4)
    
    ann_1 <- get_ann("both", cell_type, out_dir, pro_inflammatory)
    
    pro_inf_A <- viz_mean_expr(sce,
                               cell_type,
                               ann_1,
                               "exvivo",
                               out_dir,
                               ncol = 5,
                               title = "*Ex vivo*")
    
    pro_inf_B <- viz_mean_expr(sce,
                               cell_type,
                               ann_1,
                               "stim",
                               out_dir,
                               ncol = 5,
                               title = "Stimulated")
    
    pro_inf <- cowplot::plot_grid(pro_inf_A, pro_inf_B, nrow = 2)
    pro_filename <- sprintf("%s/deep_dive_pro_inf.png", out_dir)
    ggsave(pro_filename, pro_inf, width = 8.75, height = 5)
    
    ann_2 <- get_ann("both", cell_type, out_dir, anti_inflammatory)
    
    ant_inf_A <- viz_mean_expr(sce,
                               cell_type,
                               ann_2,
                               "exvivo",
                               out_dir,
                               ncol = 4,
                               title = "*Ex vivo*")
    
    ant_inf_B <- viz_mean_expr(sce,
                               cell_type,
                               ann_2,
                               "stim",
                               out_dir,
                               ncol = 4,
                               title = "Stimulated")
    
    ant_inf <- cowplot::plot_grid(ant_inf_A, ant_inf_B, nrow = 1, scale = 0.95)
    ant_filename <- sprintf("%s/deep_dive_ant_inf.png", out_dir)
    ggsave(ant_filename, ant_inf, width = 17.5, height = 6.25)
    
  }
}
