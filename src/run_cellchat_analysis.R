list_cell_types <- function(sce, experiment) {
  
  cell_types <- sce$cell_type_manual %>%
    as.character() %>%
    unique()
  
  passed <- c()
  
  for (cell_type in cell_types) {
    
    cells_per_sample <- count_cells_per_sample(cell_type, sce)
    
    ids <- get_subject_ids(experiment, cell_type, sce, cells_per_sample)
    
    n <- length(ids)
    
    if (n >= 2) passed <- c(passed, cell_type)
    
  }
  
  return(passed)
  
}

subset_sce <- function(sce, experiment, stage) {
  
  cell_types <- list_cell_types(sce, experiment)
  
  cells <- sce %>%
    SummarizedExperiment::colData() %>%
    as.data.frame() %>%
    filter(cell_type_manual %in% cell_types & pool == experiment & timepoint == stage) %>%
    rownames()
  
  sce[, cells]
  
}

add_db_slot <- function(x) {
  slot(x, "DB") <- CellChat::CellChatDB.human
  return(x)
}

calc_k <- function(object,
                   slot.name = "netP",
                   pattern = c("outgoing","incoming"),
                   k.range = seq(2, 10),
                   nrun = 3,
                   seed.use = 123,
                   nproc = 4) {
  
  prob <- methods::slot(object, slot.name)$prob
  
  if (pattern == "outgoing") {
    data <- apply(prob, c(1,3), sum)
  } else if (pattern == "incoming") {
    data <- apply(prob, c(2,3), sum)
  }
  
  data <- sweep(data, 2L, apply(data, 2, function(x) max(x, na.rm = TRUE)), '/', check.margin = FALSE) %>%
    .[rowSums(.) != 0 ,]
  
  res <- NMF::nmfEstimateRank(data,
                              range = k.range,
                              method = "lee",
                              nrun = nrun,
                              seed = seed.use,
                              .options = paste0("p", nproc))
  
  scores <- res$measures$cophenetic
  
  threshold <- 0.02 * (max(scores) - min(scores))
  
  n <- 1
  
  for (i in 1:(length(scores) - 1)) {
    
    v <- abs(scores[i + 1] - scores[i])
    
    n <- n + 1
    
    if (v > threshold) {
      
      break
      
    }
  }
  
  return(n)
  
}

cellchat <- function(sce, run_sys_analysis = TRUE, calck = TRUE) {
  
  future::plan("multicore", workers = 4)
  
  cellchat <- CellChat::createCellChat(sce, group.by = "cell_type_manual") %>%
    CellChat::setIdent(ident.use = "cell_type_manual") %>%
    add_db_slot() %>%
    CellChat::subsetData() %>%
    CellChat::identifyOverExpressedGenes() %>%
    CellChat::identifyOverExpressedInteractions() %>%
    CellChat::computeCommunProb() %>%
    CellChat::filterCommunication(min.cells = 10) %>%
    CellChat::computeCommunProbPathway() %>%
    CellChat::aggregateNet()
  
  if (run_sys_analysis) {
    
    if (calck) {
      k1 <- calc_k(cellchat, pattern = "incoming")
      k2 <- calc_k(cellchat, pattern = "outgoing")
    } else {
      k1 <- k2 <- 5
    }
    
    cellchat <- cellchat %>%
      CellChat::netAnalysis_computeCentrality(slot.name = "netP") %>%
      CellChat::identifyCommunicationPatterns(pattern = "incoming", k = k1, heatmap.show = FALSE) %>%
      CellChat::identifyCommunicationPatterns(pattern = "outgoing", k = k2, heatmap.show = FALSE) %>%
      CellChat::computeNetSimilarity(type = "functional") %>%
      CellChat::netEmbedding(type = "functional", umap.method = "uwot") %>%
      CellChat::netClustering(type = "functional", do.parallel = FALSE) %>%
      CellChat::computeNetSimilarity(type = "structural") %>%
      CellChat::netEmbedding(type = "structural", umap.method = "uwot") %>%
      CellChat::netClustering(type = "structural", do.parallel = FALSE)
    
  }
  
  return(cellchat)
  
}

cellchat_comparison <- function(object_1,
                                object_2,
                                object_names = NULL,
                                pos_dataset = NULL) {
  
  object_list <- list("object_1" = object_1, "object_2" = object_2)
  
  if (!is.null(object_names)) {
    if (length(object_names) != 2) {
      stop("provide names for each object")
    } else {
      names(object_list) <- object_names
    }
  }
  
  cellchat <- CellChat::mergeCellChat(object_list, add.names = names(object_list)) %>%
    CellChat::liftCellChat(group.new = levels(.@idents$joint)) %>%
    CellChat::computeNetSimilarityPairwise(type = "functional") %>%
    CellChat::netEmbedding(type = "functional", umap.method = "uwot") %>%
    CellChat::netClustering(type = "functional", do.parallel = FALSE) %>%
    CellChat::computeNetSimilarityPairwise(type = "structural") %>%
    CellChat::netEmbedding(type = "structural", umap.method = "uwot") %>%
    CellChat::netClustering(type = "structural", do.parallel = FALSE) %>%
    CellChat::identifyOverExpressedGenes(pos.dataset = pos_dataset)
  
  return(cellchat)
  
}

run_cellchat <- function(sce, experiment) {
  
  sce_1 <- subset_sce(sce, experiment, "pre")
  sce_2 <- subset_sce(sce, experiment, "post")
  
  cc_1 <- cellchat(sce_1)
  cc_2 <- cellchat(sce_2)
  
  cc_comparison <- cellchat_comparison(cc_1,
                                       cc_2,
                                       object_names = c("Pre-vax", "Post-vax"))
  
  cellchat <- list(
    "cc_1" = cc_1,
    "cc_2" = cc_2,
    "cc_comparison" = cc_comparison
  )
  
  return(cellchat)
  
}

get_title_cc <- function(experiment) {
  
  ifelse(experiment == "stim",
         expression(bold("Stimulated")), 
         expression(bolditalic("Ex vivo")))
  
}

make_network_plot <- function(cc, experiment) {
  
  cellchat <- cc[[experiment]][["cc_comparison"]]
  
  title <- get_title_cc(experiment)
  
  n <- length(unique(slot(cellchat, "meta")$cell_type_manual))
  
  pal <- c("orangered", "midnightblue")
  
  par(xpd = TRUE)
  
  CellChat::netVisual_diffInteraction(cellchat,
                                      color.use = rep("grey", n),
                                      color.edge = pal,
                                      title.name = title,
                                      comparison = c(2, 1),
                                      weight.scale = T,
                                      arrow.size = 0.5)
  
}

make_hmap <- function(cc, experiment, pattern, out_dir) {
  
  suffix <- ifelse(experiment == "exvivo", "ex vivo", "stimulated")
  
  obj_1 <- cc[[experiment]][["cc_1"]]
  obj_2 <- cc[[experiment]][["cc_2"]]
  
  pathways <- union(obj_1@netP$pathways, obj_2@netP$pathways)
  
  p_a <- CellChat::netAnalysis_signalingRole_heatmap(
    obj_1,
    pattern = pattern,
    signaling = pathways,
    title = sprintf("pre-vaccination (%s)", suffix),
    width = 7.5
  )
  
  p_b <- CellChat::netAnalysis_signalingRole_heatmap(
    obj_2,
    pattern = pattern,
    signaling = pathways,
    title = sprintf("post-vaccination (%s)", suffix),
    width = 7.5
  )
  
  sub_dir <- sprintf("%s/signalling_patterns", out_dir)
  
  if (!dir.exists(sub_dir)) dir.create(sub_dir, recursive = TRUE)
  
  filename <- sprintf("%s/%s_%s.png", sub_dir, experiment, pattern)
  
  png(filename, width = 10, height = 5, units = "in", res = 300)
  ComplexHeatmap::draw(p_a + p_b, ht_gap = unit(1, "cm"))
  dev.off()
  
}

make_bubble_plot <- function(cc, experiment) {
  
  suffix <- ifelse(experiment == "exvivo", "*ex vivo*", "stimulated")
  title1 <- sprintf("**Monocytes: outgoing signals (%s)**", suffix)
  title2 <- sprintf("**Monocytes: incoming signals (%s)**", suffix)
  
  p_a <- CellChat::netVisual_bubble(cc[[experiment]][["cc_comparison"]],
                                    sources.use = 4,
                                    targets.use = c(1:3, 5), 
                                    comparison = c(1, 2),
                                    angle.x = 45) +
    theme(plot.title = ggtext::element_markdown()) +
    ggtitle(title1)
  
  p_b <- CellChat::netVisual_bubble(cc[[experiment]][["cc_comparison"]],
                                    sources.use = c(1:3, 5),
                                    targets.use = c(4), 
                                    comparison = c(1, 2),
                                    angle.x = 45) +
    theme(plot.title = ggtext::element_markdown()) +
    ggtitle(title2)
  
  cowplot::plot_grid(p_a, p_b, align = "h")
  
}

viz_info_flow <- function(cc, experiment) {
  
  cellchat <- cc[[experiment]][["cc_comparison"]]
  
  title <- ifelse(experiment == "exvivo", "***Ex vivo***", "**Stimulated**")
  
  p <- CellChat::rankNet(
    cellchat,
    measure = "weight",
    mode = "comparison",
    color.use = c("Pre-vax" = "midnightblue", "Post-vax" = "orangered"),
    stacked = TRUE
  )
  
  p +
    ggtitle(title) +
    theme(plot.title = ggtext::element_markdown(),
          axis.title = element_text(face = "bold"),
          legend.position = "none")
  
}

net_visual_aggregate <- function(obj, pathway, title) {
  
  tryCatch(
    CellChat::netVisual_aggregate(obj,
                                  signaling = pathway,
                                  signaling.name = title,
                                  pt.title = 10,
                                  arrow.size = 0.5),
    error = function(c) plot.new()
  )
  
}

signalling_network_plot <- function(pathway, obj_1, obj_2) {
  
  title_1 <- paste("Pre-vax", pathway)
  title_2 <- paste("Post-vax", pathway)
  
  par(xpd = TRUE)
  
  p1 <- net_visual_aggregate(obj_1, pathway, title_1)
  p2 <- net_visual_aggregate(obj_2, pathway, title_2)
  
  cowplot::plot_grid(p1, p2, scale = 0.9)
  
}

make_signalling_network_plot <- function(cc, experiment, out_dir) {
  
  obj_1 <- cc[[experiment]][["cc_1"]]
  obj_2 <- cc[[experiment]][["cc_2"]]
  
  pathways <- union(obj_1@netP$pathways, obj_2@netP$pathways)
  
  plot_list <- pathways %>%
    purrr::map(function(x) signalling_network_plot(x, obj_1, obj_2))
  
  filename <- sprintf("%s/cell_cell_com_net.%s.pdf", out_dir, experiment)
  
  pdf(filename, width = 12.5, height = 5)
  print(plot_list)
  dev.off()
  
}

run_cellchat_analysis <- function(sce, out_dir = "output", rerun = FALSE) {
  
  sub_dir <- sprintf("%s/plots/cellchat", out_dir)
  
  if (!dir.exists(sub_dir)) dir.create(sub_dir, recursive = TRUE)
  
  cellchat_rds <- sprintf("%s/cellchat.rds", out_dir)
  
  run <- cellchat_rds %>%
    file.exists() %>%
    isFALSE()
  
  if (run | rerun) {
    cellchat_1 <- run_cellchat(sce, experiment = "exvivo")
    cellchat_2 <- run_cellchat(sce, experiment = "stim")
    cc <- list("exvivo" = cellchat_1, "stim" = cellchat_2)
    saveRDS(cc, cellchat_rds)
  } else {
    cc <- readRDS(cellchat_rds)
  }
  
  ## network plot
  p1_a <- make_network_plot(cc, "exvivo")
  p1_b <- make_network_plot(cc, "stim")
  
  p1 <- cowplot::plot_grid(p1_a, p1_b, scale = 0.9)
  
  filename_p1 <- sprintf("%s/diff_interactions.png", sub_dir)
  ggsave(filename_p1, p1, width = 10, height = 5)
  
  ## signalling heat maps
  p2_a <- make_hmap(cc, "exvivo", "incoming", sub_dir)
  p2_b <- make_hmap(cc, "exvivo", "outgoing", sub_dir)
  p2_c <- make_hmap(cc, "stim", "incoming", sub_dir)
  p2_d <- make_hmap(cc, "stim", "outgoing", sub_dir)
  
  images <- list.files(sprintf("%s/signalling_patterns", sub_dir),
                       full.names = TRUE)
  
  filename_p2 <- sprintf("%s/signalling_patterns.pdf", sub_dir)
  
  magick::image_write(magick::image_read(images), format = "pdf", filename_p2)
  
  ## information flow
  p3_a <- viz_info_flow(cc, "exvivo")
  p3_b <- viz_info_flow(cc, "stim")
  
  legend <- cowplot::get_legend(p3_a + theme(legend.position = "bottom"))
  
  p3 <- cowplot::plot_grid(cowplot::plot_grid(p3_a, p3_b),
                           legend,
                           nrow = 2,
                           rel_heights = c(1, 0.15))
  
  filename_p3 <- sprintf("%s/information_flow.png", sub_dir)
  ggsave(filename_p3, p3, width = 7.5, height = 5)
  
  ## bubble plots
  p4_a <- make_bubble_plot(cc, "exvivo")
  p4_b <- make_bubble_plot(cc, "stim")
  
  p4 <- cowplot::plot_grid(p4_a, p4_b, nrow = 2)
  
  filename_p4 <- sprintf("%s/diff_ligand_receptor_pairs.png", sub_dir)
  ggsave(filename_p4, p4, width = 12.5, height = 10)
  
  ## signalling network plots
  make_signalling_network_plot(cc, "exvivo", sub_dir)
  make_signalling_network_plot(cc, "stim", sub_dir)
  
  ## remove intermediary files
  list.files(pattern = "estimationNumCluster") %>%
    purrr::map(function(x) system(sprintf("rm %s", x)))
  
}
