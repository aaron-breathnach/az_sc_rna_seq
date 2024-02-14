run_qc_adt <- function(sce) {
  
  ## this function is based on code from the OSCA 3.12 tutorial
  ## https://bioconductor.org/books/3.12/OSCA/integrating-with-protein-abundance.html
  
  stats <- sce %>%
    SingleCellExperiment::altExp() %>%
    scuttle::perCellQCMetrics()
  
  n_non_zero <- sce %>%
    SingleCellExperiment::altExp() %>%
    BiocGenerics::counts() %>%
    MatrixGenerics::rowAlls(value = 0L) %>%
    purrr::map(function(x) isFALSE(x)) %>%
    unlist() %>%
    sum()
  
  keep <- stats$detected >= n_non_zero / 2
  
  cells <- tibble(cell = 1:ncol(sce), keep = keep) %>%
    filter(keep) %>%
    pull(cell)
  
  return(cells)
  
}

calc_qc_metrics <- function(sce) {
  
  mito_genes <- annotables::grch38 %>%
    filter(chr == "MT") %>%
    pull(symbol)
  
  is_mito <- rownames(sce) %in% mito_genes
  
  names(is_mito) <- rownames(sce)
  
  qc_metrics <- scuttle::perCellQCMetrics(sce, subsets = list(mt = is_mito))
  
  return(qc_metrics)
  
}

run_qc_rna <- function(sce) {
  
  qc_metrics <- calc_qc_metrics(sce)
  
  qc <- scuttle::perCellQCFilters(qc_metrics, sub.fields = c("subsets_mt_percent"))
  
  keep <- qc %>%
    as.data.frame() %>%
    mutate(keep = !discard) %>%
    pull(keep)
  
  cells <- tibble(cell = 1:ncol(sce), keep = keep) %>%
    filter(keep) %>%
    pull(cell)
  
  return(cells)
  
}

run_qc <- function(sce) {
  
  cells_adt <- run_qc_adt(sce)
  cells_rna <- run_qc_rna(sce)
  keep <- intersect(cells_adt, cells_rna)
  
  sce <- sce[, keep]
  
  return(sce)
  
}

normalise_adt_dat <- function(sce) {
  
  adt <- sce %>%
    SingleCellExperiment::altExp()
  
  metadata <- SummarizedExperiment::colData(sce)[ , -1]
  
  SummarizedExperiment::colData(adt) <- metadata
  
  rownames(adt) <- rownames(adt) %>%
    str_replace("\\|.*", "")
  
  baseline <- adt %>%
    SingleCellExperiment::counts() %>%
    DropletUtils::inferAmbience()
  
  size_factor <- adt %>%
    scuttle::medianSizeFactors(reference = baseline)
  
  adt$sizeFactor <- size_factor
  
  adt <- scuttle::logNormCounts(adt)
  
  SingleCellExperiment::altExp(sce) <- adt
  
  return(sce)
  
}

preprocess_sce <- function(sce, id) {
  
  sce <- subset(sce, , sample_id == id)
  
  sce <- run_qc(sce)
  
  n <- ncol(sce)
  
  if (n < 100) {
    min_size <- n
  } else {
    min_size <- 100
  }
  
  clust <- scran::quickCluster(sce, min.size = min_size)
  
  ## normalise RNA data
  sce <- sce %>%
    scran::computeSumFactors(cluster = clust) %>%
    scuttle::logNormCounts()
  
  ## normalise ADT data
  sce <- normalise_adt_dat(sce)
  
  return(sce)
  
}

run_preprocess_sce <- function(sample_id, metadata) {
  
  inp_dir <- "./input/%s"
  
  inp <- sprintf(inp_dir, sample_id)
  
  sce <- DropletUtils::read10xCounts(inp)
  
  sce <- SingleCellExperiment::splitAltExps(sce, SummarizedExperiment::rowData(sce)$Type)
  
  sample_tag_calls <- sprintf("./input/%s/%s_Sample_Tag_Calls.csv",
                              sample_id,
                              sample_id)
  
  sample_tags <- read_delim(sample_tag_calls, skip = 7, col_select = 1:2) %>%
    setNames(str_to_lower(names(.))) %>%
    mutate(cell_index = as.character(cell_index)) %>%
    select(1:2)
  
  sce$cell <- 1:ncol(sce)
  
  meta <- sce@colData %>%
    as.data.frame() %>%
    as_tibble() %>%
    dplyr::rename(sample = 1, cell_index = 2) %>%
    mutate(sample = basename(sample)) %>%
    inner_join(sample_tags, by = "cell_index") %>%
    inner_join(metadata, by = "sample_tag", relationship = "many-to-many") %>%
    filter(sample == pool)
  
  cells <- meta$cell
  
  sce <- sce[, cells]
  
  sce@colData <- meta %>%
    mutate(sample_tag = paste0(sample_id, "_", sample_tag)) %>%
    mutate(cell = paste0(cell, "_", sample_id)) %>%
    column_to_rownames("cell") %>%
    S4Vectors::DataFrame()
  
  ids <- as.character(unique(sce$sample_id))
  
  sce <- ids %>%
    purrr::map(function(id) preprocess_sce(sce, id))
  
  return(sce)
  
}

get_merge_order <- function(range) {
  LIST <- list()
  n <- 1
  for (i in range) {
    LIST[[n]] <- i
    n <- n + 1
  }
  return(LIST)
}

parse_cell_name <- function(x) {
  x %>%
    str_split("_") %>%
    unlist() %>%
    tail(-1) %>%
    paste0(collapse = "_")
}

run_dimred <- function(sce) {
  
  set.seed(123)
  
  sce %>%
    scater::runTSNE() %>%
    scater::runUMAP()
  
}

run_batch_correction <- function(sce) {
  
  merge_order <- list(get_merge_order(1:8), get_merge_order(9:16))
  
  ######################
  ## correct RNA data ##
  ######################
  
  dec <- sce %>%
    scran::modelGeneVar(block = sce$sample_id)
  
  hvg <- dec$bio > 0
  
  param_rna <- batchelor::FastMnnParam(merge.order = merge_order)
  
  sce <- batchelor::correctExperiments(sce, 
                                       batch = sce$sample_id, 
                                       subset.row = hvg,
                                       PARAM = param_rna)
  
  g_rna <- scran::buildSNNGraph(sce, use.dimred = "corrected")
  clusters_rna <- igraph::cluster_louvain(g_rna)
  sce$cluster_rna <- clusters_rna$membership
  
  sce <- run_dimred(sce)
  
  ######################
  ## correct ADT data ##
  ######################
  
  adt <- sce %>%
    SingleCellExperiment::altExp()
  
  param_adt <- batchelor::FastMnnParam(merge.order = merge_order, d = NA)
  
  set.seed(123)
  adt <- batchelor::correctExperiments(adt, 
                                       batch = adt$sample_id,
                                       PARAM = param_adt)
  
  g_adt <- scran::buildSNNGraph(adt, d = NA)
  clusters_adt <- igraph::cluster_louvain(g_adt)
  adt$cluster_adt <- clusters_adt$membership
  
  adt <- run_dimred(adt)
  
  SingleCellExperiment::altExp(sce) <- adt
  
  return(sce)
  
}

process_sce <- function() {
  
  new_colnames <- c("code",
                    "subject_id",
                    "timepoint",
                    "pool",
                    "sample_tag")
  
  metadata <- readxl::read_excel("input/metadata.xlsx") %>%
    select(3:6, 8) %>%
    setNames(new_colnames) %>%
    mutate(sample_tag = sprintf("SampleTag%s_hs", str_pad(sample_tag, 2, pad = "0"))) %>%
    mutate(timepoint = timepoint %>% str_to_lower() %>% str_replace("-.*", "")) %>%
    mutate(pool = pool %>%
             str_to_lower() %>%
             str_replace_all("-", "") %>%
             recode("stimulated" = "stim")) %>%
    mutate(sample_id = sprintf("%s_%s_%s", pool, timepoint, code)) %>%
    mutate_all(as.factor)
  
  sample_1 <- run_preprocess_sce("exvivo", metadata)
  sample_2 <- run_preprocess_sce("stim", metadata)
  
  sce <- c(sample_1, sample_2)
  
  genes <- Reduce(intersect, lapply(sce, function(x) rownames(x)))
  
  sce <- sce %>%
    purrr::map(function(x) x[rownames(x) %in% genes,]) %>%
    purrr::reduce(SingleCellExperiment::cbind) 
  
  sce <- sce %>%
    run_batch_correction()
  
  sce$cluster_adt <- SingleCellExperiment::altExp(sce)$cluster_adt
  
  ref <- celldex::MonacoImmuneData()
  
  pred <- SingleR::SingleR(test = sce,
                           ref = ref,
                           labels = ref$label.main,
                           assay.type.test = 1,
                           clusters = sce$cluster_adt,
                           BPPARAM = BiocParallel::MulticoreParam(12))
  
  cell_type_singler <- pred %>%
    as.data.frame() %>%
    rownames_to_column("cluster_adt") %>%
    select(cluster_adt, pruned.labels) %>%
    dplyr::rename(cell_type_singler = pruned.labels)
  
  cell_type_manual <- list("CD4+ T cells" = c(1, 3, 6, 15),
                           "CD8+ T cells" = c(2, 4, 5, 10, 13),
                           "Monocytes" = c(7, 8),
                           "NK cells" = c(9),
                           "B cells" = c(11, 12),
                           "Dendritic cells" = c(14)) %>%
    unlist() %>%
    as.data.frame() %>%
    rownames_to_column("cell_type_manual") %>%
    mutate(cell_type_manual = str_sub(cell_type_manual, 1, nchar(cell_type_manual) - 1)) %>%
    dplyr::rename(cluster_adt = 2)
  
  cell_type <- merge(cell_type_singler, cell_type_manual, by = "cluster_adt")
  
  col_data <- SummarizedExperiment::colData(sce) %>%
    as.data.frame() %>%
    rownames_to_column("cell") %>%
    mutate(cluster_adt = as.character(cluster_adt)) %>%
    inner_join(cell_type, by = "cluster_adt") %>%
    as_tibble()
  
  SummarizedExperiment::colData(sce) <- col_data %>%
    column_to_rownames("cell") %>%
    S4Vectors::DataFrame()
  
  return(sce)
  
}