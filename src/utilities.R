get_pal <- function() {
  c("midnightblue", "orangered")
}

get_title <- function(experiment, cell_type, features) {
  
  string_1 <- ifelse(experiment == "stim", "stimulated", "*ex vivo*")
  
  string_2 <- ifelse(grepl("^M|^D", cell_type), str_to_lower(cell_type), cell_type) %>%
    str_replace("l$", "ls")
  
  sprintf("Differentially expressed %s in %s %s", features, string_1, string_2)
  
}

get_meta <- function(sce, recode = FALSE) {
  
  meta <- SummarizedExperiment::colData(sce) %>%
    as.data.frame() %>%
    rownames_to_column("cell")
  
  if (recode) {
    
    meta <- meta %>%
      mutate(pool = recode(pool, "exvivo" = "*Ex vivo*",
                           "stim" = "Stimulated")) %>%
      mutate(timepoint = timepoint %>%
               recode("pre" = "Pre-vax", "post" = "Post-vax") %>%
               factor(levels = c("Pre-vax", "Post-vax")))
    
  }
  
  return(meta)
  
}

count_cells_per_sample <- function(cell_type, sce) {
  
  meta <- get_meta(sce)
  
  ids <- meta %>%
    select(pool, timepoint, subject_id, sample_id) %>%
    distinct() %>%
    mutate(sample_id = as.character(sample_id))
  
  meta %>%
    filter(cell_type_manual == cell_type) %>%
    group_by(cell_type_manual, pool, timepoint, subject_id, sample_id) %>%
    tally() %>%
    ungroup() %>%
    full_join(ids, by = c("pool", "timepoint", "subject_id", "sample_id")) %>%
    fill(cell_type_manual) %>%
    mutate(n = replace_na(n, 0))
  
}

get_cells_per_sample <- function(sce) {
  
  cell_types <- unique(sce$cell_type_manual)
  
  tmp_cells_per_sample <- purrr::map(cell_types, function(x) count_cells_per_sample(x, sce)) %>%
    bind_rows()
  
  n_cells_per_sample <- tmp_cells_per_sample %>%
    group_by(sample_id) %>%
    summarise(total = sum(n))
  
  tmp_cells_per_sample %>%
    inner_join(n_cells_per_sample, by = "sample_id") %>%
    mutate(perc = 100 * n / total)
  
}

get_subject_ids <- function(experiment, cell_type, sce, cells_per_sample) {
  
  cells_per_sample %>%
    filter(cell_type_manual == cell_type & pool == experiment & n >= 10) %>%
    group_by(subject_id) %>%
    tally() %>%
    ungroup() %>%
    filter(n > 1) %>%
    pull(subject_id) %>%
    as.character()
  
}
