.lmer <- function(g, dat) {
  
  inp <- dat %>%
    filter(gene == g) %>%
    select(-1) %>%
    pivot_longer(cols = everything(), values_to = "cpm") %>%
    mutate(timepoint = name %>%
             str_replace("exvivo_|stim_", "") %>%
             str_replace("_.*", "")) %>%
    mutate(subject_id = name %>%
             str_replace(".*_", "") %>%
             str_sub(1, 1)) %>%
    select(timepoint, subject_id, cpm)
  
  if (sum(inp$cpm) > 0) {
    
    logFC <- inp %>%
      pivot_wider(names_from = "timepoint", values_from = "cpm") %>%
      select(pre, post) %>%
      mutate(logFC = log2(post + 1) - log2(pre + 1)) %>%
      pull(logFC) %>%
      mean()
    
    res <- lmerTest::lmer(cpm ~ timepoint + (1 | subject_id), data = inp)
    
    p <- res %>%
      anova() %>%
      data.frame() %>%
      pull(6)
    
    tibble(gene = g, p = p, logFC = logFC)
    
  }
}

lmer <- function(xlsx, sheet) {
  
  cores <- parallel::detectCores()
  
  future::plan(future::multisession, workers = cores)
  
  dat <- readxl::read_xlsx(xlsx, sheet = sheet)
  
  n <- ncol(dat)
  
  dat <- dat %>%
    select(3, 10:n)
  
  genes <- dat$gene
  
  res <- genes %>%
    furrr::future_map(function(g) .lmer(g, dat)) %>%
    bind_rows() %>%
    arrange(p)
  
  return(res)
  
}

run_lmer <- function(out_dir = "output", rerun = FALSE) {
  
  outdir <- sprintf("%s/tables", out_dir)
  
  filename <- sprintf("%s/lmer_results.xlsx", outdir)
  
  run <- filename %>%
    file.exists() %>%
    isFALSE()
  
  if (run | rerun) {
    
    xlsx <- sprintf("%s/differential_expression_analysis.xlsx", outdir)
    
    sheets <- readxl::excel_sheets(xlsx) %>%
      purrr::map(function(x) if (grepl("monocytes", x)) x) %>%
      unlist()
    
    de <- sheets %>%
      purrr::map(function(x) lmer(xlsx, x))
    
    gsea <- de %>%
      purrr::map(function(x) run_gsea(x))
    
    sheet_names <- c("exvivo_monocytes_lmer",
                     "stim_monocytes_lmer",
                     "exvivo_monocytes_gsea",
                     "stim_monocytes_gsea")
    
    tabs <- c(de, gsea)
    
    wb <- openxlsx::createWorkbook()
    
    for (i in 1:4) {
      data <- tabs[[i]]
      sheet_name <- sheet_names[[i]]
      openxlsx::addWorksheet(wb, sheetName = sheet_name)
      openxlsx::writeData(wb, sheet = i, data)
    }
    
    openxlsx::saveWorkbook(wb, filename, overwrite = TRUE)
    
  }
}
