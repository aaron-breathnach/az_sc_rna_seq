library(NMF)
library(tidyverse)

source("src/make_diagnostic_plots.R")
source("src/process_sce.R")
source("src/run_cellchat_analysis.R")
source("src/run_lmer.R")
source("src/run_olink_stats.R")
source("src/run_pseudobulk_analysis.R")
source("src/utilities.R")

main <- function(out_dir = "output", rerun = FALSE) {
  
  dir.create(out_dir, FALSE, TRUE)
  
  rds <- sprintf("%s/sce.rds", out_dir)
  
  run <- rds %>%
    file.exists() %>%
    isFALSE()
  
  if (run | rerun) {
    
    sce <- process_sce()
    
    saveRDS(sce, rds)
    
  } else {
    
    sce <- readRDS(rds)
    
  }
  
  ## remove cells from subject CV0671
  ## they had too few cells per sample post-vaccination
  
  cells <- sce %>%
    get_meta() %>%
    filter(subject_id != "CV0671") %>%
    pull(cell)
  
  sce <- sce[, cells]
  
  run_pseudobulk_analysis(sce, out_dir, rerun)
  
  run_lmer(out_dir, rerun)
  
  run_cellchat_analysis(sce, out_dir, rerun)
  
  run_olink_stats(xlsx = "input/olink/olink.xlsx", out_dir, rerun)
  
  sub_dir <- sprintf("%s/plots", out_dir)
  
  make_diagnostic_plots(sce, sub_dir, rerun)
  
  rmarkdown::render("output/report.Rmd",
                    output_format = "all",
                    output_file = "report.md",
                    output_dir = out_dir)
  
}
