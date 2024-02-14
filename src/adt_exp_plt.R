library(tidyverse)

adt <- SingleCellExperiment::altExp(sce)

meta <- get_meta(adt) %>%
  mutate(sample_id = sprintf("%s_%s_%s", subject_id, timepoint, pool)) %>%
  select(cell, sample_id) %>%
  as_tibble()

cpm <- sce %>%
  SingleCellExperiment::altExp() %>%
  scater::calculateCPM() %>%
  t() %>%
  as.data.frame() %>%
  rownames_to_column("cell") %>%
  as_tibble()

expr <- inner_join(cpm, meta, by = "cell") %>%
  pivot_longer(cols = !c(cell, sample_id),
               names_to = "adt",
               values_to = "expr")

mean_expr <- expr %>%
  group_by(sample_id, adt) %>%
  summarise(expr = mean(expr)) %>%
  ungroup() %>%
  pivot_wider(names_from = "adt", values_from = "expr") %>%
  column_to_rownames("sample_id")

dat <- mean_expr[grepl("exvivo", rownames(mean_expr)),] %>%
  t()

pheatmap::pheatmap(log1p(dat),
                   scale = "row",
                   filename = "OUTPUT/plots/adt_exvivo.png",
                   cellwidth = 25, cellheight = 15)

x_ord <- dat %>%
  dist() %>%
  hclust() %>%
  as.dendrogram() %>%
  labels()

y_ord <- dat %>%
  t() %>%
  dist() %>%
  hclust() %>%
  as.dendrogram() %>%
  labels()

mean_expr$sample_id <- factor(mean_expr$sample_id, levels = x_ord)
mean_expr$adt <- factor(mean_expr$adt, levels = y_ord)

edit_sample_id <- function(sample_id) {
  sample_id %>%
    str_replace("_exvivo|_stim", "") %>%
    str_replace("_pre", " (pre-vax)") %>%
    str_replace("_post", " (post-vax)")
}

mean_expr <- mean_expr %>%
  mutate(tmp = sample_id) %>%
  separate(tmp, into = c("subject_id", "timepoint", "pool")) %>%
  mutate(pool = ifelse(pool == "exvivo", "***Ex vivo***", "**Stimulated**"))

ggplot(mean_expr, aes(x = sample_id, y = adt)) +
  facet_wrap(~pool, scales = "free_x") +
  geom_tile(aes(fill = expr), colour = "black") +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        axis.title = element_text(face = "bold"),
        strip.text = ggtext::element_markdown(),
        legend.title = ggtext::element_markdown()) +
  scale_x_discrete(expand = expansion(mult = c(0, 0))) +
  scale_y_discrete(expand = expansion(mult = c(0, 0)), position = "right") +
  labs(x = "Sample ID", y = "Antibody-derived tag", fill = "***z*-score**")

