library(ggplot2)
library(dplyr)
library(ggrepel)
library(stringr)
library(rlang)
  
vulcano_fgsea_plot <- function(fg_res,
                               padj_cutoff = 0.05,
                               n_label = 10,
                               title = "Volcano plot of gene-set enrichment") {
  
  required_cols <- c("pathway", "NES", "padj")
  if (!all(required_cols %in% colnames(fg_res))) {
    stop("fg_res must contain columns: ", paste(required_cols, collapse = ", "))
  }
  
  fg_volcano <- fg_res %>%
    as_tibble() %>%
    mutate(
      sig        = .data$padj < padj_cutoff,
      mlog10padj = -log10(.data$padj)
    )
  
  # choose top pathways to label
  to_label <- fg_volcano %>%
    arrange(.data$padj) %>%
    slice_head(n = n_label)
  
  ggplot(fg_volcano,
         aes(x = .data$NES,
             y = mlog10padj,
             color = sig)) +
    geom_point(alpha = 0.8, size = 1.2) +
    geom_hline(yintercept = -log10(padj_cutoff), linetype = 2) +
    geom_text_repel(
      data = to_label,
      aes(label = str_trunc(.data$pathway, 50)),
      max.overlaps = 30,
      size = 3,
      show.legend = FALSE
    ) +
    scale_color_manual(
      values = c("FALSE" = "grey70", "TRUE" = "#d62728"),
      labels = c("n.s.", paste0("< ", padj_cutoff))
    ) +
    labs(
      x = "NES",
      y = expression(-log[10](padj)),
      color = "Significant",
      title = title
    ) +
    theme_minimal(base_size = 11)
}