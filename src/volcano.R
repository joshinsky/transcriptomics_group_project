chosen_pathway <- fg_sig$pathway[1]
plotEnrichment(BP_list[[chosen_pathway]], myStats) +
  ggplot2::labs(title = paste0("Enrichment: ", chosen_pathway))



leading <- fg_sig$leadingEdge[[1]]
first_genes <- head(leading, 3)
first_genes


stats_abs <- abs(myStats)
fg_nondir <- fgseaMultilevel(pathways = BP_list, stats = stats_abs,
                             minSize = 15, maxSize = 500, scoreType = "pos")


fg_nondir <- fg_nondir[order(fg_nondir$padj), ]

# fg_nondir[1:10]

fg_volcano <- fg %>%
  mutate(sig = padj < 0.05,
         mlog10padj = -log10(padj))
to_label <- fg_volcano %>% arrange(padj) %>% slice_head(n = 10)



library(ggrepel)
ggplot(fg_volcano, aes(x = NES, y = mlog10padj, color = sig)) +
  geom_point(alpha = 0.8) +
  geom_hline(yintercept = -log10(0.05), linetype = 2) +
  geom_text_repel(data = to_label,
                  aes(label = str_trunc(pathway, 50)),
                  max.overlaps = 30, size = 3) +
  scale_color_manual(values = c("FALSE" = "grey70", "TRUE" = "#d62728"),
                     labels = c("n.s.", "< 0.05")) +
  labs(x = "NES",
       y = expression(-log[10](padj)),
       color = "Significant",
       title = "Volcano plot of gene-set enrichment") +
  theme_minimal(base_size = 11)