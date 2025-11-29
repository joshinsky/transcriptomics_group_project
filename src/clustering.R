# inputs: filtered_subgraph   from virtual_pulldown.R
#         seeds               from virtual_pulldown.R

library("tidyverse")
library("igraph")
library("ggraph")
library("fgsea")

# visualise network
visualise_network <- function(filtered_subgraph, seeds){
  
  # assign each protein the role "seed" or "neighbour"
  is_seed_vector <- V(filtered_subgraph)$name %in% seeds
  V(filtered_subgraph)$role <- ifelse(is_seed_vector, "seed", "neighbour")
  
  # create graph
  ggraph(filtered_subgraph, layout="fr") +
    geom_edge_link() +
    geom_node_point(aes(color = role))
}


# clustering network
get_clusters <- function(filtered_subgraph){
  
  cl <- cluster_louvain(filtered_subgraph, weights = NULL, resolution = 0.4)
  cluster_vec <- membership(cl)
  V(filtered_subgraph)$cluster <- factor(cluster_vec)
  
  n_clusters <- sort(table(V(filtered_subgraph)$cluster), decreasing = TRUE)
  print(n_clusters)
  
  clusters_df <- data.frame(gene_id = names(cluster_vec),
                            cluster = as.integer(cluster_vec),
                            stringsAsFactors = FALSE)
  
  return(clusters_df)
}


# get significant genesets
get_sig_DESeq_sets <- function(results_object, confid_level=0.05){
  sig_set <- rownames(results_object)[results_object$padj < confid_level]
  return(sig_set)
  }

get_sig_DEXSeq_sets <- function(results_object, confid_level=0.05){
  results_fixed_NAs <- as_tibble(results_object) |> 
    mutate(padj = if_else(is.na(padj), 1, padj))
  
  sig_set <- results_fixed_NAs$groupID[results_fixed_NAs$padj < confid_level]
  return(sig_set)
}


# cluster enrichment and combine results
enrich_method <- function(sig_set, clusters_df, min_size=10){
  
  universe <- clusters_df$gene_id
  
  res <- unique(clusters_df$cluster) |> 
    sort() |> 
    lapply(function(k){
      genes_cl <- clusters_df$gene_id[clusters_df$cluster==k]
      #skip small clusters
      if (length(genes_cl) < min_size) return(NULL)
      # get background
      background <- setdiff(universe, genes_cl)
      
      # fishers exact test
      #               in sig_set  not in sig_set
      # in cluster k      a             b
      # outside cluster   c             d
      a <- sum(genes_cl %in% sig_set)
      b <- length(genes_cl) - a
      c <- sum(background %in% sig_set)
      d <- length(background) - c
      fisher_test <-  fisher.test(matrix(c(a,b,c,d), nrow=2), alternative="greater")
      
      # collect results
      data_frame(cluster=k, size=length(genes_cl), a,b,c,d, pval = fisher_test$p.value, odds = unname(fisher_test$estimate))
    })
  
  # bind rows; adjust p-values
  res <- bind_rows(res)
  if (nrow(res)) res <- mutate(res, padj=p.adjust(pval, method="BH"))
  
  return(res)
}


combine_enrichments <- function(res_1, res_2){
  enrich_all <- bind_rows(res_1, res_2)
  return(enrich_all)
}


# plotting
plot_cluster_enrichment <- function(enrich_all, title = "Enrichment of significant DESeq2/DEXSeq genes per cluster"){
  # create data frame
  plot_df <- enrich_all |> 
    mutate(
      mlog10_padj = -log10(padj),
      cluster = as.factor(cluster))
  
  # sort clusters by overall smallest padj
  cl_order <- plot_df |> 
    group_by(cluster) |> 
    summarize(best_padj = min(padj, na.rm = TRUE), .groups = "drop") |>
    arrange(best_padj) |>
    pull(cluster)
  
  plot_df$cluster <- factor(plot_df$cluster, levels = cl_order)
  
  ggplot(plot_df, 
         aes(x=method, y=cluster))+
    geom_point(aes(size = odds, fill = mlog10_padj),
               shape = 21, alpha = 0.9, stroke = 0.2) +
    scale_size_area(name = "Odds ratio", max_size = 10) +
    scale_fill_viridis_c(name = expression(-log[10]("FDR"))) +
    labs(title = title,
         x = NULL, y = "Cluster ID") +
    theme_minimal(base_size = 12) +
    theme(panel.grid.minor = element_blank(),
          axis.text.y = element_text(size = 8))
}

# assign biological function
get_target_genes <- function(enrich_all, de_dex_method, clusters_df){
  
  # find best cluster
  best_cluster <- enrich_all |> 
    filter(method == de_dex_method, !is.na(pval)) |>
    slice_min(pval, n = 1, with_ties = FALSE)
  
  best_genes <- clusters_df |> 
    filter(cluster == best_cluster$cluster) |> 
    pull(gene_id)
  
  return(best_genes)
}


run_fora <- function(target_genes, clusters_df, pathways, top_n = 10){
  
  background <- unique(clusters_df$gene_id)
  
  fora_res <- fora(pathways, target_genes, background)
  top_res <- head(fora_res[order(fora_res$padj, fora_res$pval), ], top_n)
  top_pathways <- tibble(pathway = top_res$pathway)
  
  return(top_pathways)
}

#### For dataset integration ####
get_sig_joint_sets <- function(res_joint, conf_level = 0.05){
  res_set <- res_joint |>
    filter(padj_joint < conf_level) |>
    pull(gene_id)
  
  return(res_set)
}