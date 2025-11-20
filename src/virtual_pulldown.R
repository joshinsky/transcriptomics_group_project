library("tidyverse")
library("DEXSeq")
library("igraph")

get_seed_genes <- function(deseq_res, dexseq_res, n = 100){
  #top 100 significant genes from deseq
  deseq_sig <- deseq_res |> 
    as.data.frame() |>
    slice_min(padj, n = n)
  deseq_genes <- rownames(deseq_sig)

  #top 100 significant genes from dexseq
  dexseq_sig <- dexseq_res |> 
    as.data.frame() |> 
    slice_min(padj, n = n)
  dexseq_genes <- rownames(dexseq_sig)
  
  seeds <- unique(c(deseq_genes, dexseq_genes))
  return(seeds)
}


virtual_pulldown <- function(parentgraph, seed_genes, order = 1){
  seed_genes <- intersect(seed_genes, V(parentgraph)$name)
  
  #getting neighbor for each seed gene
  seed_neighbors <- ego(
    graph = parentgraph,
    order = order,
    nodes = seed_genes,
    mode = "all"
  )
  
  nodes_to_keep <- unique(unlist(lapply(seed_neighbors, as_ids)))
  
  subgraph <- induced_subgraph(parentgraph, vids = nodes_to_keep)
  
  return(subgraph)
}


filtering_pulldown <- function(subgraph, parentgraph, cutoff) {
  if(is.null(V(subgraph)$name) || is.null(V(parentgraph)$name))
    stop("Both graphs must have vertex 'name' attributes.")
  
  mode <- "all"
  
  vn <- V(subgraph)$name
  
  deg_full     <- degree(parentgraph, v = vn, mode = mode)
  deg_internal <- degree(subgraph,            mode = mode)
  
  res <- data.frame(
    node          = vn,
    deg_internal  = deg_internal,
    deg_full      = deg_full,
    frac_internal = ifelse(deg_full > 0, deg_internal / deg_full, NA_real_),
    stringsAsFactors = FALSE
  )
  
  nodes_to_keep <- res$node[!is.na(res$frac_internal) & res$frac_internal >= cutoff]
  
  filteredSubGraph <- induced_subgraph(subgraph, vids = V(subgraph)[name %in% nodes_to_keep])
  
  V(filteredSubGraph)$frac_internal <- res$frac_internal[match(V(filteredSubGraph)$name, res$node)]
  
  filteredSubGraph
}
