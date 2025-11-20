library("tidyverse")
library("DEXSeq")
library("igraph")

get_seed_genes <- function(deseq_res, dexseq_res, padj_value, log2FC_value){
  deseq_sig <- deseq_res |> 
    as.data.frame() |> 
    filter(padj < padj_value, abs(log2FoldChange) > log2FC_value) 
  deseq_genes <- rownames(deseq_sig)

  dexseq_table <- DEXSeqResults(dexseq_res) |> 
    as.data.frame()
  dexseq_sig <- dexseq_table |> 
    filter(padj < padj_value, abs(log2fold) > log2FC_value)
  dexseq_genes <- unique(dexseq_sig$groupID)
  
  seeds <- unique(c(deseq_genes, dexseq_genes))
  return(seeds)
}


build_parent_graph <- function(expression_data, cor_threshold){
  #computing correlation matrix
  cor_mat <- cor(t(expression_data))
  
  #finding edges above threshold (excluding self loops)
  edges_idx <- which(cor_mat > cor_threshold & cor_mat < 1, arr.ind = TRUE)
  
  #making edges dataframe
  edges_df <- data.frame(
    gene_1 = rownames(cor_mat)[edges_idx[, 1]],
    gene_2 = rownames(cor_mat)[edges_idx[, 2]],
    stringsAsFactors = FALSE
  )
  
  #removing duplicate edges
  edges_df <- edges_df[!duplicated(t(apply(edges_df, 1, sort))), ]
  
  #building igraph object
  g <- graph_from_data_frame(edges_df, directed = FALSE)
  
  return(g)
}


build_subgraph <- function(parentgraph, seed_genes, order = 1){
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


virtual_pulldown <- function(subgraph, parentgraph, cutoff) {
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
