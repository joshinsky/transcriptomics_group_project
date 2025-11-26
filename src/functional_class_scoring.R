# equivalent to functions 4-6 in p-value integration
# should they be relocated here?

library("msigdbr")
library("dplyr")

# function_4: Load MSigDB Gene Ontology gene sets (BP, MF, CC)
load_msigdb <- function() {
  
  # Load MSigDB Gene Ontology gene sets (BP, MF, CC)
  BP_df = msigdbr(species = "human", category = "C5", subcategory = "BP")
  BP_list = split(BP_df$ensembl_gene, BP_df$gs_name)
  
  MF_df = msigdbr(species = "human", category = "C5", subcategory = "MF")
  MF_list = split(MF_df$ensembl_gene, MF_df$gs_name)
  
  CC_df = msigdbr(species = "human", category = "C5", subcategory = "CC")
  CC_list = split(CC_df$ensembl_gene, CC_df$gs_name)
  
  return(list(BP = BP_list, MF = MF_list, CC = CC_list))
}


# function_5: Create ranked statistics for fgsea
create_stats <- function(df, pvalue_col, id_col = "gene_id") {
  
  # Convert p-values into scores (-log10(p)) 
  s <- -log10(df[[pvalue_col]])
  names(s) <- df[[id_col]]
  
  # addressing gene IDs appearing multiple times
  s <- tapply(s, names(s), max)
  sort(s, decreasing = TRUE)
}


# function_6: Run fgsea and return significant (padj < alpha) pathway names
run_fgsea<- function(stats, pathways, minSize = 15, maxSize = 5000, alpha = 0.05) {
  # Run fgsea using the ranked gene statistics
  fgsea_res <- fgseaMultilevel(
    pathways = pathways, 
    stats = stats,
    scoreType = "pos",
    minSize = minSize, 
    maxSize = maxSize
  ) |>
    arrange(padj)  # sort by FDR
  
  # Extract significant (padj < alpha) pathway names
  sig_paths <- fgsea_res %>%
    filter(padj < alpha) %>%
    pull(pathway) %>%
    unique()
  
  return(sig_paths)
}