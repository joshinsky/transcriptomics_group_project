library("msigdbr")
library("tidyverse")

#Load MSigDB Gene Ontology gene sets (BP, MF, CC)
load_msigdb <- function(which = c("BP", "MF", "CC")) {
  result <- c()
  if("BP" %in% which){
    BP_df <- suppressMessages(suppressWarnings({
      msigdbr(species = "human", category = "C5", subcategory = "BP")
    }))
    BP_list <- split(BP_df$ensembl_gene, BP_df$gs_name)
    result <- append(result, BP_list)
  }
  
  if("MF" %in% which){
    MF_df <- suppressMessages(suppressWarnings({
      msigdbr(species = "human", category = "C5", subcategory = "MF")
    }))
    MF_list <- split(MF_df$ensembl_gene, MF_df$gs_name)
    result <- append(result, MF_list)
  }
  
  if("CC" %in% which){
    CC_df <- suppressMessages(suppressWarnings({
      msigdbr(species = "human", category = "C5", subcategory = "CC")
    }))
    CC_list <- split(CC_df$ensembl_gene, CC_df$gs_name)
    result <- append(result, CC_list)
  }
  
  return(result)
}

#Create ranked statistics for fgsea
create_stats <- function(df, pvalue_col, id_col = "gene_id") {
  
  # Convert p-values into scores (-log10(p)) 
  s <- -log10(df[[pvalue_col]])
  names(s) <- df[[id_col]]
  
  # addressing gene IDs appearing multiple times
  s <- tapply(s, names(s), max)
  sort(s, decreasing = TRUE)
}

#Run fgsea and return significant (padj < alpha) pathway names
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
  
  return(fgsea_res)
}

#Draw a Venn diagram
draw_venn_block <- function(sig_sets_1,
                            sig_sets_2,
                            title = NULL,
                            category = c("DESeq2 (sets)", "DEXSeq (sets)")) {
  
  # Draw a Venn diagram
  grid.newpage()
  venn.sets <- draw.pairwise.venn(
    area1 = length(unique(sig_sets_1)),  # Set 1 unique count
    area2 = length(unique(sig_sets_2)),  # Set 2 unique count
    cross.area = length(intersect(unique(sig_sets_1),
                                  unique(sig_sets_2))), # overlap
    
    category = category,
    
    fill = c("bisque", "deeppink4"),
    alpha = 0.6,
    lty = "blank",
    cex = 1.2,
    cat.cex = 1.2,
    cat.pos = c(-10, 10)
  )
  grid.draw(venn.sets)
  
  # Add optional title
  if (!is.null(title)) {
    grid.text(title, y = unit(0.95, "npc"), gp = gpar(fontsize = 16, fontface = "bold"))
  }
}

visualize_enrichment <- function(msig, pathway_name, stats, method){
  plotEnrichment(msig[[pathway_name]], stats) +
    ggplot2::labs(title = paste0("Enrichment: ", pathway_name),
                  subtitle = paste0("Stats from: ", method))
}