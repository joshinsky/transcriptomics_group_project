# function_1: Combine DESeq2 + DEXSeq p-values using Fisher’s method
#          Multiple testing correction + condition for significance
combine_fisher <- function(XXX) {
  
  # Combine DESeq2 + DEXSeq p-values using Fisher's method
  XXXAugmented <-
    XXX |>
    rowwise() |>
    mutate(
      joint_pval_fisher = metap::sumlog(c(pvalue_deseq2, pvalue_dexseq))$p
    ) |>
    ungroup()
  
  # Multiple testing correction + condition for significance
  XXXAugmented <- XXXAugmented |>
    mutate(
      padj_deseq2 = p.adjust(pvalue_deseq2, method = "BH"),
      padj_dexseq = p.adjust(pvalue_dexseq, method = "BH"),
      
      # FDR-correct Fisher-combined p-values
      padj_joint = p.adjust(joint_pval_fisher, method = "BH"),
      
      sig_deseq2 = padj_deseq2 < 0.05,
      sig_dexseq = padj_dexseq < 0.05,
      sig_joint = padj_joint < 0.05
    )
  
  return(XXXAugmented)
}

# function_2: Load MSigDB Gene Ontology gene sets (BP, MF, CC)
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

# function_3: Create ranked statistics for fgsea
create_stats <- function(df, pvalue_col, id_col = "gene_id") {
  
  # Convert p-values into scores (-log10(p)) 
  s <- -log10(df[[pvalue_col]])
  names(s) <- df[[id_col]]
  
  # addressing gene IDs appearing multiple times
  s <- tapply(s, names(s), max)
  sort(s, decreasing = TRUE)
}

# function_4: Run fgsea and return significant (padj < alpha) pathway names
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

# function_5: Draw a Venn diagram (DESeq2 vs DEXSeq)
draw_venn_block <- function(sig_sets_deseq2, sig_sets_dexseq) {
  
  # Draw a Venn diagram (DESeq2 vs DEXSeq)
  grid.newpage()
  
  venn.sets <- draw.pairwise.venn(
    area1 = length(unique(sig_sets_deseq2)),  # DESeq2 unique count
    area2 = length(unique(sig_sets_dexseq)),  # DEXSeq unique count
    cross.area = length(intersect(unique(sig_sets_deseq2),
                                  unique(sig_sets_dexseq))), # overlap
    
    category = c("DESeq2 (sets)", "DEXSeq (sets)"),
    
    fill = c("bisque", "deeppink4"),
    alpha = 0.6,
    lty = "blank",
    cex = 1.2,
    cat.cex = 1.2,
    cat.pos = c(-10, 10)
  )
  
  grid.draw(venn.sets)
}
