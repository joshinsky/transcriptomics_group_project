
#function_1: standardizing dexseq results
dexseq_summarised <- function(dexseq_results){
  # Turn the DEXSeqResults object into a plain tibble
  dexseq_augmented  <- dexseq_results |>
  as.data.frame() |>
  as_tibble() |>
  # Remove rows with NULL values in stat column
  filter(
    ! is.na(stat)
  ) |>
  # Select and rename columns
  dplyr::select(
    gene_id = groupID,
    isoform_id = featureID,
    stat,
    log2FC = log2fold_Primary_Tumor_Solid_Tissue_Normal,
    pvalue,
    padj
  ) |>
  # Group by gene to include all the corresponding isoforms
  group_by(gene_id) |>
  # For each gene, keep only the single isoform with the smallest p-value
  slice_min(
    order_by = pvalue,
    n = 1,
    with_ties = FALSE
  ) |>
  ungroup() |>
  # Recalculate FDR across genes using those per-gene minimal p-values.
  mutate(
    padj = p.adjust(pvalue, method = 'fdr')
  )
  return(dexseq_augmented)
}

#function_2: combining pvalue columns from deseq2 results and augmented dexseq results
deseq_dexseq_join <- function(deseq_results, dexseq_results) {
  joined_table <- deseq_results |>
    select(gene_id, pval_deseq2) |>       
    inner_join(
      dexseq_results |> 
        select(gene_id, pval_dexseq),
      by = "gene_id"
    )
  
  return(joined_table)
}

# function_3: Combine DESeq2 + DEXSeq p-values using Fisher’s method
# Multiple testing correction + condition for significance

combine_fisher <- function(deseq_dexseq_joined) {
  
  # Combine DESeq2 + DEXSeq p-values using Fisher's method
  deseq_dexseq_joined_augmented <- deseq_dexseq_joined |>
    rowwise() |>
    mutate(
      joint_pval_fisher = metap::sumlog(c(pvalue_deseq2, pvalue_dexseq))$p
    ) |>
    ungroup()
  
  # Multiple testing correction + condition for significance
  deseq_dexseq_joined_augmented|>
    mutate(
      padj_deseq2 = p.adjust(pvalue_deseq2, method = "BH"),
      padj_dexseq = p.adjust(pvalue_dexseq, method = "BH"),
      
      # FDR-correct Fisher-combined p-values
      padj_joint = p.adjust(joint_pval_fisher, method = "BH"),
      
      sig_deseq2 = padj_deseq2 < 0.05,
      sig_dexseq = padj_dexseq < 0.05,
      sig_joint = padj_joint < 0.05
    )
  
  return(deseq_dexseq_joined_augmented)
}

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

# function_7: Draw a Venn diagram (DESeq2 vs DEXSeq)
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
