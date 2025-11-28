library(tidyverse)
library(metap)
library(msigdbr)
library(fgsea)
library(VennDiagram)
library(grid)
library(dplyr)

#function_1: standardizing DEXseq results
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
    log2FC = log2fold_Healthy_Disease,
    pval_dexseq = pvalue,
    padj
  ) |>
  # Group by gene to include all the corresponding isoforms
  group_by(gene_id) |>
  # For each gene, keep only the single isoform with the smallest p-value
  slice_min(
    order_by = pval_dexseq,
    n = 1,
    with_ties = FALSE
  ) |>
  ungroup() |>
  # Recalculate FDR across genes using those per-gene minimal p-values.
  mutate(
    padj = p.adjust(pval_dexseq, method = 'fdr')
  )
  return(dexseq_augmented)
}

#function_2: standardizing DESeq2 results
deseq_summarised <- function(deseq_results) {
  deseq_augmented <- deseq_results |>
    as.data.frame() |>
    rownames_to_column("gene_id") |>
    as_tibble() |>
    dplyr::select(
      gene_id,
      log2FC = log2FoldChange,
      pval_deseq2 = pvalue,
      padj
    )
  
  return(deseq_augmented)
}


#function_3: combining pvalue columns from deseq2 results and augmented dexseq results
deseq_dexseq_join <- function(deseq_results, dexseq_results) {
  
  # Convert DESeq2 results to tibble (DEXSeq already OK)
  deseq_df <- deseq_results |>
    as.data.frame() |>
    as_tibble()
  
  # Join
  joined_table <- deseq_df |>
    dplyr::select(gene_id, pval_deseq2) |>
    inner_join(
      dexseq_results |> 
        dplyr::select(gene_id, pval_dexseq),
      by = "gene_id"
    )
  
  return(joined_table)
}


# function_4: Combine DESeq2 + DEXSeq p-values using Fisher’s method
# Multiple testing correction + condition for significance

combine_fisher <- function(deseq_dexseq_joined) {
  
  # Combine DESeq2 + DEXSeq p-values using Fisher's method
  deseq_dexseq_joined_augmented <- deseq_dexseq_joined |>
    rowwise() |>
    mutate(
      joint_pval_fisher = metap::sumlog(c(pval_deseq2, pval_dexseq))$p
    ) |>
    ungroup()
  
  # Multiple testing correction + condition for significance
  deseq_dexseq_joined_augmented <- deseq_dexseq_joined_augmented |>
    mutate(
      padj_deseq2 = p.adjust(pval_deseq2, method = "BH"),
      padj_dexseq = p.adjust(pval_dexseq, method = "BH"),
      
      # FDR-correct Fisher-combined p-values
      padj_joint = p.adjust(joint_pval_fisher, method = "BH")
    )
  
  return(deseq_dexseq_joined_augmented)
}

#### For dataset integration ####
datasets_join <- function(joint_res_1, joint_res_2, dataset1_name, dataset2_name){
  joint_res_1_subset <- joint_res_1 |>
    dplyr::select(gene_id, joint_pval_fisher)
  
  joint_res_2_subset <- joint_res_2 |>
    dplyr::select(gene_id, joint_pval_fisher)
  
  joint_results <- joint_res_1_subset |>
    inner_join(joint_res_2_subset, by = "gene_id", suffix = c(dataset1_name, dataset2_name))
  
  return(joint_results)
}

combine_edgington <- function(datasets_joined){
  datasets_joined_augmented <- datasets_joined |>
    rowwise() |>
    mutate(
      joint_pval_edgington = metap::sump(c(joint_pval_fisherGSE173955, 
                                           joint_pval_fisherGSE95587))$p
    ) |>
    ungroup()
  
  datasets_joined_augmented <- datasets_joined_augmented |>
    mutate(
      padj_GSE173955 = p.adjust(joint_pval_fisherGSE173955, method = "BH"),
      padj_GSE95587 = p.adjust(joint_pval_fisherGSE95587, method = "BH"),
      padj_joint = p.adjust(joint_pval_edgington, method = "BH"),
    )
  
  return(datasets_joined_augmented)
}