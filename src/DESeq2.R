library("DESeq2")

DESeq2_analysis <- function(gene_count_matrix, 
                            metadata, 
                            alpha = 0.05, 
                            design = ~ gender + condition){
  
  gene_count_matrix_filtered <- gene_count_matrix[, metadata$sample]
  
  dds <- DESeqDataSetFromMatrix(countData = gene_count_matrix_filtered, 
                                colData = metadata, 
                                design = design)
  dds <- DESeq(dds)
  res <- results(dds, alpha = alpha)
  res_filt <- na.omit(res) #Filter out N/A values
  
  return(res_filt)
  
}
