library("DEXSeq")
library("tidyverse")

isoform_info <- read_rds(
  paste0(
    '/home/projects/22140/exam_data/',
    'Homo_sapiens.GRCh38.107.chr_patch_hapl_scaff_tx_info.Rds'
  )
)

DEXSeq_analysis <- function(isoform_count_matrix, 
                            metadata, 
                            design = ~sample + exon + gender:exon + condition:exon,
                            reducedModel = ~sample + exon + gender:exon){
  
  isoform_count_matrix_filtered <- isoform_count_matrix[, metadata$sample]
  isoform_info_filtered <- isoform_info |>
    filter(transcript_id %in% rownames(isoform_count_matrix_filtered))
  
  dds <- DEXSeqDataSet(countData = isoform_count_matrix_filtered,
                       sampleData = metadata,
                       design = design,
                       featureID = isoform_info_filtered$transcript_id,
                       groupID = isoform_info_filtered$gene_id)
  dds <- DEXSeq(dds, reducedModel = reducedModel)
  
  return(dds)
  
}
