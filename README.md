# SystemsBio_Project_AD

raw data should be stored [here](res/raw_data/)

1-6 step for each dataset

7

3-6 for integrated results

1.  data preparation - bring them to the same format
2.  DESeq and DEXSeq pipeline that is reusable for the other dataset
3.  Virtual Pulldown - genes chosen from ↑
4.  clustering
5.  functional class scoring
6.  assigning biological funciton to the clusters
7.  P-value integration

Person 1:
Data preparation: Extracting metadata from sample description and assigning groups to samples (condition)

Person 2: 
Deseq and Dexseq analysis <br/>
Note: Age and Gender will be confounders <br/>
 <br/>
Deseq Func Inputs:
> Note: Remember to group by gene and sum the expression for each isoform (gene-level analysis)
1. count matrix
2. metadata table
Outputs:
Deseq results object

Dexseq Func inputs:
1. Count matrix
2. metadata table
3. Isoform Information
Output: dexseq result object
 <br/>
Person 3 <br/>
P-value integration (intra-dataset) using Fisher's method <br/>
Input: deseq and Dexseq results <br/>
Outpit: Dataframe with: GeneID, pvalue_DESeq2, pvalue_DEXseq, padj_DESeq2, padj_DEXseq, integrated_pvalue, integrated_padj  <br/>
 <br/>
Person 4 <br/>
Virtual pull-down + filtering of the same <br/>
Inputs: PPI networks, seed nodes, filtering threshold <br/>
Output: Subgraph <br/>
 <br/>
Person 5 <br/>
Clustering + FCS + assign biological functions  <br/>
Input: subgraph (for clustering), named vector, scoretype ("std" or "pos") <br/>
Output: Clusters, FCS results <br/>
 <br/>
Meet next week and assign next tasks <br/>
p value integration between datasets on hold for now <br/>
