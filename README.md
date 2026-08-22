# This pipeline assumes that you have already preprocessed Seurat objects (separate only sc/snRNA-seq and joined with sc/snATAC-seq ).

<img width="512" alt="Screenshot 2026-08-21 095656" src="https://github.com/user-attachments/assets/03c56346-27b9-40b8-adfa-be17e1ba1d67" />


# sc/snRNA-seq analysis


## 16.07.26_QC_revision
PURPOSE -- check whether we don`t have problems with input data for sn/scRNA-seq data (our problem was cluster with both immune and stricture cell markers, so after each approach we checked FindConservedMarkers)

### 1
-convertion to sce format > doublets check > visualize the doublet scores in seurat object 

<img width="512" alt="unnamed (29)" src="https://github.com/user-attachments/assets/b8435512-0b2a-43b7-b3f6-8cd1107249bf" />



Umap SingleCellExperiment object yellow – doublets https://bioconductor.org/books/3.18/OSCA.advanced/doublet-detection.html#doublet-classification



Also it`s useful to visualize the doublet scores in seurat object, as you can check whether there is no cluster formation based on doublets

<table>
<tr>
<td><img width="512" alt="unnamed (28)" src="https://github.com/user-attachments/assets/ff7dace2-16b5-43d7-a940-ca578986a82b" /></td>
<td><img width="512" alt="unnamed (27)" src="https://github.com/user-attachments/assets/3172669d-3499-4963-92d0-4b86225de280" /></td>
</tr>
</table>



### 2
- QC comparison across clusters : umi count, genes count, the percentage of mitochondrial genes, complexity,  share of low/high expressed genes in comparison -- validation of suspicious clusters (e.g. they have low gene number after prefiltering for de analisys)

https://hbctraining.github.io/scRNA-seq/lessons/04_SC_quality_control.html
<img width="512" alt="unnamed (26)" src="https://github.com/user-attachments/assets/516bd938-6a68-4a9a-a2b7-893bf187e825" />


So main goal – spot if there is any difference between suspicious cluster and others.

### 3 
- ambient rna revision(mt + other) + reclastering > check whether there is a difference before/after
<img width="512" alt="unnamed (25)" src="https://github.com/user-attachments/assets/f4e4dc3b-4b79-455a-a8a8-5f413560ef7f" />


 it`s useful to visualize the percentage of mt genes in seurat object, as you can check whether there is no cluster formation based on this.
Ideally in snRNA-seq mt genes should be absent; in some articles, a threshold 0,5% to completely remove such cells. In our case the number of such cells was tooo high and after removing we lost 1 cell type,  so we later just removed all mt genes from expression matrix (not the whole cells!).








## 16.07.26_pipeline 


PURPOSE -- clustering + DE analysis (sn/scRNA-seq data)

### 1 
-initial clustering
<img width="512" alt="unnamed (24)" src="https://github.com/user-attachments/assets/24c84f84-b04a-4daf-9a54-a9e94764c7d1" />

Elbow plot can suggest a number of PC to use, but still you might need to adjust it (for this dataset we used dims 11).

merged_seurat_filtered_11 <- FindNeighbors(seurat_obj, graph.name = "cluster", dims = 1:11)   # specify n of PC based on rna data
merged_seurat_filtered_11 <- FindClusters(merged_seurat_filtered_11, graph.name = "cluster",  resolution = 0.6)            # specify with rule of thumb

Also check if groups/samples are distributed equally across all clusters.
<img width="512" alt="unnamed (23)" src="https://github.com/user-attachments/assets/53fef95d-ebbe-4302-abcf-46cea5e30292" />

!!!! if you changed the data (remove mt genes, unclear cluster…), you need to check if there is a better pair of numbers for resolution and dimensionality. Also if you find the best one use it for downstream analysis. Also dimensionality isn`t the same as the number of cell types; dims – n of PC, so if you have x of cell types, your dims could be anything!!!!!!!!!!!


Ideally, you should get smth like this (no unclear clusters; for each cell type, only one cluster)
<img width="512" alt="unnamed (22)" src="https://github.com/user-attachments/assets/755efc91-c999-406d-a0b1-aa8a1da21220" />

-reclustering or subclustering(if some clusters looks underclustered)

<img width="512" alt="unnamed (21)" src="https://github.com/user-attachments/assets/f7a59d0c-9e3e-47f6-91a0-cd82082da664" />

If you have the same markers as described here maybe deletion of this unknown cluster is the only option.

### 2 (if you have suspicious cluster, that no matter what you`re doing has mixed markers, try to delete it and then to recluster everything)
- removing of cluster and reclustering
With unclear cluster
<img width="512" alt="unnamed (20)" src="https://github.com/user-attachments/assets/fc963eb2-97b4-4376-a09a-4ed66591f920" />

Without

<img width="512" alt="unnamed (19)" src="https://github.com/user-attachments/assets/6aa23a32-1f5a-4f34-b0b6-3ac095d45477" />

- removing mt and not expressed genes and reclustering (for as didn`t play a huge role, so maybe it`s okay to remove them only before DE analysis)


FindConservedMarkers()  - manual cell type annotation
To identify cell type, use this function, as it isn't biased toward differences between control and experimental groups.
As a reference, you should use only marker genes derived from the same type of analysis (scRNA-seq and snRNA-seq might have different !!!!). We used https://humphreyslab.com/SingleCell/




If you have such a warning whether you overclustered or smth wrong with the data(e.g., an unclear cluster).


Warning: CS_N has fewer than 3 cells in Identity: 10. Skipping CS_N

Warning: Identity: 10 not present in group CTRL_R. Skipping CTRL_R



### 3 (DE + annotation)
- preprocessing + DE analysis

Get rid of genes that actually not expressed
Group-Specific Quality Control: Filter Low-Count Genes
  groups <- unique(coldata$group)
  keep_list <- lapply(groups, function(g) {
    samples_in_group <- coldatasampleid[coldatagroup == g]
    group_size <- length(samples_in_group)
    rowSums(counts_matrix[, samples_in_group, drop = FALSE] >= 10) >= group_size
  })

 Ensure we still have enough genes left to analyze
  if (nrow(counts_matrix) < 100) {
    warning("Too few genes passed QC for cluster ", clust, ". Skipping.")
    next
  }

- Extract and annotate results
Annotation was for mice data (org.Mm.eg.db), so if you have another specious, change it. Filter for significant DEGs (padj < 0.05)

- volcano ploting
To visualize up/downregulated genes


### 4 (additional qc)
-MAplot for gene expression distribution

<img width="512" alt="unnamed (18)" src="https://github.com/user-attachments/assets/2b8af9ed-70b0-4306-a386-d5c8fa65a8d7" />

It should be narrowed down to the right side, as low-expressed genes show more expression variability.

- violin plot of expression – manual control of hits (for example if you want wet lab validation)
Bad case, probably doesn't worth to investigate further, as expressed in too low number if cells across conditions

<img width="512" alt="unnamed (17)" src="https://github.com/user-attachments/assets/14194372-92d5-4f7f-bde8-4ef4970763ee" />


Normal

<img width="512" alt="unnamed (16)" src="https://github.com/user-attachments/assets/9906e486-0ad0-4282-a2da-f50f2f95ab23" />


ideal
<img width="512" alt="unnamed (15)" src="https://github.com/user-attachments/assets/a8af8421-61f0-4ab0-913d-d67c8585527a" />

(qc of cells across clusters)
- distribution of cells by groups 
-number of cells in cluster



# sc/snATAC-seq analysis

## 19.08_only_atac_analysis_organized 

PURPOSE — clustering, RNA label transfer, DA analysis & peak overlap (sc/snATAC-seq data)

### 1 (ATAC dimensionality & initial clustering)
- LSI diagnostics (ElbowPlot & DepthCor)TF-IDF normalization, SVD feature extraction, graph-based clustering & initial UMAP embedding
<img width="512" alt="unnamed (14)" src="https://github.com/user-attachments/assets/ec327495-fe7b-4132-b042-6a15efbcecc0" />

You should use only PC close to 0. Usually 1 PC near 1 so for ATAC-seq analysis it`s not used(so dims will be 2:x, not 1:x as usual ). You need to check this plot after all applied changes to your data(e.g. deleting unconfident cells after labels transfer).
<img width="512" alt="unnamed (13)" src="https://github.com/user-attachments/assets/a4806fed-9956-4a06-9063-8ea9774f4a89" />

The same Elbow plot as for RNA-seq. It`s important to understand that dims for rna assay and atac might be different.
Also check if groups/samples are distributed equally across all clusters.

<img width="512" alt="unnamed (12)" src="https://github.com/user-attachments/assets/3ff9fdb1-d5d5-4377-bb81-fadbfad0371c" />


### 2 (scRNA-to-scATAC label transfer & confidence filtering)
Gene activity matrix generation (if RNA assay missing)
RPCA transfer anchoring (FindTransferAnchors & TransferData) from scRNA to scATAC
Transfer confidence score check (prediction.score.max) & low-confidence cell filtering (< 0.5)


 Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
 
 0.1905  0.9070  0.9889  0.9203  1.0000  1.0000
 
<img width="512" alt="unnamed (11)" src="https://github.com/user-attachments/assets/b0cc4d60-0a6f-4cab-addc-cb897c614d3f" />


Reclustering & cell-type annotation on the high-confidence cleaned object 

It took me 6 cycles of removing and reclustering until i had stable min 0.5 of transferr confidence.

Before cleaning

<img width="512" alt="unnamed (10)" src="https://github.com/user-attachments/assets/e1940df4-5ab7-4a30-93ec-aacfc40dd6f7" />



After cleaning

<img width="512" alt="unnamed (9)" src="https://github.com/user-attachments/assets/95d1aaeb-3b8d-4a17-8be5-ddfa59ad593c" />


Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 

 0.4948  0.9515  0.9953  0.9558  1.0000  1.0000 
>
<img width="512" alt="unnamed (8)" src="https://github.com/user-attachments/assets/450f18cf-3d47-4d09-9d78-d57a18e62f5f" />

 


### 3 (Differential Accessibility — DESeq2 & QC)

 Best practices atac-seq analysis https://www.nature.com/articles/s41467-024-53089-5#Sec15

- DESeq2-LRT ranked among the top tercile of DA methods  

- Aggregate individual cells into "pseudobulks" or use mixed-effects models (incorporating replicate as a random effect). Treating individual cells as the unit of observation causes high false discovery rates.

- Do not filter peaks based on log-fold change, as it does not consistently improve analysis accuracy compared to removing equal numbers of peaks at random.

- Use log-TP10K normalization for scATAC-seq data, as alternative normalization methods do not consistently offer superior performance.

- Call peaks in pooled "pseudobulk" samples created from single-cell data, which increases concordance with matched bulk ATAC-seq data.


!!! But LRT isn't suitable for 2-group comparison; a great alternative is Wald.

Pseudobulk count aggregation (AggregateExpression), factorial modeling (~ early_life + late_life + early_life:late_life)
Contrast 
- 1: Adult CS in Control (late_life_R_vs_N) + ChIPseeker peak annotation
Contrast 
- 2: Baseline Early Life (early_life_CS_vs_CTRL) + ChIPseeker peak annotationContrast 
- 3: Priming LRT/Wald (early_lifeCS.late_lifeR) + ChIPseeker peak annotation
- Statistical QC: 
Genomic inflation factor () – should be near 1, if lower too strict filtering
 p-value distributions 
<img width="512" alt="unnamed (7)" src="https://github.com/user-attachments/assets/56ff5e05-b7c1-40e3-9aa5-a6936eb4041e" />

Should declining from left to right side, if as on picture, to strict filtering
MA plots
<img width="512" alt="unnamed (6)" src="https://github.com/user-attachments/assets/90199ac8-0406-4bf0-b85a-968e92bf6bb2" />

It should be narrowed down to the right side, as low-expressed genes show more expression variability.


### 4 Synergistic candidate peak filtering & ChIPseeker annotation
Volcano plot generation with category counts (Synergistic Gained, Synergistic Dampened, NS)

### 5 (Genomic track export & peak overlap analysis)
- BigWig (.bw) track export per cell type across 4 treatment groups (CTRL_N, CTRL_R, CS_N, CS_R) using standard mm10 chromosome lengths
<img width="512" alt="unnamed (5)" src="https://github.com/user-attachments/assets/91b37abc-3825-43d4-8120-cc8e67d9735d" />

- Pairwise peak overlap matrix calculation (raw fragment counts & asymmetric min/max percentages) — check biology context; is it expected    ( In bulk you want between 800000 and 130000 ish. Within a cell type expect it to be smaller)
<img width="512" alt="unnamed (4)" src="https://github.com/user-attachments/assets/a29a1403-0af1-4564-9da2-2eba31bce072" />



Heatmap visualization of peak sharing across cell types – check biology context; is it expected
<img width="512" alt="unnamed (3)" src="https://github.com/user-attachments/assets/2b2968c4-678c-4c0c-b24b-e0236f418fd1" />




# sn/scRNA+sn/scATAC joined analysis

## 17.08_atac+rna analysis 



PURPOSE — joint WNN integration, multi-factorial pseudobulk DEG modeling, RNA-filtered TF motif enrichment & GSEA pathway analysis (single-cell multi-omics)

### 1 (Joint datasets visualization & WNN co-embedding)


Multimodal graph construction (FindMultiModalNeighbors) integrating scRNA and scATAC with modality weighting
Joint Weighted Nearest Neighbor UMAP embedding (wnn.umap) & WNN graph-based clustering (wsnn, algorithm 3)
Modality embedding comparison: Side-by-side UMAP visualization of RNA-only, ATAC-only, and Joint WNN representations grouped by cluster ID and named cell types

<img width="512" alt="unnamed (2)" src="https://github.com/user-attachments/assets/3e8c177a-c53c-4002-bc20-9a46a955cd14" />



Joint clusterization might help to identify clusters better, as it will give more information. 



### 2 (scRNA-seq pseudobulk differential gene expression & annotation)
- Preprocessing:
  
Removal of mitochondrial (^mt-) and zero-expression genes

Pseudobulk sample aggregation (AggregateExpression) and multi-factorial interaction modeling in DESeq2 (~ early_life + late_life + early_life:late_life)

- Contrast extraction:
  Contrast 1: Priming / Synergistic interaction (early_lifeCS.late_lifeR)
  Contrast 2: Late-life re-exposure in controls (late_life_R_vs_N)
  Contrast 3: Baseline early-life effect (early_life_CS_vs_CTRL)
  Contrast 4: Late-life re-exposure in exposed animals (CS_R vs CS_N linear combination)
  
- Gene symbol/chromosome annotation via org.Mm.eg.db and automated export of full ranked tables (for GSEA) and FDR-significant DEG tables (padj < 0.05)

### 3 (Joint scRNA/scATAC downstream analysis: TF motifs & GSEA)
- ATAC coordinate sanitation: Standard chromosome filtering, mm10 sequence trimming (BSgenome), and JASPAR 2020 CORE vertebrate motif initialization (AddMotifs & RegionStats)
- Multi-contrast candidate DA peak processing across 4 exposure conditions (Priming Wald, Late Wald, Priming LRT, Early-Life Baseline Wald)
- RNA-filtered TF motif enrichment:Identification of enriched motifs for gained (log_2FC > 0) and dampened (log_2FC < 0) accessible chromatin peaks (FindMotifs)
- Biological expression gating (filter_motifs_by_rna): Retaining only TFs expressed in > 5% of single cells within at least one treatment groupMotif logo visualization (MotifPlot)
- GSEA functional profiling:Mean peak-level fold-change gene ranking
- Gene Set Enrichment Analysis against MSigDB GO Biological Processes (C5:BP) via fgsea
- Normalized Enrichment Score (NES) pathway visualization bar plots per cell type

<table>
<tr>
<td><img width="512" alt="unnamed (1)" src="https://github.com/user-attachments/assets/2fe946f2-0b5f-4179-9864-1bf50f3ea41a" /></td>
<td><img width="512" alt="unnamed" src="https://github.com/user-attachments/assets/2a44f416-2ef7-4f86-a952-f56bc56c47c6" /></td>
</tr>
</table>
