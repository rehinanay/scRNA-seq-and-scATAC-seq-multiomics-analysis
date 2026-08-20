# ==============================================================================
# PURPOSE: sc/snATAC-seq Dimensionality Reduction, RNA Label Transfer, 
#          Pseudobulk Differential Accessibility (DA) Modeling (DESeq2), 
#          QC Diagnostics, BigWig Track Export & Peak Overlap Heatmaps
# ==============================================================================

library(ggplot2)
library(Seurat)
library(Signac)
library(rtracklayer)
library(GenomicRanges)
library(GenomeInfoDb)
library(DESeq2)
library(tidyverse)
library(ChIPseeker)
library(TxDb.Mmusculus.UCSC.mm10.knownGene)
library(org.Mm.eg.db)
library(pheatmap)
library(Matrix)

set.seed(42)

# ==============================================================================
# #1 (ATAC Dimensionality & Initial Clustering)
# ==============================================================================

#check what you need to use for dims(can be different from rnaseq)
se_integrated_atac_clean <- readRDS("R:/Biochemistry_and_Medical_Genetics/Labs/Jones/LabUsers/Rehina/data/with_atac/processed/13 dims + cleaned/29.07_se_integrated_atac_clean_filtered_p0.5_6.rds")    # define path of seurat object with atac

ElbowPlot(se_integrated_atac_clean, reduction = "lsi")   # determine number of PC to use
Signac::DepthCor(se_integrated_atac_clean)    #use only PC close to 0

# clastering
DefaultAssay(se_integrated_atac_clean) <- "ATAC"
se_integrated_atac_clean_filtered_p0.5 <- Signac::FindTopFeatures(se_integrated_atac_clean, min.cutoff = 'q0')
se_integrated_atac_clean_filtered_p0.5 <- Signac::RunTFIDF(se_integrated_atac_clean_filtered_p0.5)
se_integrated_atac_clean_filtered_p0.5 <- Signac::RunSVD(se_integrated_atac_clean_filtered_p0.5)
se_integrated_atac_clean_filtered_p0.5 <- FindNeighbors(object = se_integrated_atac_clean_filtered_p0.5, reduction = 'lsi', dims = 2:13)      # specify n of PC based on atac data
se_integrated_atac_clean_filtered_p0.5 <- FindClusters(object = se_integrated_atac_clean_filtered_p0.5, verbose = FALSE, algorithm = 3)
se_integrated_atac_clean_filtered_p0.5 <- RunUMAP(object = se_integrated_atac_clean_filtered_p0.5, reduction = 'lsi', dims = 2:13)            # specify n of PC based on atac data
DimPlot(object = se_integrated_atac_clean_filtered_p0.5, label = FALSE)


# ==============================================================================
# #2 (scRNA-to-scATAC Label Transfer & Confidence Filtering)
# ==============================================================================

# atac data cleaning
seurat_obj <- readRDS("R:/Biochemistry_and_Medical_Genetics/Labs/Jones/LabUsers/Rehina/data/no_atac/processed/09.07_cleaned_cells_11dims_0.4res.rds")        # define path of seurat object with only rna   
good_cells <- colnames(seurat_obj)
se_integrated_atac_clean_20.07.26 <- subset(se_integrated_atac_clean, cells = good_cells)  

#labeling transfer
transfer.anchors <- FindTransferAnchors(
  reference = seurat_obj,                
  query = se_integrated_atac_clean_filtered_p0.5,      
  features = VariableFeatures(object = seurat_obj),
  reference.assay = "RNA",
  query.assay = "RNA",                    
  reduction = "rpca" 
)

# Step 2: ACTUALLY TRANSFER THE LABELS (This is the missing step!)
celltype.predictions <- TransferData(
  anchorset = transfer.anchors,
  refdata = seurat_obj$clean_clusters_res.0.4, # <-- Make sure 'cell_type' matches your RNA metadata column!
  weight.reduction = se_integrated_atac_clean_filtered_p0.5[["lsi"]],
  dims = 2:13        # specify n of PC based on atac data
)

# Step 3: Add predicted labels to your ATAC metadata
se_integrated_atac_clean_20.07.26 <- AddMetaData(
  object = se_integrated_atac_clean_20.07.26, 
  metadata = celltype.predictions
)

# Step 4: Set the predicted IDs as your main cell_type column
se_integrated_atac_clean_20.07.26$cell_type <- se_integrated_atac_clean_20.07.26$predicted.id

# Set the transferred cluster labels as the active identities
Idents(se_integrated_atac_clean_20.07.26) <- "predicted.id"

#labelling
# 1. Define your cluster-to-cell-type mapping
cluster_annotations <- c(
  "0" = "EC", 
  "1" = "AT2", 
  "2" = "Col13+FB", 
  "3" = "AT1",
  "4" = "club",
  "5" = "cill", 
  "6" = "cEC",
  "7" = "AM", 
  "8" = "Peri",
  "9" = "Mes"
)

# 2. Rename active identities in your object
se_integrated_atac_clean_20.07.26 <- RenameIdents(
  object = se_integrated_atac_clean_20.07.26, 
  cluster_annotations
)

# 3. Save cell types into metadata for permanent storage
se_integrated_atac_clean_20.07.26$cell_type <- Idents(se_integrated_atac_clean_20.07.26)

#saveRDS(object = `se_integrated_atac_clean_20.07.26`, file = "se_integrated_atac_clean_24.07.26.rds")

se_integrated_atac_clean_20.07.26 <- AddMetaData(se_integrated_atac_clean_20.07.26, metadata = celltype.predictions)
DimPlot(se_integrated_atac_clean_20.07.26, reduction = "umap", group.by = "predicted.id", label = TRUE)

# Check overall transfer confidence (0 to 1 scale)
summary(se_integrated_atac_clean_20.07.26$prediction.score.max)

# Visualize transfer score distribution across clusters
VlnPlot(
  se_integrated_atac_clean_20.07.26, 
  features = "prediction.score.max", 
  group.by = "predicted.id", 
  pt.size = 0.1
) + NoLegend()


# ==============================================================================
# Filter Low-Confidence Cells (< 0.5) and Save as New Object
# ==============================================================================

high_conf_cells <- rownames(
  se_integrated_atac_clean_20.07.26@meta.data[
    !is.na(se_integrated_atac_clean_20.07.26$prediction.score.max) & 
      se_integrated_atac_clean_20.07.26$prediction.score.max >= 0.5, 
  ]
)

se_integrated_atac_clean_filtered_p0.5_6 <- subset(
  se_integrated_atac_clean_20.07.26, 
  cells = high_conf_cells
)

# 2. Re-verify the low confidence cell count (MUST print 0)
sum(se_integrated_atac_clean_filtered_p0.5_6$prediction.score.max < 0.5, na.rm = TRUE)

saveRDS(object = se_integrated_atac_clean_filtered_p0.5_6, file = "se_integrated_atac_clean_filtered_p0.5_6.rds")


# Step 1 reclastering on cleaned object
DefaultAssay(se_integrated_atac_clean_filtered_p0.5_6) <- "ATAC"
se_integrated_atac_clean_filtered_p0.5_6 <- Signac::FindTopFeatures(se_integrated_atac_clean_filtered_p0.5_6, min.cutoff = 'q0')
se_integrated_atac_clean_filtered_p0.5_6 <- Signac::RunTFIDF(se_integrated_atac_clean_filtered_p0.5_6)
se_integrated_atac_clean_filtered_p0.5_6 <- Signac::RunSVD(se_integrated_atac_clean_filtered_p0.5_6)
se_integrated_atac_clean_filtered_p0.5_6 <- FindNeighbors(object = se_integrated_atac_clean_filtered_p0.5_6, reduction = 'lsi', dims = 2:13)        # specify n of PC based on atac data
se_integrated_atac_clean_filtered_p0.5_6 <- FindClusters(object = se_integrated_atac_clean_filtered_p0.5_6, verbose = FALSE, algorithm = 3)
se_integrated_atac_clean_filtered_p0.5_6 <- RunUMAP(object = se_integrated_atac_clean_filtered_p0.5_6, reduction = 'lsi', dims = 2:13)              # specify n of PC based on atac data
DimPlot(object = se_integrated_atac_clean_filtered_p0.5_6, label = FALSE)

# Find transfer anchors
transfer.anchors <- FindTransferAnchors(
  reference = seurat_obj,                
  query = se_integrated_atac_clean_filtered_p0.5_6,      
  features = VariableFeatures(object = seurat_obj),
  reference.assay = "RNA",
  query.assay = "RNA",                    
  reduction = "rpca" 
)

# Step 2: Transfer the labels
celltype.predictions <- TransferData(
  anchorset = transfer.anchors,
  refdata = seurat_obj$clean_clusters_res.0.4,
  weight.reduction = se_integrated_atac_clean_filtered_p0.5_6[["lsi"]],
  dims = 2:13                                                           # specify n of PC based on atac data
)

# Step 3: Add predicted labels to your ATAC metadata
se_integrated_atac_clean_filtered_p0.5_6 <- AddMetaData(
  object = se_integrated_atac_clean_filtered_p0.5_6, 
  metadata = celltype.predictions
)

# Step 4: Set the predicted IDs as your main cell_type column
se_integrated_atac_clean_filtered_p0.5_6$cell_type <- se_integrated_atac_clean_filtered_p0.5_6$predicted.id
Idents(se_integrated_atac_clean_filtered_p0.5_6) <- "predicted.id"

# Step 5: Define cluster-to-cell-type mapping
cluster_annotations <- c(
  "0" = "EC", 
  "1" = "AT2", 
  "2" = "Col13+FB", 
  "3" = "AT1",
  "4" = "club",
  "5" = "cill", 
  "6" = "cEC",
  "7" = "AM", 
  "8" = "Peri",
  "9" = "Mes"
)

# Step 6: Rename active identities
se_integrated_atac_clean_filtered_p0.5_6 <- RenameIdents(
  object = se_integrated_atac_clean_filtered_p0.5_6, 
  cluster_annotations
)

# Step 7: Save cell types into metadata
se_integrated_atac_clean_filtered_p0.5_6$cell_type <- Idents(se_integrated_atac_clean_filtered_p0.5_6)

# Step 8: Plotting
DimPlot(
  se_integrated_atac_clean_filtered_p0.5_6, 
  reduction = "umap", 
  group.by = "cell_type", 
  label = TRUE, 
  repel = TRUE
) + ggtitle("ATAC Cells Annotated by Transferred RNA Labels")

# Step 9: Check prediction score metrics
summary(se_integrated_atac_clean_filtered_p0.5_6$prediction.score.max)      # sometimes you need to repite from Step 1, so after reclustering you will have stable confidence of at least 0.5. Remember to change everywhere file name to a new one(so each step will be done with last version).It can take a lot of attempts(in my case 6).

VlnPlot(
  se_integrated_atac_clean_filtered_p0.5_6, 
  features = "prediction.score.max", 
  group.by = "predicted.id", 
  pt.size = 0.1
) + NoLegend()

# Step 10: Save RDS object
saveRDS(
  object = se_integrated_atac_clean_filtered_p0.5_6, 
  file = "se_integrated_atac_clean_filtered_p0.5_6.rds"
)


# ==============================================================================
# #3 (DA analysis — DESeq2 Wald Test)
# ==============================================================================

# ==============================================================================
# Pseudobulk Differential Accessibility (DA) Analysis: Adult CS within Control - Wald
# ==============================================================================

# Setup Output Directory 
res_out <- "./28.07_se_integrated_atac_clean_filtered_p0.5_6/"
dir.create(res_out, showWarnings = FALSE, recursive = TRUE)

my_object <- readRDS("R:/Biochemistry_and_Medical_Genetics/Labs/Jones/LabUsers/Rehina/data/with_atac/processed/13 dims + cleaned/29.07_se_integrated_atac_clean_filtered_p0.5_6.rds")   #cleaned atac seurat object
my_object$sample_id <- my_object$sample

DefaultAssay(my_object) <- "ATAC" 
Idents(my_object) <- "cell_type"
cell_types <- unique(Idents(my_object))
cell_types <- cell_types[!is.na(cell_types)]

txdb <- TxDb.Mmusculus.UCSC.mm10.knownGene

for (ct in cell_types) {
  
  message("\n=======================================================")
  message(" Processing Cluster / Cell Type: ", ct)
  message("=======================================================")
  
  cell_subset <- subset(my_object, idents = ct)
  
  if (ncol(cell_subset) < 20) {
    warning("Skipping cluster '", ct, "' due to insufficient cells (< 20).")
    next
  }
  
  # Step 1: Pseudobulk Aggregation
  pseudo_seurat <- tryCatch({
    AggregateExpression(
      cell_subset, 
      assays = "ATAC", 
      return.seurat = TRUE, 
      group.by = c("group", "sample_id")
    )
  }, error = function(e) {
    warning("Aggregation failed for cluster '", ct, "': ", e$message)
    return(NULL)
  })
  
  if (is.null(pseudo_seurat)) next
  
  counts_matrix <- GetAssayData(pseudo_seurat, assay = "ATAC", layer = "counts")
  
  # Step 2: Prepare Sample Metadata
  coldata <- data.frame(
    sample_id = colnames(counts_matrix),
    group     = pseudo_seurat$group,
    row.names = colnames(counts_matrix)
  )
  
  coldata$early_life <- ifelse(grepl("^CS", coldata$sample_id), "CS", "CTRL")
  coldata$late_life  <- ifelse(grepl("-N_", coldata$sample_id), "N", "R")
  
  coldata$early_life <- factor(coldata$early_life, levels = c("CTRL", "CS"))
  coldata$late_life  <- factor(coldata$late_life,  levels = c("N", "R"))
  
  # Step 3: Minimal Group Filtering
  groups <- unique(coldata$group)
  keep <- Reduce(`|`, lapply(groups, function(g) {
    rowSums(counts_matrix[, coldata$group == g, drop = FALSE]) >= 5
  }))
  
  counts_filtered <- counts_matrix[keep, ]
  
  if (nrow(counts_filtered) < 50) {
    warning("Too few peaks passed QC for cluster '", ct, "'. Skipping.")
    next
  }
  
  # Step 4: Fit DESeq2 Model with Wald Test
  dds_obj <- DESeqDataSetFromMatrix(
    countData = as.matrix(counts_filtered),
    colData   = coldata,
    design    = ~ early_life + late_life + early_life:late_life
  )
  
  dds_obj <- estimateSizeFactors(dds_obj, type = "poscounts")
  
  dds <- tryCatch({
    # Using Wald test for direct pairwise log2FC and p-value estimates
    DESeq(dds_obj, test = "Wald", fitType = "local")
  }, error = function(e) {
    warning("DESeq2 model fitting failed for cluster '", ct, "': ", e$message)
    return(NULL)
  })
  
  if (is.null(dds)) next
  
  # Step 5: Extract Adult CS within Control (late_life_R_vs_N evaluates CTRL_R vs CTRL_N)
  res <- results(dds, name = "late_life_R_vs_N")
  
  res_df <- as.data.frame(res)
  res_df$peak_id <- rownames(res_df)
  
  res_df$fold_change <- ifelse(
    res_df$log2FoldChange >= 0,
    2^(res_df$log2FoldChange),
    -1 * (2^abs(res_df$log2FoldChange))
  )
  
  # Save complete, unfiltered results
  write.csv(res_df, paste0(res_out, "Full_DESeq2_Cluster_", ct, ".csv"), row.names = FALSE)
  
  # Filter candidates
  candidate_peaks <- res_df %>% 
    filter(!is.na(pvalue) & pvalue < 0.001 & abs(log2FoldChange) > 0.58)
  
  message("--> Found ", nrow(candidate_peaks), " candidate DA peaks (p < 0.001, |log2FC| > 0.58).")
  
  # Step 6: Annotate Candidate Peaks
  if (nrow(candidate_peaks) > 0) {
    message("--> Annotating candidate DA peaks with ChIPseeker...")
    
    peaks_gr <- tryCatch({
      Signac::StringToGRanges(candidate_peaks$peak_id, sep = c("-", "-"))
    }, error = function(e) {
      Signac::StringToGRanges(candidate_peaks$peak_id, sep = c(":", "-"))
    })
    
    canonical_chroms <- paste0("chr", c(1:19, "X", "Y", "M"))
    is_canonical <- as.character(seqnames(peaks_gr)) %in% canonical_chroms
    
    peaks_gr_clean <- peaks_gr[is_canonical]
    candidate_peaks_clean <- candidate_peaks[is_canonical, ]
    
    if (length(peaks_gr_clean) > 0) {
      peak_annot <- annotatePeak(
        peaks_gr_clean, 
        tssRegion = c(-3000, 3000), 
        TxDb = txdb, 
        annoDb = "org.Mm.eg.db"
      )
      
      annot_df <- as.data.frame(peak_annot)
      sig_annotated <- cbind(candidate_peaks_clean, annot_df)
      sig_annotated$cluster <- ct
      sig_annotated <- sig_annotated[order(sig_annotated$pvalue), ]
      
      out_file <- paste0(res_out, "DA_Peaks_Cluster_", ct, "_Control_AdultCS_Candidate_Hits.csv")
      write.csv(sig_annotated, file = out_file, row.names = FALSE)
      message("--> Successfully saved: ", out_file)
    }
  } else {
    message("--> No candidate DA peaks (p < 0.001) found for cluster: ", ct)
  }
}


# ==============================================================================
# QC & Genomic Inflation Factor Analysis (Adult CS within Controls)
# ==============================================================================

calc_lambda <- function(pvals) {
  p_clean <- pvals[!is.na(pvals) & is.finite(pvals) & pvals < 1 & pvals > 0]
  if (length(p_clean) == 0) return(NA)
  chisq <- qchisq(1 - p_clean, 1)
  return(median(chisq) / qchisq(0.5, 1))
}

lambda_summary <- data.frame(Cluster = character(), Lambda = numeric(), Candidate_Peaks = numeric())

# Loop through unique cell types
for (ct in cell_types) {
  
  ct_str <- as.character(ct)
  
  # Robust file path check
  file_name <- file.path(res_out, paste0("late_DESeq2_Cluster_", ct_str, ".csv"))
  
  # Fallback check in case files were saved without folder slash
  if (!file.exists(file_name)) {
    file_name <- paste0(res_out, "Full_DESeq2_Cluster_", ct_str, ".csv")
  }
  
  if (!file.exists(file_name)) {
    warning("File not found for cluster '", ct_str, "': ", file_name)
    next
  }
  
  res_full <- read.csv(file_name)
  
  # Calculate Lambda (inflation factor)
  lam_val <- calc_lambda(res_full$pvalue)
  
  # Define candidate peaks (p < 0.001 & |log2FC| > 0.58)
  res_full$is_candidate <- !is.na(res_full$pvalue) & res_full$pvalue < 0.001 & abs(res_full$log2FoldChange) > 0.58
  num_candidates <- sum(res_full$is_candidate, na.rm = TRUE)
  
  lambda_summary <- rbind(lambda_summary, data.frame(
    Cluster = ct_str,
    Lambda = round(lam_val, 3),
    Candidate_Peaks = num_candidates
  ))
  
  # ---------------------------------------------------------------------------
  # 1. P-value Histogram
  # ---------------------------------------------------------------------------
  p_hist <- ggplot(res_full, aes(x = pvalue)) +
    geom_histogram(bins = 50, fill = "#2b5c8f", color = "white") +
    theme_classic() +
    labs(
      title = paste0("P-value Distribution - Cluster ", ct_str),
      subtitle = paste0("Adult CS in Control (CTRL_R vs CTRL_N) | Lambda = ", round(lam_val, 2)),
      x = "Raw P-value", 
      y = "Count"
    )
  
  ggsave(file.path(res_out, paste0("QC_Pval_Hist_Cluster_", ct_str, ".png")), plot = p_hist, width = 6, height = 4)
  
  # ---------------------------------------------------------------------------
  # 2. MA Plot
  # ---------------------------------------------------------------------------
  p_ma <- ggplot(res_full, aes(x = log10(baseMean + 1), y = log2FoldChange)) +
    geom_point(aes(color = is_candidate), alpha = 0.4, size = 1) +
    scale_color_manual(
      values = c("FALSE" = "grey60", "TRUE" = "#d95f02"), 
      labels = c("NS", "Candidate Peak")
    ) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
    theme_classic() +
    labs(
      title = paste0("MA Plot - Cluster ", ct_str),
      subtitle = "Adult CS Exposure in Controls (CTRL_R vs CTRL_N)",
      x = "log10(Mean Accessibility)",
      y = "log2 Fold Change",
      color = "Status"
    )
  
  ggsave(file.path(res_out, paste0("QC_MA_Plot_Cluster_", ct_str, ".png")), plot = p_ma, width = 6, height = 4)
}

# Print summary table of Lambda inflation factors
print(lambda_summary)


# ==============================================================================
# Pseudobulk Differential Accessibility (DA) Analysis: Baseline Early Life (CS_N vs CTRL_N)
# ==============================================================================

# Setup Output Directory 
res_out <- "./29.07_se_integrated_atac_clean_filtered_p0.5_6/"
dir.create(res_out, showWarnings = FALSE, recursive = TRUE)

my_object <- readRDS("R:/Biochemistry_and_Medical_Genetics/Labs/Jones/LabUsers/Rehina/data/29.07_se_integrated_atac_clean_filtered_p0.5_6.rds")
my_object$sample_id <- my_object$sample

DefaultAssay(my_object) <- "ATAC" 
Idents(my_object) <- "cell_type"
cell_types <- unique(Idents(my_object))
cell_types <- cell_types[!is.na(cell_types)]

txdb <- TxDb.Mmusculus.UCSC.mm10.knownGene

for (ct in cell_types) {
  
  message("\n=======================================================")
  message(" Processing Cluster / Cell Type: ", ct)
  message("=======================================================")
  
  cell_subset <- subset(my_object, idents = ct)
  
  if (ncol(cell_subset) < 20) {
    warning("Skipping cluster '", ct, "' due to insufficient cells (< 20).")
    next
  }
  
  # Step 1: Pseudobulk Aggregation
  pseudo_seurat <- tryCatch({
    AggregateExpression(
      cell_subset, 
      assays = "ATAC", 
      return.seurat = TRUE, 
      group.by = c("group", "sample_id")
    )
  }, error = function(e) {
    warning("Aggregation failed for cluster '", ct, "': ", e$message)
    return(NULL)
  })
  
  if (is.null(pseudo_seurat)) next
  
  counts_matrix <- GetAssayData(pseudo_seurat, assay = "ATAC", layer = "counts")
  
  # Step 2: Prepare Sample Metadata
  coldata <- data.frame(
    sample_id = colnames(counts_matrix),
    group     = pseudo_seurat$group,
    row.names = colnames(counts_matrix)
  )
  
  coldata$early_life <- ifelse(grepl("^CS", coldata$sample_id), "CS", "CTRL")
  coldata$late_life  <- ifelse(grepl("-N_", coldata$sample_id), "N", "R")
  
  coldata$early_life <- factor(coldata$early_life, levels = c("CTRL", "CS"))
  coldata$late_life  <- factor(coldata$late_life,  levels = c("N", "R"))
  
  # Step 3: Minimal Group Filtering
  groups <- unique(coldata$group)
  keep <- Reduce(`|`, lapply(groups, function(g) {
    rowSums(counts_matrix[, coldata$group == g, drop = FALSE]) >= 5
  }))
  
  counts_filtered <- counts_matrix[keep, ]
  
  if (nrow(counts_filtered) < 50) {
    warning("Too few peaks passed QC for cluster '", ct, "'. Skipping.")
    next
  }
  
  # Step 4: Fit DESeq2 Model with Wald Test
  dds_obj <- DESeqDataSetFromMatrix(
    countData = as.matrix(counts_filtered),
    colData   = coldata,
    design    = ~ early_life + late_life + early_life:late_life
  )
  
  dds_obj <- estimateSizeFactors(dds_obj, type = "poscounts")
  
  dds <- tryCatch({
    # Using Wald test for direct pairwise log2FC and p-value estimates
    DESeq(dds_obj, test = "Wald", fitType = "local")
  }, error = function(e) {
    warning("DESeq2 model fitting failed for cluster '", ct, "': ", e$message)
    return(NULL)
  })
  
  if (is.null(dds)) next
  
  # Step 5: Extract Baseline Early Life Effect (CS_N vs CTRL_N at reference late_life = N)
  res <- results(dds, name = "early_life_CS_vs_CTRL")
  
  res_df <- as.data.frame(res)
  res_df$peak_id <- rownames(res_df)
  
  res_df$fold_change <- ifelse(
    res_df$log2FoldChange >= 0,
    2^(res_df$log2FoldChange),
    -1 * (2^abs(res_df$log2FoldChange))
  )
  
  # Save complete, unfiltered results
  full_out_file <- file.path(res_out, paste0("Full_DESeq2_Cluster_", ct, ".csv"))
  write.csv(res_df, full_out_file, row.names = FALSE)
  
  # Filter candidates
  candidate_peaks <- res_df %>% 
    filter(!is.na(pvalue) & pvalue < 0.001 & abs(log2FoldChange) > 0.58)
  
  message("--> Found ", nrow(candidate_peaks), " candidate DA peaks (p < 0.001, |log2FC| > 0.58).")
  
  # Step 6: Annotate Candidate Peaks
  if (nrow(candidate_peaks) > 0) {
    message("--> Annotating candidate DA peaks with ChIPseeker...")
    
    peaks_gr <- tryCatch({
      Signac::StringToGRanges(candidate_peaks$peak_id, sep = c("-", "-"))
    }, error = function(e) {
      Signac::StringToGRanges(candidate_peaks$peak_id, sep = c(":", "-"))
    })
    
    canonical_chroms <- paste0("chr", c(1:19, "X", "Y", "M"))
    is_canonical <- as.character(seqnames(peaks_gr)) %in% canonical_chroms
    
    peaks_gr_clean <- peaks_gr[is_canonical]
    candidate_peaks_clean <- candidate_peaks[is_canonical, ]
    
    if (length(peaks_gr_clean) > 0) {
      peak_annot <- annotatePeak(
        peaks_gr_clean, 
        tssRegion = c(-3000, 3000), 
        TxDb = txdb, 
        annoDb = "org.Mm.eg.db"
      )
      
      annot_df <- as.data.frame(peak_annot)
      sig_annotated <- cbind(candidate_peaks_clean, annot_df)
      sig_annotated$cluster <- ct
      sig_annotated <- sig_annotated[order(sig_annotated$pvalue), ]
      
      cand_out_file <- file.path(res_out, paste0("DA_Peaks_Cluster_", ct, "_Baseline_EarlyLife_Candidate_Hits.csv"))
      write.csv(sig_annotated, file = cand_out_file, row.names = FALSE)
      message("--> Successfully saved: ", cand_out_file)
    }
  } else {
    message("--> No candidate DA peaks (p < 0.001) found for cluster: ", ct)
  }
}


# ==============================================================================
# QC & Genomic Inflation Factor Analysis (Baseline Early Life: CS_N vs CTRL_N)
# ==============================================================================

calc_lambda <- function(pvals) {
  p_clean <- pvals[!is.na(pvals) & is.finite(pvals) & pvals < 1 & pvals > 0]
  if (length(p_clean) == 0) return(NA)
  chisq <- qchisq(1 - p_clean, 1)
  return(median(chisq) / qchisq(0.5, 1))
}

lambda_summary <- data.frame(Cluster = character(), Lambda = numeric(), Candidate_Peaks = numeric())

# Loop through unique cell types
for (ct in cell_types) {
  
  ct_str <- as.character(ct)
  file_name <- file.path(res_out, paste0("Full_DESeq2_Cluster_", ct_str, ".csv"))
  
  if (!file.exists(file_name)) {
    warning("File not found for cluster '", ct_str, "': ", file_name)
    next
  }
  
  res_full <- read.csv(file_name)
  
  # Calculate Lambda (inflation factor)
  lam_val <- calc_lambda(res_full$pvalue)
  
  # Define candidate peaks (p < 0.001 & |log2FC| > 0.58)
  res_full$is_candidate <- !is.na(res_full$pvalue) & res_full$pvalue < 0.001 & abs(res_full$log2FoldChange) > 0.58
  num_candidates <- sum(res_full$is_candidate, na.rm = TRUE)
  
  lambda_summary <- rbind(lambda_summary, data.frame(
    Cluster = ct_str,
    Lambda = round(lam_val, 3),
    Candidate_Peaks = num_candidates
  ))
  
  # 1. P-value Histogram
  p_hist <- ggplot(res_full, aes(x = pvalue)) +
    geom_histogram(bins = 50, fill = "#2b5c8f", color = "white") +
    theme_classic() +
    labs(
      title = paste0("P-value Distribution - Cluster ", ct_str),
      subtitle = paste0("Early Life Baseline (CS_N vs CTRL_N) | Lambda = ", round(lam_val, 2)),
      x = "Raw P-value", 
      y = "Count"
    )
  
  ggsave(file.path(res_out, paste0("QC_Pval_Hist_Cluster_", ct_str, ".png")), plot = p_hist, width = 6, height = 4)
  
  # 2. MA Plot
  p_ma <- ggplot(res_full, aes(x = log10(baseMean + 1), y = log2FoldChange)) +
    geom_point(aes(color = is_candidate), alpha = 0.4, size = 1) +
    scale_color_manual(
      values = c("FALSE" = "grey60", "TRUE" = "#d95f02"), 
      labels = c("NS", "Candidate Peak")
    ) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
    theme_classic() +
    labs(
      title = paste0("MA Plot - Cluster ", ct_str),
      subtitle = "Early Life Baseline Exposure (CS_N vs CTRL_N)",
      x = "log10(Mean Accessibility)",
      y = "log2 Fold Change",
      color = "Status"
    )
  
  ggsave(file.path(res_out, paste0("QC_MA_Plot_Cluster_", ct_str, ".png")), plot = p_ma, width = 6, height = 4)
}

# Print summary table of Lambda inflation factors
message("\nLambda Summary for Early-Life Baseline Contrast:")
print(lambda_summary)


# ==============================================================================
# Pseudobulk Differential Accessibility: Priming (Wald)
# ==============================================================================

folder_path <- "\\\\research-smb\\RFHS\\Biochemistry_and_Medical_Genetics\\Labs\\Jones\\LabUsers\\Rehina\\data\\"

# 1. Setup Output Directory 
res_out <- file.path(folder_path, "synergy_interaction_results")
dir.create(res_out, showWarnings = FALSE, recursive = TRUE)

my_object <- se_integrated_atac_clean_filtered_p0.5_6
my_object$sample_id <- my_object$sample

DefaultAssay(my_object) <- "ATAC" 
Idents(my_object) <- "cell_type"
cell_types <- unique(Idents(my_object))
cell_types <- cell_types[!is.na(cell_types)]

txdb <- TxDb.Mmusculus.UCSC.mm10.knownGene

for (ct in cell_types) {
  
  ct_str <- as.character(ct)
  message("\n=======================================================")
  message(" Processing Interaction for Cluster: ", ct_str)
  message("=======================================================")
  
  cell_subset <- subset(my_object, idents = ct_str)
  
  if (ncol(cell_subset) < 20) {
    warning("Skipping cluster '", ct_str, "' due to insufficient cells (< 20).")
    next
  }
  
  # Step 1: Pseudobulk Aggregation
  pseudo_seurat <- tryCatch({
    AggregateExpression(
      cell_subset, 
      assays = "ATAC", 
      return.seurat = TRUE, 
      group.by = c("group", "sample_id")
    )
  }, error = function(e) {
    warning("Aggregation failed for cluster '", ct_str, "': ", e$message)
    return(NULL)
  })
  
  if (is.null(pseudo_seurat)) next
  
  counts_matrix <- GetAssayData(pseudo_seurat, assay = "ATAC", layer = "counts")
  
  # Step 2: Metadata Factor Levels
  coldata <- data.frame(
    sample_id = colnames(counts_matrix),
    group     = pseudo_seurat$group,
    row.names = colnames(counts_matrix)
  )
  
  coldata$early_life <- factor(ifelse(grepl("^CS", coldata$sample_id), "CS", "CTRL"), levels = c("CTRL", "CS"))
  coldata$late_life  <- factor(ifelse(grepl("-N_", coldata$sample_id), "N", "R"), levels = c("N", "R"))
  
  # Step 3: Minimal Group Filtering
  groups <- unique(coldata$group)
  keep <- Reduce(`|`, lapply(groups, function(g) {
    rowSums(counts_matrix[, coldata$group == g, drop = FALSE]) >= 5
  }))
  
  counts_filtered <- counts_matrix[keep, ]
  
  if (nrow(counts_filtered) < 50) {
    warning("Too few peaks passed QC for cluster '", ct_str, "'. Skipping.")
    next
  }
  
  # Step 4: Fit Model with Wald Test
  dds_obj <- DESeqDataSetFromMatrix(
    countData = as.matrix(counts_filtered),
    colData   = coldata,
    design    = ~ early_life + late_life + early_life:late_life
  )
  
  dds_obj <- estimateSizeFactors(dds_obj, type = "poscounts")
  
  dds <- tryCatch({
    DESeq(dds_obj, test = "Wald", fitType = "local")
  }, error = function(e) {
    warning("DESeq2 model fitting failed for cluster '", ct_str, "': ", e$message)
    return(NULL)
  })
  
  if (is.null(dds)) next
  
  # Step 5: Extract Interaction Contrast
  res <- results(dds, name = "early_lifeCS.late_lifeR")
  
  res_df <- as.data.frame(res)
  res_df$peak_id <- rownames(res_df)
  
  res_df$fold_change <- ifelse(
    res_df$log2FoldChange >= 0,
    2^(res_df$log2FoldChange),
    -1 * (2^abs(res_df$log2FoldChange))
  )
  
  # Save complete result table
  out_csv <- file.path(res_out, paste0("Priming_wald_Cluster_", ct_str, ".csv"))
  write.csv(res_df, out_csv, row.names = FALSE)
  message("--> Saved full interaction table: ", out_csv)
  
  # Filter synergistic candidate peaks
  candidate_peaks <- res_df %>% 
    filter(!is.na(pvalue) & pvalue < 0.001 & abs(log2FoldChange) > 0.58)
  
  message("--> Found ", nrow(candidate_peaks), " candidate synergistic peaks (p < 0.001, |log2FC| > 0.58).")
  
  # Step 6: Annotate Candidate Peaks
  if (nrow(candidate_peaks) > 0) {
    peaks_gr <- tryCatch({
      Signac::StringToGRanges(candidate_peaks$peak_id, sep = c("-", "-"))
    }, error = function(e) {
      Signac::StringToGRanges(candidate_peaks$peak_id, sep = c(":", "-"))
    })
    
    canonical_chroms <- paste0("chr", c(1:19, "X", "Y", "M"))
    is_canonical <- as.character(seqnames(peaks_gr)) %in% canonical_chroms
    
    peaks_gr_clean <- peaks_gr[is_canonical]
    candidate_peaks_clean <- candidate_peaks[is_canonical, ]
    
    if (length(peaks_gr_clean) > 0) {
      peak_annot <- annotatePeak(
        peaks_gr_clean, 
        tssRegion = c(-3000, 3000), 
        TxDb = txdb, 
        annoDb = "org.Mm.eg.db"
      )
      
      annot_df <- as.data.frame(peak_annot)
      sig_annotated <- cbind(candidate_peaks_clean, annot_df)
      sig_annotated$cluster <- ct_str
      sig_annotated <- sig_annotated[order(sig_annotated$pvalue), ]
      
      annot_file <- file.path(res_out, paste0("Synergy_DA_Peaks_Cluster_", ct_str, "_Candidate_Hits.csv"))
      write.csv(sig_annotated, file = annot_file, row.names = FALSE)
      message("--> Saved annotated candidate hits: ", annot_file)
    }
  }
}


# ==============================================================================
# QC & Genomic Inflation Factor Analysis: Priming
#==============================================================================\

calc_lambda <- function(pvals) {
  p_clean <- pvals[!is.na(pvals) & is.finite(pvals) & pvals < 1 & pvals > 0]
  if (length(p_clean) == 0) return(NA)
  chisq <- qchisq(1 - p_clean, 1)
  return(median(chisq) / qchisq(0.5, 1))
}

# Define folder path pointing to your synergy results directory
synergy_res_out <- file.path(folder_path, "priming_results")

lambda_summary <- data.frame(Cluster = character(), Lambda = numeric(), Candidate_Peaks = numeric())

for (ct in cell_types) {
  
  ct_str <- as.character(ct)
  
  # Search for the interaction CSV file
  file_name <- file.path(synergy_res_out, paste0("Priming_wald_Cluster_", ct_str, ".csv"))
  
  # Fallback check for alternative folder formatting
  if (!file.exists(file_name)) {
    file_name <- list.files(
      path = folder_path, 
      pattern = paste0("Priming_wald_Cluster_", ct_str, "\\.csv$"), 
      full.names = TRUE
    )[1]
  }
  
  if (is.na(file_name) || !file.exists(file_name)) {
    warning("File not found for cluster '", ct_str, "'. Skipping QC plots.")
    next
  }
  
  res_full <- read.csv(file_name)
  
  # Calculate Lambda (genomic inflation factor)
  lam_val <- calc_lambda(res_full$pvalue)
  
  # Identify candidate synergistic peaks (p < 0.001 & |log2FC| > 0.58)
  res_full$is_candidate <- !is.na(res_full$pvalue) & res_full$pvalue < 0.001 & abs(res_full$log2FoldChange) > 0.58
  num_candidates <- sum(res_full$is_candidate, na.rm = TRUE)
  
  lambda_summary <- rbind(lambda_summary, data.frame(
    Cluster = ct_str,
    Lambda = round(lam_val, 3),
    Candidate_Peaks = num_candidates
  ))
  
  # ---------------------------------------------------------------------------
  # 1. P-value Histogram
  # ---------------------------------------------------------------------------
  p_hist <- ggplot(res_full, aes(x = pvalue)) +
    geom_histogram(bins = 50, fill = "#2b5c8f", color = "white") +
    theme_classic() +
    labs(
      title = paste0("P-value Distribution - Cluster ", ct_str),
      subtitle = paste0("Priming (Wald) | Lambda = ", round(lam_val, 2)),
      x = "Raw P-value", 
      y = "Count"
    )
  
  ggsave(
    file.path(synergy_res_out, paste0("QC_Pval_Hist_Cluster_", ct_str, ".png")), 
    plot = p_hist, 
    width = 6, 
    height = 4
  )
  
  # ---------------------------------------------------------------------------
  # 2. MA Plot
  # ---------------------------------------------------------------------------
  p_ma <- ggplot(res_full, aes(x = log10(baseMean + 1), y = log2FoldChange)) +
    geom_point(aes(color = is_candidate), alpha = 0.4, size = 1) +
    scale_color_manual(
      values = c("FALSE" = "grey60", "TRUE" = "#d95f02"), 
      labels = c("NS", "Synergistic Peak")
    ) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
    theme_classic() +
    labs(
      title = paste0("MA Plot - Cluster ", ct_str),
      subtitle = "Interaction Effect: (CS_R - CS_N) - (CTRL_R - CTRL_N)",
      x = "log10(Mean Accessibility)",
      y = "Interaction log2 Fold Change",
      color = "Status"
    )
  
  ggsave(
    file.path(synergy_res_out, paste0("QC_MA_Plot_Cluster_", ct_str, ".png")), 
    plot = p_ma, 
    width = 6, 
    height = 4
  )
}

# Print summary table of Lambda values across all clusters
print(lambda_summary)


#volcano plot

# 1. Define folder path explicitly
folder_path <- "\\\\research-smb\\RFHS\\Biochemistry_and_Medical_Genetics\\Labs\\Jones\\LabUsers\\Rehina\\data\\se_integrated_atac_clean_filtered_p0.5_6\\"

# 2. Find all saved DESeq2 CSV files matching your exact naming structure
full_res_files <- list.files(
  path = folder_path, 
  pattern = "Full_DESeq2_Cluster_.*\\.csv$", 
  full.names = TRUE
)

message("Found ", length(full_res_files), " DESeq2 result files.")

# 3. Loop through each file and generate volcano plots with category counts
for (file_path in full_res_files) {
  
  # Extract cluster ID (e.g., "0", "1", "EC", etc.)
  file_name <- basename(file_path)
  ct <- gsub("se_integrated_atac_cleanFull_DESeq2_Cluster_|\\.csv", "", file_name)
  
  message("Generating volcano plot for cluster: ", ct)
  
  res_full <- read.csv(file_path)
  
  # Clean p-values (handle NAs safely)
  res_full$pvalue_clean <- ifelse(is.na(res_full$pvalue), 1, res_full$pvalue)
  
  # Categorize differential accessibility status
  res_full <- res_full %>%
    mutate(
      status_raw = case_when(
        pvalue_clean < 0.001 & log2FoldChange > 0.58 ~ "Gained Accessibility",
        pvalue_clean < 0.001 & log2FoldChange < -0.58 ~ "Lost Accessibility",
        TRUE ~ "Not Significant"
      )
    )
  
  # Compute counts for each category
  n_gained <- sum(res_full$status_raw == "Gained Accessibility")
  n_lost   <- sum(res_full$status_raw == "Lost Accessibility")
  n_ns     <- sum(res_full$status_raw == "Not Significant")
  
  # Build category labels including exact peak counts
  label_gained <- paste0("Gained Accessibility (n = ", n_gained, ")")
  label_lost   <- paste0("Lost Accessibility (n = ", n_lost, ")")
  label_ns     <- paste0("Not Significant (n = ", n_ns, ")")
  
  # Assign detailed labels
  res_full <- res_full %>%
    mutate(
      status = case_when(
        status_raw == "Gained Accessibility" ~ label_gained,
        status_raw == "Lost Accessibility"   ~ label_lost,
        TRUE                                 ~ label_ns
      )
    )
  
  # Set named palette using the exact dynamic labels
  color_map <- c("grey75", "#d95f02", "#2b5c8f")
  names(color_map) <- c(label_ns, label_gained, label_lost)
  
  # Build Volcano Plot
  p_volcano <- ggplot(res_full, aes(x = log2FoldChange, y = -log10(pvalue_clean))) +
    geom_point(aes(color = status), alpha = 0.5, size = 1) +
    scale_color_manual(values = color_map) +
    geom_hline(yintercept = -log10(0.001), linetype = "dashed", color = "black", alpha = 0.5) +
    geom_vline(xintercept = c(-0.58, 0.58), linetype = "dashed", color = "black", alpha = 0.5) +
    theme_classic() +
    labs(
      title = paste0("Volcano Plot - Cluster ", ct),
      subtitle = paste0("Adult CS vs Control pval<0,001) | Total Peaks: ", nrow(res_full)),
      x = "log2 Fold Change",
      y = "-log10(P-value)",
      color = "DA Status"
    ) +
    theme(
      legend.position = "right",
      plot.title = element_text(face = "bold")
    )
  
  # Save PNG to the same directory
  out_png <- paste0(folder_path, "QC_Volcano_Plot_Cluster_", ct, ".png")
  ggsave(out_png, plot = p_volcano, width = 6.5, height = 4.5)
  message("--> Saved: ", out_png)
}


# ==============================================================================
# #4 (Priming - LRT)
# ==============================================================================

# 1. Ensure folder_path ends with a slash or is clean
folder_path <- "\\\\research-smb\\RFHS\\Biochemistry_and_Medical_Genetics\\Labs\\Jones\\LabUsers\\Rehina\\data\\"

# 2. Define the full output path
res_out <- file.path(folder_path, "priming_lrt_results")

# 3. Create the directory if it doesn't exist (MUST do this before write.csv!)
if (!dir.exists(res_out)) {
  dir.create(res_out, recursive = TRUE, showWarnings = FALSE)
}

my_object <- se_integrated_atac_clean_filtered_p0.5_6
my_object$sample_id <- my_object$sample

DefaultAssay(my_object) <- "ATAC" 
Idents(my_object) <- "cell_type"
cell_types <- unique(Idents(my_object))
cell_types <- cell_types[!is.na(cell_types)]

txdb <- TxDb.Mmusculus.UCSC.mm10.knownGene

for (ct in cell_types) {
  
  ct_str <- as.character(ct)
  message("\n=======================================================")
  message(" Processing LRT Priming for Cluster: ", ct_str)
  message("=======================================================")
  
  cell_subset <- subset(my_object, idents = ct_str)
  
  if (ncol(cell_subset) < 20) {
    warning("Skipping cluster '", ct_str, "' due to insufficient cells (< 20).")
    next
  }
  
  # Step 1: Pseudobulk Aggregation
  pseudo_seurat <- tryCatch({
    AggregateExpression(
      cell_subset, 
      assays = "ATAC", 
      return.seurat = TRUE, 
      group.by = c("group", "sample_id")
    )
  }, error = function(e) {
    warning("Aggregation failed for cluster '", ct_str, "': ", e$message)
    return(NULL)
  })
  
  if (is.null(pseudo_seurat)) next
  
  counts_matrix <- GetAssayData(pseudo_seurat, assay = "ATAC", layer = "counts")
  
  # Step 2: Metadata Factor Levels
  coldata <- data.frame(
    sample_id = colnames(counts_matrix),
    group     = pseudo_seurat$group,
    row.names = colnames(counts_matrix)
  )
  
  coldata$early_life <- factor(ifelse(grepl("^CS", coldata$sample_id), "CS", "CTRL"), levels = c("CTRL", "CS"))
  coldata$late_life  <- factor(ifelse(grepl("-N_", coldata$sample_id), "N", "R"), levels = c("N", "R"))
  
  # Step 3: Minimal Group Filtering
  groups <- unique(coldata$group)
  keep <- Reduce(`|`, lapply(groups, function(g) {
    rowSums(counts_matrix[, coldata$group == g, drop = FALSE]) >= 5
  }))
  
  counts_filtered <- counts_matrix[keep, ]
  
  if (nrow(counts_filtered) < 50) {
    warning("Too few peaks passed QC for cluster '", ct_str, "'. Skipping.")
    next
  }
  
  # Step 4: Fit Model using Likelihood Ratio Test (LRT)
  dds_obj <- DESeqDataSetFromMatrix(
    countData = as.matrix(counts_filtered),
    colData   = coldata,
    design    = ~ early_life + late_life + early_life:late_life
  )
  
  dds_obj <- estimateSizeFactors(dds_obj, type = "poscounts")
  
  dds_lrt <- tryCatch({
    DESeq(
      dds_obj, 
      test = "LRT", 
      reduced = ~ early_life + late_life,  # Drops interaction term to test synergy
      fitType = "local"
    )
  }, error = function(e) {
    warning("DESeq2 LRT model fitting failed for cluster '", ct_str, "': ", e$message)
    return(NULL)
  })
  
  if (is.null(dds_lrt)) next
  
  # ---------------------------------------------------------------------------
  # Step 5: Extract LRT Results & Save Full Table
  # ---------------------------------------------------------------------------
  res <- results(dds_lrt)
  
  res_df <- as.data.frame(res)
  res_df$peak_id <- rownames(res_df)
  
  res_df$fold_change <- ifelse(
    res_df$log2FoldChange >= 0,
    2^(res_df$log2FoldChange),
    -1 * (2^abs(res_df$log2FoldChange))
  )
  
  # 1. Save full, unfiltered LRT results
  out_csv_full <- file.path(res_out, paste0("Priming_LRT_Full_Results_Cluster_", ct_str, ".csv"))
  write.csv(res_df, out_csv_full, row.names = FALSE)
  message("--> Saved full LRT table: ", out_csv_full)
  
  # ---------------------------------------------------------------------------
  # Step 6: Filter Candidate DA Peaks & Save Separate Candidate Table
  # ---------------------------------------------------------------------------
  candidate_peaks <- res_df %>% 
    filter(!is.na(pvalue) & pvalue < 0.001 & abs(log2FoldChange) > 0.58)
  
  message("--> Found ", nrow(candidate_peaks), " candidate LRT synergistic peaks (p < 0.001, |log2FC| > 0.58).")
  
  # Save raw candidate DA table (unannotated)
  out_csv_cand <- file.path(res_out, paste0("Synergy_LRT_DA_Peaks_Cluster_", ct_str, "_Candidate_Hits.csv"))
  
  if (nrow(candidate_peaks) > 0) {
    
    # -------------------------------------------------------------------------
    # Step 7: Annotate Candidate DA Peaks with ChIPseeker
    # -------------------------------------------------------------------------
    peaks_gr <- tryCatch({
      Signac::StringToGRanges(candidate_peaks$peak_id, sep = c("-", "-"))
    }, error = function(e) {
      Signac::StringToGRanges(candidate_peaks$peak_id, sep = c(":", "-"))
    })
    
    canonical_chroms <- paste0("chr", c(1:19, "X", "Y", "M"))
    is_canonical <- as.character(seqnames(peaks_gr)) %in% canonical_chroms
    
    peaks_gr_clean <- peaks_gr[is_canonical]
    candidate_peaks_clean <- candidate_peaks[is_canonical, ]
    
    if (length(peaks_gr_clean) > 0) {
      peak_annot <- annotatePeak(
        peaks_gr_clean, 
        tssRegion = c(-3000, 3000), 
        TxDb = txdb, 
        annoDb = "org.Mm.eg.db"
      )
      
      annot_df <- as.data.frame(peak_annot)
      sig_annotated <- cbind(candidate_peaks_clean, annot_df)
      sig_annotated$cluster <- ct_str
      sig_annotated <- sig_annotated[order(sig_annotated$pvalue), ]
      
      # Save annotated candidate DA table
      write.csv(sig_annotated, file = out_csv_cand, row.names = FALSE)
      message("--> Saved annotated DA candidate hits table: ", out_csv_cand)
    }
  } else {
    # Write empty structured candidate CSV if no peaks pass cutoffs
    write.csv(candidate_peaks, file = out_csv_cand, row.names = FALSE)
    message("--> No DA candidates passed threshold (p < 0.001). Empty candidate table saved.")
  }
}


# ==============================================================================
# QC & Genomic Inflation Analysis: LRT Synergistic Interaction
# ==============================================================================

calc_lambda <- function(pvals) {
  p_clean <- pvals[!is.na(pvals) & is.finite(pvals) & pvals < 1 & pvals > 0]
  if (length(p_clean) == 0) return(NA)
  chisq <- qchisq(1 - p_clean, 1)
  return(median(chisq) / qchisq(0.5, 1))
}

synergy_lrt_dir <- file.path(folder_path, "priming_lrt_results")
lambda_summary  <- data.frame(Cluster = character(), Lambda = numeric(), Candidate_Peaks = numeric())

for (ct in cell_types) {
  
  ct_str <- as.character(ct)
  
  # FIX: Match the exact filename written in Part 1!
  file_name <- file.path(synergy_lrt_dir, paste0("Priming_LRT_Full_Results_Cluster_", ct_str, ".csv"))
  
  if (!file.exists(file_name)) {
    warning("File not found: ", file_name)
    next
  }
  
  res_full <- read.csv(file_name)
  lam_val  <- calc_lambda(res_full$pvalue)
  
  res_full$is_candidate <- !is.na(res_full$pvalue) & res_full$pvalue < 0.001 & abs(res_full$log2FoldChange) > 0.58
  num_candidates <- sum(res_full$is_candidate, na.rm = TRUE)
  
  lambda_summary <- rbind(lambda_summary, data.frame(
    Cluster         = ct_str,
    Lambda          = round(lam_val, 3),
    Candidate_Peaks = num_candidates
  ))
  
  # 1. P-value Histogram
  p_hist <- ggplot(res_full, aes(x = pvalue)) +
    geom_histogram(bins = 50, fill = "#2b5c8f", color = "white") +
    theme_classic() +
    labs(
      title    = paste0("P-value Distribution (LRT) - Cluster ", ct_str),
      subtitle = paste0("Priming LRT (Full vs Reduced) | Lambda = ", round(lam_val, 2)),
      x        = "LRT P-value", 
      y        = "Count"
    )
  
  ggsave(file.path(synergy_lrt_dir, paste0("QC_Pval_Hist_Cluster_", ct_str, ".png")), plot = p_hist, width = 6, height = 4)
  
  # 2. MA Plot
  p_ma <- ggplot(res_full, aes(x = log10(baseMean + 1), y = log2FoldChange)) +
    geom_point(aes(color = is_candidate), alpha = 0.4, size = 1) +
    scale_color_manual(values = c("FALSE" = "grey60", "TRUE" = "#d95f02"), labels = c("NS", "LRT Synergistic Peak")) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
    theme_classic() +
    labs(
      title    = paste0("MA Plot (LRT) - Cluster ", ct_str),
      subtitle = "Priming (LRT)",
      x        = "log10(Mean Accessibility)",
      y        = "Interaction log2 Fold Change",
      color    = "Status"
    )
  
  ggsave(file.path(synergy_lrt_dir, paste0("QC_MA_Plot_Cluster_", ct_str, ".png")), plot = p_ma, width = 6, height = 4)
}

# Print & Save Lambda QC Summary Table
print(lambda_summary)


# ==============================================================================
# Volcano Plot Generator: LRT Priming
# ==============================================================================

synergy_lrt_dir <- file.path(folder_path, "priming_lrt_results")

# 1. Match the exact filename pattern saved in Step 1
full_res_files <- list.files(
  path = synergy_lrt_dir, 
  pattern = "Priming_LRT_Full_Results_Cluster_.*\\.csv$", 
  full.names = TRUE
)

if (length(full_res_files) == 0) {
  warning("No full result CSV files found in: ", synergy_lrt_dir)
}

for (file_path in full_res_files) {
  
  file_name <- basename(file_path)
  
  # Cleanly extract cluster string (e.g. "Synergy_LRT_Full_Results_Cluster_1.csv" -> "1")
  ct <- gsub("Priming_LRT_Full_Results_Cluster_|\\.csv", "", file_name)
  
  res_full <- read.csv(file_path)
  res_full$pvalue_clean <- ifelse(is.na(res_full$pvalue), 1, res_full$pvalue)
  
  res_full <- res_full %>%
    mutate(
      status_raw = case_when(
        pvalue_clean < 0.001 & log2FoldChange > 0.58 ~ "Priming Gained",
        pvalue_clean < 0.001 & log2FoldChange < -0.58 ~ "Priming Dampened",
        TRUE ~ "Not Significant"
      )
    )
  
  n_gained <- sum(res_full$status_raw == "Priming Gained", na.rm = TRUE)
  n_lost   <- sum(res_full$status_raw == "Priming Dampened", na.rm = TRUE)
  n_ns     <- sum(res_full$status_raw == "Not Significant", na.rm = TRUE)
  
  label_gained <- paste0("Priming Gained (n = ", n_gained, ")")
  label_lost   <- paste0("Priming Dampened (n = ", n_lost, ")")
  label_ns     <- paste0("Not Significant (n = ", n_ns, ")")
  
  res_full <- res_full %>%
    mutate(
      status = case_when(
        status_raw == "Priming Gained"   ~ label_gained,
        status_raw == "Priming Dampened" ~ label_lost,
        TRUE                                 ~ label_ns
      )
    )
  
  color_map <- c("#d95f02", "#2b5c8f", "grey75")
  names(color_map) <- c(label_gained, label_lost, label_ns)
  
  p_volcano <- ggplot(res_full, aes(x = log2FoldChange, y = -log10(pvalue_clean))) +
    geom_point(aes(color = status), alpha = 0.5, size = 1) +
    scale_color_manual(values = color_map) +
    geom_hline(yintercept = -log10(0.001), linetype = "dashed", color = "black", alpha = 0.5) +
    geom_vline(xintercept = c(-0.58, 0.58), linetype = "dashed", color = "black", alpha = 0.5) +
    theme_classic() +
    labs(
      title = paste0("Volcano Plot (LRT) - Cluster ", ct),
      subtitle = paste0("LRT Priming: Full vs Reduced Model | Total Peaks: ", nrow(res_full)),
      x = "Interaction log2 Fold Change",
      y = "-log10(LRT P-value)",
      color = "DA Status"
    ) +
    theme(
      legend.position = "right",
      plot.title = element_text(face = "bold")
    )
  
  out_png <- file.path(synergy_lrt_dir, paste0("QC_Volcano_Plot_LRT_Cluster_", ct, ".png"))
  ggsave(out_png, plot = p_volcano, width = 6.8, height = 4.5)
  message("--> Saved: ", out_png)
}


# ==============================================================================
# #5 (Genomic Track Export & Peak Overlap)
# ==============================================================================

# ==============================================================================
# Export BigWigs per Cell Type (CTRL_N, CTRL_R, CS_N, CS_R) 
# ==============================================================================

# 1. Extract peak genomic ranges
peak_ranges <- granges(se_integrated_atac_clean_filtered_p0.5_6)

# 2. Assign explicit chromosome lengths
levels_in_use <- seqlevels(peak_ranges)
max_len <- sapply(levels_in_use, function(chr) {
  max(end(peak_ranges[seqnames(peak_ranges) == chr])) + 100000
})
seqlengths(peak_ranges) <- max_len

# 3. Extract count matrix once
counts <- GetAssayData(se_integrated_atac_clean_filtered_p0.5_6, layer = "counts") 

# 4. Create output directory
output_dir <- "./igv_tracks_4groups_by_celltype"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# 5. Extract metadata vector directly for FAST cell filtering
meta_df <- se_integrated_atac_clean_filtered_p0.5_6@meta.data
all_cell_types <- unique(meta_df$cell_type)
all_cell_types <- all_cell_types[!is.na(all_cell_types)]

target_groups <- c("CTRL_N", "CTRL_R", "CS_N", "CS_R")

# 6. Fast Export Loop
for (ct in all_cell_types) {
  
  clean_ct <- gsub("[ /\\\\]", "_", as.character(ct))
  message("\nProcessing cell type: ", ct)
  
  for (grp in target_groups) {
    
    # Fast cell indexing directly from metadata dataframe
    grp_cells <- rownames(meta_df[meta_df$cell_type == ct & meta_df$group == grp & !is.na(meta_df$cell_type), ])
    
    if (length(grp_cells) > 0) {
      
      # Mean accessibility across cells in this group
      grp_scores <- Matrix::rowMeans(counts[, grp_cells, drop = FALSE])
      
      gr_temp <- peak_ranges
      mcols(gr_temp)$score <- as.numeric(grp_scores)
      gr_temp <- gr_temp[gr_temp$score > 0] # Filter zero-signal peaks
      
      out_filename <- file.path(output_dir, paste0(clean_ct, "_", grp, ".bw"))
      export.bw(gr_temp, con = out_filename)
      message("  --> Saved: ", out_filename)
      
    } else {
      warning("  --> Skipping: 0 cells found for ", grp, " in ", ct)
    }
  }
}

message("\nDone! Output directory: ", normalizePath(output_dir))


#================================================================================
# PLOTS OF OVERLAP PEAKS ACROSS CLUSTERS
#================================================================================

# ==============================================================================
# 1. SETUP OUTPUT DIRECTORY & LOAD SEURAT OBJECT
# ==============================================================================

output_overlap_dir <- "//research-smb/RFHS/Biochemistry_and_Medical_Genetics/Labs/Jones/LabUsers/Rehina/data/with_atac/processed/13 dims + cleaned/All_Conditions_Peak_Overlap"
dir.create(output_overlap_dir, showWarnings = FALSE, recursive = TRUE)

my_object <- readRDS("R:/Biochemistry_and_Medical_Genetics/Labs/Jones/LabUsers/Rehina/data/with_atac/processed/13 dims + cleaned/29.07_se_integrated_atac_clean_filtered_p0.5_6.rds")
DefaultAssay(my_object) <- "ATAC"
Idents(my_object) <- "cell_type"

cluster_map <- c(
  "0" = "EC", "1" = "AT2", "2" = "Col13+FB", "3" = "AT1", 
  "4" = "club", "5" = "cill", "6" = "cEC", "7" = "AM", 
  "8" = "Peri", "9" = "Mes"
)

# ==============================================================================
# 2. EXTRACT ACCESSIBLE PEAKS PER CELL TYPE ACROSS ALL CONDITIONS
# ==============================================================================

atac_counts <- GetAssayData(my_object, assay = "ATAC", layer = "counts")

peak_gr_list <- list()
all_cell_types <- unique(Idents(my_object))
all_cell_types <- all_cell_types[!is.na(all_cell_types)]

for (ct in all_cell_types) {
  ct_str <- as.character(ct)
  clust_label <- ifelse(ct_str %in% names(cluster_map), 
                        paste0("Cluster_", ct_str, "_", cluster_map[ct_str]), 
                        paste0("Cluster_", ct_str))
  
  cells_in_ct <- WhichCells(my_object, idents = ct)
  if (length(cells_in_ct) < 20) next
  
  # Accessible peaks: >= 5 total fragments detected across all 4 groups
  peak_sums <- Matrix::rowSums(atac_counts[, cells_in_ct, drop = FALSE])
  accessible_peaks <- names(peak_sums[peak_sums >= 5])
  
  gr <- tryCatch({
    Signac::StringToGRanges(accessible_peaks, sep = c("-", "-"))
  }, error = function(e) {
    Signac::StringToGRanges(accessible_peaks, sep = c(":", "-"))
  })
  
  peak_gr_list[[clust_label]] <- gr
}

# Order clusters numerically
cell_names <- names(peak_gr_list)
cluster_order <- order(as.numeric(gsub("Cluster_([0-9]+).*", "\\1", cell_names)))
cell_names <- cell_names[cluster_order]
peak_gr_list <- peak_gr_list[cell_names]

n_clusters <- length(cell_names)

# ==============================================================================
# 3. COMPUTE ASYMMETRIC MATRICES
# ==============================================================================

count_matrix       <- matrix(0, nrow = n_clusters, ncol = n_clusters, dimnames = list(cell_names, cell_names))
asymmetric_pct_mat <- matrix(0, nrow = n_clusters, ncol = n_clusters, dimnames = list(cell_names, cell_names))

for (i in 1:n_clusters) {
  for (j in 1:n_clusters) {
    gr_i <- peak_gr_list[[cell_names[i]]]
    gr_j <- peak_gr_list[[cell_names[j]]]
    
    len_i <- length(gr_i)
    len_j <- length(gr_j)
    
    if (i == j) {
      count_matrix[i, j]       <- len_i
      asymmetric_pct_mat[i, j] <- 100.0
    } else {
      overlaps <- findOverlaps(gr_i, gr_j)
      n_overlap <- length(unique(queryHits(overlaps)))
      
      count_matrix[i, j] <- n_overlap
      
      min_size <- min(len_i, len_j)
      max_size <- max(len_i, len_j)
      
      # Upper triangle (i < j): % based on LOWER/MIN count
      # Lower triangle (i > j): % based on HIGHER/MAX count
      if (i < j) {
        asymmetric_pct_mat[i, j] <- if (min_size > 0) round((n_overlap / min_size) * 100, 2) else 0
      } else {
        asymmetric_pct_mat[i, j] <- if (max_size > 0) round((n_overlap / max_size) * 100, 2) else 0
      }
    }
  }
}

# ==============================================================================
# 4. EXPORT CSVs AND HEATMAPS
# ==============================================================================

write.csv(count_matrix,       file.path(output_overlap_dir, "Peak_Overlap_Count_Matrix.csv"))
write.csv(asymmetric_pct_mat, file.path(output_overlap_dir, "Peak_Overlap_Asymmetric_Percentage_Matrix.csv"))

# 1. Count Heatmap
png(file.path(output_overlap_dir, "Peak_Overlap_Count_Heatmap.png"), width = 8, height = 7, units = "in", res = 300)
pheatmap(
  count_matrix, 
  display_numbers = TRUE, 
  number_format = "%.0f", 
  fontsize_number = 8, 
  cluster_rows = FALSE, cluster_cols = FALSE, 
  color = colorRampPalette(c("white", "#2b5c8f"))(100), 
  main = "All Accessible Peaks Overlap Count (All Conditions)"
)
dev.off()

# 2. Asymmetric Percentage Heatmap
png(file.path(output_overlap_dir, "Peak_Overlap_Asymmetric_Percentage_Heatmap.png"), width = 8.5, height = 7.5, units = "in", res = 300)
pheatmap(
  asymmetric_pct_mat, 
  display_numbers = TRUE, 
  number_format = "%.1f%%", 
  fontsize_number = 8, 
  cluster_rows = FALSE, cluster_cols = FALSE, 
  color = colorRampPalette(c("white", "#d95f02"))(100), 
  main = "Peak Overlap %\nUpper = Overlap / Min | Lower = Overlap / Max"
)
dev.off()

message("Done! Files saved in: ", normalizePath(output_overlap_dir))