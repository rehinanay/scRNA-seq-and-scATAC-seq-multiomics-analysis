
# ==============================================================================
#PURPOSE -- clustering + DE analysis (sn/scRNA-seq data)
# ==============================================================================
library(Seurat)
library(DESeq2)
library(AnnotationDbi)
library(org.Mm.eg.db) # Mouse database
library(leidenbase)
library(ggplot2)
library(dplyr)
library(ggrepel)
set.seed(42)


seurat_obj <- readRDS("R:/Biochemistry_and_Medical_Genetics/Labs/Jones/LabUsers/Rehina/try_new_data/se_integrated.rds")       #initial seurat object

#==================================================
#1  initial clustering, cell type identification
#==================================================
ElbowPlot(seurat_obj) # determine dimensionality of the data (n of PC)

##dims/res
merged_seurat_filtered_11 <- FindNeighbors(seurat_obj, graph.name = "cluster", dims = 1:11)   # specify n of PC based on rna data

merged_seurat_filtered_11 <- FindClusters(merged_seurat_filtered_11, graph.name = "cluster", 
                                       resolution = 0.6)            # specify with rule of thumb
Idents(merged_seurat_filtered_11) <-  "cluster_res.0.6"
merged_seurat_filtered_11 <- RunUMAP(merged_seurat_filtered_11, dims = 1:11)                    # specify n of PC based on rna data
saveRDS(object = `merged_seurat_filtered_11`, file = "11dims_0.6res_all_clusters_29.06.26.rds")
DimPlot(merged_seurat_filtered_11, reduction = "umap", group.by = "cluster_res.0.6", label = TRUE) + ggtitle("dims 11/ res.0.6")


# markers identification(conservative across all groups)
# findConserved markers, specify where is from your data(if you made several res/dims)

Idents(merged_seurat_filtered_11) <-  "cluster_res.0.6"
all_cells <- JoinLayers(merged_seurat_filtered_11, cells = c("group"))
# actual function, need to be run 1 by 1
markers_cluster_2 <- Seurat::FindConservedMarkers(all_cells,
                                                  ident.1 = "2",
                                                  grouping.var = 'group')
View(markers_cluster_2)


#table with top 10, optional
top10_genes_1 <- head(markers_cluster0[order(markers_cluster0$minimump_p_val), ], 10)


# if some cluster looks underclustered you can try subclustering or reclustering (OPTIONAL!!!!!!!!)

#subclustering
cluster_to_subcluster <- "12"
subcluster_results <- FindSubCluster(merged_seurat_filtered_22, cluster = "12", subcluster.name = "sub.cluster", graph.name = "cluster", resolution = 0.3)   #you can change resolution
merged_seurat_filtered_22[["sub.cluster"]] <- subcluster_results$sub.cluster

DimPlot(merged_seurat_filtered_22, reduction = "umap", group.by = "sub.cluster", label = TRUE)


# whole reclustering of specific cluster
unc_cells <- subset(final_seurat_obj_07.07, idents = "0")

# Re-run the standard Seurat pipeline specifically on this subset.
unc_cells <- FindVariableFeatures(unc_cells, selection.method = "vst", nfeatures = 2000)
unc_cells <- ScaleData(unc_cells)
unc_cells <- RunPCA(unc_cells, features = VariableFeatures(object = unc_cells))
unc_cells <- FindNeighbors(unc_cells, reduction = "pca", dims = 1:11)      # specify n of PC based on rna data
unc_cells <- FindClusters(unc_cells, resolution = 0.1)   # Saves to metadata as 'seurat_clusters'

#Run UMAP specifically for this subset
unc_cells <- RunUMAP(unc_cells, reduction = "pca", dims = 1:11, reduction.name = "sub_umap")

# plot 
DimPlot(unc_cells, 
        reduction = "sub_umap", 
        group.by = "seurat_clusters", 
        label = TRUE, 
        label.size = 5) + 
  ggtitle("Sub-clustering of Cluster 0")

ElbowPlot(unc_cells)





#removing mt and not expressed genes and reclustering (optional!!!)


# Get counts matrix (using Seurat v5 layer syntax)
counts_matrix <- GetAssayData(seurat_clean_jo, assay = "RNA", layer = "counts")

# 3. Identify completely unexpressed genes (sum of counts across all cells is 0)
expressed_genes <- rowSums(counts_matrix > 0) > 0

# 4. Identify mitochondrial genes (adjust regex to "^MT-" if working with human data)
is_mito_gene <- grep("^mt-", rownames(seurat_clean_jo), ignore.case = TRUE)
mito_gene_names <- rownames(seurat_clean_jo)[is_mito_gene]

# 5. Filter your gene list: keep expressed genes, exclude mitochondrial genes
genes_to_keep <- rownames(seurat_clean_jo)[expressed_genes]
genes_to_keep <- setdiff(genes_to_keep, mito_gene_names)

# 6. Subset the Seurat Object row-wise
seurat_clean_mt_jo<-seurat_clean_jo[genes_to_keep, ]

# VISUALIZATION

# 7. Normalize
seurat_clean_mt_jo <- NormalizeData(seurat_clean_mt_jo)

# 8. Identify highly variable genes
seurat_clean_mt_jo<- FindVariableFeatures(seurat_clean_mt_jo, selection.method = "vst", nfeatures = 2000)

# 9. Scale the data 
# (Note: Since mt- genes are removed, you can no longer regress out vars.to.regress = "percent.mt")
seurat_clean_mt_jo <- ScaleData(seurat_clean_mt_jo)

# 10. Run PCA, Neighbors, Clusters, and UMAP
seurat_clean_mt_jo <- RunPCA(seurat_clean_mt_jo, features = VariableFeatures(object = seurat_clean_mt_jo))
seurat_clean_mt_jo <- FindNeighbors(seurat_clean_mt_jo, graph.name = "cluster", dims = 1:11)       
seurat_clean_mt_jo <- FindClusters(seurat_clean_mt_jo, graph.name = "cluster", resolution = 0.3)

Idents(seurat_clean_mt_jo) <- "cluster_res.0.4"
seurat_clean_mt_jo <- RunUMAP(seurat_clean_mt_jo, dims = 1:11)

# Plot
DimPlot(seurat_clean_mt_jo, reduction = "umap", group.by = "cluster_res.0.4", label = TRUE) + 
  ggtitle("dims 11/ res.0.4 -- mt and 0 exp genes filtered out")





#2

#=====================================================================================================================================
#if you have suspicious cluster, that no matter what you`re doing has mixed markers, try to delete it and then to recluster everything (OPTIONAL!!!!!!!!)
#=============================================================================================================================================



#removing of cluster and reclustering


# 1. Set your active identity to the clusters you want to filter
Idents(merged_seurat_filtered_11) <- "cluster_res.0.6"

# 2. Subset to EXCLUDE
seurat_clean <- subset(merged_seurat_filtered_11, idents = "0", invert = TRUE)

# 3. Re-calculate Variable Features 
# (Crucial because the top genes will shift completely without that huge cluster)
seurat_clean <- FindVariableFeatures(seurat_clean, selection.method = "vst", nfeatures = 2000)

# 4. Re-scale the data 
# (If you regressed out variables like percent.mt originally, include them here too)
seurat_clean <- ScaleData(seurat_clean)

# 5. Re-run PCA on the new clean dataset
seurat_clean <- RunPCA(seurat_clean, npcs = 30, verbose = FALSE)



# 6. Re-run Neighbors and Clustering on the new clean PCA space
seurat_clean <- FindNeighbors(seurat_clean, graph.name = "clean_clusters", dims = 1:11)
seurat_clean <- FindClusters(seurat_clean, graph.name = "clean_clusters", resolution = 0.3)

# 7. Re-run UMAP so the embedding updates to the new cell relationships
seurat_clean <- RunUMAP(seurat_clean, dims = 1:11)

# 8. Save your new clean object
saveRDS(object = seurat_clean, file = "cleaned_cells_10dims_0.3res.rds")

# 9. Plot the fresh results
DimPlot(seurat_clean, reduction = "umap", group.by = "clean_clusters_res.0.3", label = TRUE) + 
  ggtitle("only Unknown Cluster Removed 10dims_0.3res")













#3

#=======================
#DE + annotation
#========================

# =========================================================================
#  preprocessing
# =========================================================================

# Load Seurat object if not already loaded
if (!exists("seurat_obj")) {
  message("Loading Seurat object from file...")
  seurat_obj <- readRDS("R:/Biochemistry_and_Medical_Genetics/Labs/Jones/LabUsers/Rehina/data/no_atac/processed/final files/09.07_cleaned_cells_11dims_0.4res.rds")  #file need to be processed (e.g.free of unclear cells...)
}

my_object <- seurat_obj       
target_resolution <- "clean_clusters_res.0.4"  

# --- Cleaning Object ---

my_object_jo <- JoinLayers(my_object, cells = c("group"))

# 1. Identify all mitochondrial genes (using the mouse prefix "^mt-")
mt_genes <- grep(pattern = "^mt-", x = rownames(my_object_jo), value = TRUE)
message("Found ", length(mt_genes), " mitochondrial genes to remove.")

# 2. Identify genes with zero expression across all cells
raw_counts <- GetAssayData(my_object_jo, assay = "RNA", layer = "counts")
total_counts_per_gene <- rowSums(raw_counts)
zero_expressed_genes <- names(total_counts_per_gene[total_counts_per_gene == 0])
message("Found ", length(zero_expressed_genes), " zero-expressed genes to remove.")

# 3. Determine which genes to KEEP
genes_to_keep <- rownames(my_object_jo)[
  !(rownames(my_object_jo) %in% mt_genes) & 
    !(rownames(my_object_jo) %in% zero_expressed_genes)
]

# 4. Subset the Seurat object to keep only these genes
my_object_cleaned <- my_object_jo[genes_to_keep, ]

# Print dimensions to verify
message("\nOriginal object: ", nrow(my_object_jo), " genes and ", ncol(my_object_jo), " cells.")
message("Cleaned object:  ", nrow(my_object_cleaned), " genes and ", ncol(my_object_cleaned), " cells.")

my_object <- my_object_cleaned

# Map cluster numbers to cell types
cluster_to_cell_type <- c(
  "0" = "EC",
  "1" = "AT2",
  "2" = "Col13+FB",
  "3" = "AT1", 
  "4" = "Club",
  "5" = "Cil",
  "6" = "cEC",
  "7" = "AM",
  "8" = "Peri",
  "9" = "Mes" 
)

# Set the active identity to your preferred resolution
Idents(my_object) <- target_resolution

# Extract unique clusters from the metadata column safely
all_clusters <- levels(factor(my_object@meta.data[[target_resolution]]))

# =========================================================================
# 2. Loop
# =========================================================================

for (clust in all_clusters) {
  message("\n=========================================")
  message("Processing Cluster: ", clust)
  message("=========================================")
  
  # Determine cell type label from mapping
  cell_type_label <- ifelse(clust %in% names(cluster_to_cell_type), 
                            cluster_to_cell_type[clust], 
                            "Unknown")
  
  # Subset Seurat object for the current cluster
  cluster_subset <- subset(my_object, idents = clust)
  
  # Check cell count safety margin
  if (ncol(cluster_subset) < 10) {
    warning("Skipping cluster ", clust, " due to insufficient cells.")
    next
  }
  
  # 3. Create the pseudobulk object for this cluster
  pseudo_seurat <- tryCatch({
    AggregateExpression(
      cluster_subset, 
      assays = "RNA", 
      return.seurat = TRUE, 
      group.by = c("group", "sample")
    )
  }, error = function(e) {
    warning("Aggregation failed for cluster ", clust, ": ", e$message)
    return(NULL)
  })
  
  if (is.null(pseudo_seurat)) next
  
  # Extract counts matrix
  counts_matrix <- GetAssayData(pseudo_seurat, assay = "RNA", layer = "counts")
  
  # 4. Prepare colData (Metadata for DESeq2)
  coldata <- data.frame(
    sample_id = colnames(counts_matrix),
    group     = pseudo_seurat$group,
    row.names = colnames(counts_matrix)
  )
  
  # Split by conditions based on sample names
  coldata$early_life <- ifelse(grepl("^CS", coldata$sample_id), "CS", "CTRL")
  coldata$late_life  <- ifelse(grepl("-N_", coldata$sample_id), "N", "R")
  
  # Set factor levels (reference level first)
  coldata$early_life <- factor(coldata$early_life, levels = c("CTRL", "CS"))
  coldata$late_life  <- factor(coldata$late_life,  levels = c("N", "R"))
  
  # Ensure sample alignment
  if (!all(colnames(counts_matrix) == rownames(coldata))) {
    warning("Metadata alignment failed for cluster ", clust, ". Skipping.")
    next
  }
  
  # 5. Group-Specific Quality Control: Filter Low-Count Genes
  groups <- unique(coldata$group)
  keep_list <- lapply(groups, function(g) {
    samples_in_group <- coldata$sample_id[coldata$group == g]
    group_size <- length(samples_in_group)
    rowSums(counts_matrix[, samples_in_group, drop = FALSE] >= 10) >= group_size
  })
  
  keep <- Reduce(`|`, keep_list)
  counts_matrix <- counts_matrix[keep, ]
  
  # Ensure we still have enough genes left to analyze
  if (nrow(counts_matrix) < 100) {
    warning("Too few genes passed QC for cluster ", clust, ". Skipping.")
    next
  }
  
  # 6. Run DESeq2
  dds <- tryCatch({
    dds_obj <- DESeqDataSetFromMatrix(
      countData = as.matrix(counts_matrix),
      colData   = coldata,
      design    = ~ early_life + late_life + early_life:late_life
    )
    DESeq(dds_obj)
  }, error = function(e) {
    warning("DESeq2 model fitting failed for cluster ", clust, ": ", e$message)
    return(NULL)
  })
  
  if (is.null(dds)) next
  
  res_names <- resultsNames(dds)
  
  # Define contrasts of interest
  contrasts <- list(
    "late_life"  = res_names[3], 
    "early_late" = res_names[4]
  )
  
  # =========================================================================
  #  Extract, Annotate, and Save Results
  # =========================================================================
  for (contrast_name in names(contrasts)) {
    res <- results(dds, name = contrasts[[contrast_name]])
    
    res_df <- as.data.frame(res)
    res_df$gene_id <- rownames(res_df)
    
    # Calculate standard (unlogged) fold change
    res_df$fold_change <- ifelse(
      res_df$log2FoldChange >= 0,
      2^(res_df$log2FoldChange),
      -1 * (2^abs(res_df$log2FoldChange))
    )
    
    # Filter for significant DEGs (padj < 0.05)
    sig_df <- res_df[which(res_df$padj < 0.05), ]
    
    if (nrow(sig_df) > 0) {
      
      # Determine ID format dynamically (Ensembl vs Gene Symbol) to map correctly
      key_type <- ifelse(grepl("^ENSMUS", sig_df$gene_id[1]), "ENSEMBL", "SYMBOL")
      
      # Map mouse annotations safely
      tryCatch({
        sig_df$gene_name   <- mapIds(org.Mm.eg.db, keys = sig_df$gene_id, column = "SYMBOL", keytype = key_type, multiVals = "first")
        sig_df$chromosome  <- mapIds(org.Mm.eg.db, keys = sig_df$gene_id, column = "CHR", keytype = key_type, multiVals = "first")
        sig_df$description <- mapIds(org.Mm.eg.db, keys = sig_df$gene_id, column = "GENENAME", keytype = key_type, multiVals = "first")
      }, error = function(e) {
        warning("Annotation mapping failed for cluster ", clust, " (", contrast_name, "): ", e$message)
        sig_df$gene_name   <- NA
        sig_df$chromosome  <- NA
        sig_df$description <- NA
      })
      
      # Add requested metadata columns
      sig_df$cell_type      <- cell_type_label
      sig_df$cluster_number <- clust
      sig_df$comment        <- paste("Significant DEGs for cluster", clust, "-", contrast_name)
      
      # Reorder columns defensively (including log2FoldChange and new fold_change column)
      preferred_order <- c(
        "gene_id", "gene_name", "chromosome", "description", 
        "log2FoldChange", "fold_change", "pvalue", "padj", 
        "cell_type", "cluster_number", "comment"
      )
      
      cols_to_move <- intersect(preferred_order, names(sig_df))
      remaining_cols <- setdiff(names(sig_df), cols_to_move)
      
      sig_df <- sig_df[, c(cols_to_move, remaining_cols), drop = FALSE]
      
      # Sort by significance (most significant first)
      sig_df <- sig_df[order(sig_df$padj), ]
      
      # Save CSV table
      file_name <- paste0("DEG_Table_Cluster_", clust, "_", contrast_name, ".csv")
      write.csv(sig_df, file = file_name, row.names = FALSE)
      message("--> Successfully saved: ", file_name)
      
    } else {
      message("No significant DEGs found for cluster ", clust, " (", contrast_name, ")")
    }
  }
}





# loop for volcano plots across all clusters

# =========================================================================
# 1. Input Data, Cleaning, & Metadata Configuration
# =========================================================================

if (!exists("seurat_obj")) {
  message("Loading Seurat object...")
  seurat_obj <- readRDS("R:/Biochemistry_and_Medical_Genetics/Labs/Jones/LabUsers/Rehina/data/no_atac/processed/final files/09.07_cleaned_cells_11dims_0.4res.rds")           #file need to be processed (e.g.free of unclear cells...)    
}

my_object <- seurat_obj       
target_resolution <- "clean_clusters_res.0.4"  

# --- Cleaning Object ---
my_object_jo <- JoinLayers(my_object, cells = c("group"))

mt_genes <- grep(pattern = "^mt-", x = rownames(my_object_jo), value = TRUE)
message("Found ", length(mt_genes), " mitochondrial genes to remove.")

raw_counts <- GetAssayData(my_object_jo, assay = "RNA", layer = "counts")
total_counts_per_gene <- rowSums(raw_counts)
zero_expressed_genes <- names(total_counts_per_gene[total_counts_per_gene == 0])
message("Found ", length(zero_expressed_genes), " zero-expressed genes to remove.")

genes_to_keep <- rownames(my_object_jo)[
  !(rownames(my_object_jo) %in% mt_genes) & 
    !(rownames(my_object_jo) %in% zero_expressed_genes)
]

my_object_cleaned <- my_object_jo[genes_to_keep, ]
message("\nOriginal object: ", nrow(my_object_jo), " genes and ", ncol(my_object_jo), " cells.")
message("Cleaned object:  ", nrow(my_object_cleaned), " genes and ", ncol(my_object_cleaned), " cells.")

# Overwrite for downstream pipeline
my_object <- my_object_cleaned

cluster_to_cell_type <- c(
  "0" = "EC",
  "1" = "AT2",
  "2" = "Col13+FB",
  "3" = "AT1", 
  "4" = "Club",
  "5" = "Cil",
  "6" = "cEC",
  "7" = "AM",
  "8" = "Peri",
  "9" = "Mes" 
)

Idents(my_object) <- target_resolution
all_clusters <- levels(factor(my_object@meta.data[[target_resolution]]))

# =========================================================================
# 2. Plotting Loop with Dynamic Gene Labeling
# =========================================================================

for (clust in all_clusters) {
  message("\n=========================================")
  message("Generating Volcano Plots for Cluster: ", clust)
  message("=========================================")
  
  cell_type_label <- ifelse(clust %in% names(cluster_to_cell_type), 
                            cluster_to_cell_type[clust], 
                            "Unknown")
  
  cluster_subset <- subset(my_object, idents = clust)
  
  if (ncol(cluster_subset) < 10) {
    warning("Skipping cluster ", clust, " (insufficient cells).")
    next
  }
  
  pseudo_seurat <- tryCatch({
    AggregateExpression(
      cluster_subset, 
      assays = "RNA", 
      return.seurat = TRUE, 
      group.by = c("group", "sample")
    )
  }, error = function(e) {
    return(NULL)
  })
  
  if (is.null(pseudo_seurat)) next
  
  counts_matrix <- GetAssayData(pseudo_seurat, assay = "RNA", layer = "counts")
  
  # Prepare colData
  coldata <- data.frame(
    sample_id = colnames(counts_matrix),
    group     = pseudo_seurat$group,
    row.names = colnames(counts_matrix)
  )
  
  coldata$early_life <- ifelse(grepl("^CS", coldata$sample_id), "CS", "CTRL")
  coldata$late_life  <- ifelse(grepl("-N_", coldata$sample_id), "N", "R")
  
  coldata$early_life <- factor(coldata$early_life, levels = c("CTRL", "CS"))
  coldata$late_life  <- factor(coldata$late_life,  levels = c("N", "R"))
  
  # Group QC Filter
  groups <- unique(coldata$group)
  keep_list <- lapply(groups, function(g) {
    samples_in_group <- coldata$sample_id[coldata$group == g]
    group_size <- length(samples_in_group)
    rowSums(counts_matrix[, samples_in_group, drop = FALSE] >= 10) >= group_size
  })
  
  keep <- Reduce(`|`, keep_list)
  counts_matrix <- counts_matrix[keep, ]
  
  if (nrow(counts_matrix) < 1000) { # change based on your data, in general it`s supposed to be at least 1000, but you can adjust if necessary
    warning("Too few genes passed QC for cluster ", clust, ". Skipping plots.")
    next
  }
  
  # Run DESeq2
  dds <- tryCatch({
    dds_obj <- DESeqDataSetFromMatrix(
      countData = as.matrix(counts_matrix),
      colData   = coldata,
      design    = ~ early_life + late_life + early_life:late_life
    )
    DESeq(dds_obj)
  }, error = function(e) {
    return(NULL)
  })
  
  if (is.null(dds)) next
  
  res_names <- resultsNames(dds)
  contrasts <- list(
    "late_life"  = res_names[3], 
    "early_late" = res_names[4]
  )
  
  for (contrast_name in names(contrasts)) {
    res <- results(dds, name = contrasts[[contrast_name]])
    res_df <- as.data.frame(res)
    res_df$gene_id <- rownames(res_df)
    
    res_df <- res_df[!is.na(res_df$padj), ]
    if (nrow(res_df) == 0) next
    
    # Map Ensembl/IDs to Gene Symbols for clean plot labeling
    key_type <- ifelse(grepl("^ENSMUS", res_df$gene_id[1]), "ENSEMBL", "SYMBOL")
    tryCatch({
      res_df$gene_name <- mapIds(org.Mm.eg.db, keys = res_df$gene_id, column = "SYMBOL", keytype = key_type, multiVals = "first")
    }, error = function(e) {
      res_df$gene_name <- res_df$gene_id
    })
    
    # Fallback to gene_id if mapping returns NA
    res_df$gene_name <- ifelse(is.na(res_df$gene_name), res_df$gene_id, res_df$gene_name)
    
    # Thresholds
    p_thresh <- 0.05
    lfc_thresh <- 0.5
    
    # Classify Significance
    res_df$significance <- "Not Significant"
    res_df$significance[res_df$padj < p_thresh & res_df$log2FoldChange > lfc_thresh]  <- "Upregulated"
    res_df$significance[res_df$padj < p_thresh & res_df$log2FoldChange < -lfc_thresh] <- "Downregulated"
    res_df$significance <- factor(res_df$significance, levels = c("Not Significant", "Upregulated", "Downregulated"))
    
    # Calculate counts
    n_up <- sum(res_df$significance == "Upregulated")
    n_down <- sum(res_df$significance == "Downregulated")
    n_ns <- sum(res_df$significance == "Not Significant")
    
    # Create subset of TOP 15 most significant genes to label
    sig_genes_only <- res_df[res_df$significance != "Not Significant", ]
    sig_genes_sorted <- sig_genes_only[order(sig_genes_only$padj), ]
    top_genes_to_label <- head(sig_genes_sorted, 15)
    
    plot_title <- paste0("Volcano Plot: Cluster ", clust, " (", cell_type_label, ") - ", contrast_name)
    plot_subtitle <- paste0("Upregulated: ", n_up, " | Downregulated: ", n_down, " (p-adj < ", p_thresh, ", |LFC| > ", lfc_thresh, ")")
    
    # Build Volcano Plot
    volcano_plot <- ggplot(res_df, aes(x = log2FoldChange, y = -log2(padj), color = significance)) +
      geom_point(alpha = 0.6, size = 1.5) +
      scale_color_manual(
        values = c("Not Significant" = "grey", "Upregulated" = "red", "Downregulated" = "blue"),
        labels = c(
          "Not Significant" = paste0("Not Significant (", n_ns, ")"),
          "Upregulated"     = paste0("Upregulated (", n_up, ")"),
          "Downregulated"   = paste0("Downregulated (", n_down, ")")
        )
      ) +
      # Add the Repel Labels for the top 15 genes
      geom_text_repel(
        data = top_genes_to_label,
        aes(label = gene_name),
        size = 3,
        color = "black",
        fontface = "bold.italic",
        max.overlaps = 15,            # Controls max text overlaps
        box.padding = 0.35,           # Space around label box
        point.padding = 0.5           # Distance from data point
      ) +
      geom_vline(xintercept = c(-lfc_thresh, lfc_thresh), linetype = "dashed", color = "black", alpha = 0.5) +
      geom_hline(yintercept = -log2(p_thresh), linetype = "dashed", color = "black", alpha = 0.5) +
      theme_minimal() +
      labs(
        title = plot_title,
        subtitle = plot_subtitle,
        x = "log2(Fold Change)",
        y = "-log2(Adjusted P-value)",
        color = "Expression Status"
      ) +
      theme(
        plot.title = element_text(hjust = 0.5, face = "bold", size = 12),
        plot.subtitle = element_text(hjust = 0.5, face = "italic", size = 10, color = "grey30"),
        legend.position = "right"
      )
    
    # Save Volcano Plot PNG
    plot_file <- paste0("Volcano_Plot_Cluster_", clust, "_", contrast_name, ".png")
    ggsave(plot_file, plot = volcano_plot, width = 7, height = 5, dpi = 300)
    message("--> Saved Volcano Plot: ", plot_file)
  }
}






#5


#=================
#qc of cells across clusters (OPTIONAL!!!!!!!!)
#=================


#distribution of cells by groups

merged_seurat_filtered_11$group <- as.factor(merged_seurat_filtered_11$group)
merged_seurat_filtered_11$cluster_res.0.6 <- as.factor(merged_seurat_filtered_11$cluster_res.0.6)

ggplot(merged_seurat_filtered_11@meta.data, aes(x = group, fill = cluster_res.0.6)) +
  geom_bar(position = "fill") +
  theme_classic() +
  labs(x = "Condition", y = "Proportion of Cells", fill = "Cluster") +
  scale_y_continuous(labels = scales::percent)


View(merged_seurat_filtered_11@meta.data)


# number of cells in cluster
seurat_obj <- readRDS(file.choose("11dims_0.6res_all_subset.rds"))
target_cluster <- "10"
subset_obj <- subset(seurat_obj, idents = target_cluster)
table(Idents(subset_obj), subset_obj$group)




# additional qc (Optional!!!!!!!!)

#   DESeq2 MA plot with labels -- QC
plotMA(dds, name = "early_lifeCS.late_lifeR", ylim = c(-6, 6), alpha = 0.05) #specify pvalue or padj
sig_genes <- res_am[which(!is.na(res_am$padj) & res_am$padj < 0.05), ] #specify pvalue or padj
text(
  x = sig_genes$baseMean,          
  y = sig_genes$log2FoldChange,    
  labels = sig_genes$gene,        
  pos = 4,                        
  col = "black",                  
  cex = 0.8                  
)


#  fold change of gene expression
lfc <- res["Gclc", "log2FoldChange"]
fold_change_ratio <- 2^lfc
print(fold_change_ratio)


#expression of gene per cell within cluster
FeaturePlot(AT2s, "Zfp36", split.by = "group")


#umap with colored mt genes
FeaturePlot( object = `11dims_0.6res_all_clusters_29.06.26`, 
             reduction = "umap", 
             features = "percent.mt", 
             cols = c("lightgrey", "red"))
                                                     

# VlnPlot for gene expression
AT2_subset_0_mt$group <- factor(AT2_subset_0_mt$group, levels = c("CTRL_N", "CTRL_R", "CS_N", "CS_R"))


v1 <- VlnPlot(
  object = AT2_subset_0_mt,               
  features = "Gclc",          
  group.by = "group",          
  pt.size = 0.5,
  add.noise = FALSE,           
  cols = c("CTRL_N" = "#999999", "CTRL_R" = "#33bbee", "CS_N" = "#ee3377", "CS_R" = "#cc0000")
) 
v1 <- v1 + theme(
  legend.position = "none",
  axis.text.x = element_text(angle = 45, hjust = 1, color = "black")
)

print(v1)