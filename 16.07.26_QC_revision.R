
#=====================================================================================
#PURPOSE -- check whether we don`t have problems with input data for sn/scRNA-seq data, check what correction might help
#=====================================================================================


library(reshape2)
library(bluster)
library(scDblFinder)
library(scater)
library(Seurat)
library(SingleCellExperiment)
library(ggplot2)
library(dplyr)
library(scuttle)
library(DropletUtils)
set.seed(42)

#=====================================================================================
#1 doublets check
#=====================================================================================



#  conversion to SingleCellExperiment object

seurat_obj <- readRDS(file.choose("09.08_0_mt_AM_subset.rds")) #chose seurat object after you deleted all mt genes in it
seurat_obj <- JoinLayers(seurat_obj)
sce_object <- as.SingleCellExperiment(seurat_obj, assay = "RNA")

#score of doublets probability per cell(high -- doublets)
sce_object.dbl <- scDblFinder(sce_object, clusters=colLabels(sce_object))
saveRDS(sce_object.dbl, file = "sce_with_doublets.rds")
# Visualize the doublet scores
sce_object.dbl <- runUMAP(sce_object.dbl, dimred = "PCA")
plotUMAP(sce_object.dbl, colour_by = "scDblFinder.score")



# Visualize the doublet scores in seurat object

# Add the continuous score
seurat_obj$scDblFinder.score <- sce_object.dbl$scDblFinder.score

# Add the categorical class (singlet/doublet)
seurat_obj$scDblFinder.class <- sce_object.dbl$scDblFinder.class


seurat_obj <- RunUMAP(seurat_obj, reduction = "harmony", dims = 1:11)    # specify n of PC based on rna data

Reductions(seurat_obj)

FeaturePlot(seurat_obj, 
            features = "scDblFinder.score", 
            reduction = "umap") + 
  ggtitle("Doublet Score Gradient")
DimPlot(seurat_obj, group.by = "scDblFinder.class", reduction = "umap")





#=====================================================================================
# 2  QC comparison across clusters
#=====================================================================================

metadata <- seurat_obj@meta.data
metadata$cells <- rownames(metadata)


# umi
metadata %>% 
  dplyr::filter(cluster_res.0.6 %in% c(0:12)) %>%            #specify target clusters
  ggplot(aes(color = sample, x = nCount_RNA, fill = sample)) + 
  geom_density(alpha = 0.2) + 
  scale_x_log10() + 
  theme_classic() +
  ylab("Cell density") +
  geom_vline(xintercept = 500) +
  facet_wrap(~cluster_res.0.6) 

# QC comparison 1 cluster umi count
subset_metadata <- seurat_obj@meta.data
subset_metadata %>% 
  ggplot(aes(color = sample, x = nCount_RNA, fill = sample)) + 
  geom_density(alpha = 0.2) + 
  scale_x_log10() + 
  theme_classic() +
  ylab("Cell density") +
  geom_vline(xintercept = 500) 




# genes count
metadata %>% 
  dplyr::filter(cluster_res.0.6 %in% c(0:12)) %>%              #specify target clusters
  ggplot(aes(color = sample, x = nFeature_RNA, fill = sample)) + 
  geom_density(alpha = 0.2) + 
  scale_x_log10() + 
  theme_classic() +
  ylab("Cell density") +
  geom_vline(xintercept = 300) +
  facet_wrap(~cluster_res.0.6)



#  the percentage of mitochondrial genes
seurat_obj[["mitoRatio"]] <- PercentageFeatureSet(seurat_obj, pattern = "^mt-")
seurat_obj[["mitoRatio"]] <- seurat_obj[["mitoRatio"]] / 100
metadata <- seurat_obj@meta.data


metadata %>% 
  dplyr::filter(cluster_res.0.6 %in% c(0:12)) %>%             #specify target clusters
  ggplot(aes(color = sample, x = mitoRatio, fill = sample)) + 
  geom_density(alpha = 0.2) + 
  scale_x_log10() + 
  theme_classic() +
  ylab("Cell density") +
  geom_vline(xintercept = 0.2) +
  facet_wrap(~cluster_res.0.6, ncol = 3)




#complexity
metadata$log10GenesPerUMI <- log10(metadata$nFeature_RNA) / log10(metadata$nCount_RNA)
metadata %>% 
  dplyr::filter(cluster_res.0.6 %in% c(0:12)) %>%                    #specify target clusters
  ggplot(aes(x = log10GenesPerUMI, color = sample, fill = sample)) + 
  geom_density(alpha = 0.2) + 
  theme_classic() +
  geom_vline(xintercept = 0.8) +
  ylab("Cell density") +
  facet_wrap(~cluster_res.0.6, ncol = 3)





# =========================================================================
# share of low /high expressed genes in comparison -- validation of suspicious clusters
# =========================================================================


target_clusters <- c("1", "7")  # e.g., "1" (AT2 - robust) vs "8" (Peri - sparse)

if (!exists("seurat_obj")) {
  message("Loading Seurat object...")
  seurat_obj <- readRDS("R:/Biochemistry_and_Medical_Genetics/Labs/Jones/LabUsers/Rehina/data/no_atac/processed/final files/09.07_cleaned_cells_11dims_0.4res.rds")                     #cleaned seurat object
}
my_object <- seurat_obj
target_resolution <- "clean_clusters_res.0.4"    #chose target resolution if seurat objected conyains several of them
Idents(my_object) <- target_resolution
cluster_to_cell_type <- c("1" = "AT2", "7" = "AM")  #specify

plot_data <- data.frame()

for (clust in target_clusters) {
  cell_type_label <- ifelse(clust %in% names(cluster_to_cell_type), 
                            cluster_to_cell_type[clust], "Unknown")
  
  cluster_subset <- subset(my_object, idents = clust)
  
  # Aggregate counts to pseudobulk
  pseudo_seurat <- tryCatch({
    AggregateExpression(
      cluster_subset, 
      assays = "RNA", 
      return.seurat = TRUE, 
      group.by = c("group", "sample"),
      verbose = FALSE
    )
  }, error = function(e) return(NULL))
  
  if (is.null(pseudo_seurat)) next
  
  # Get raw counts matrix
  counts_matrix <- as.matrix(GetAssayData(pseudo_seurat, assay = "RNA", layer = "counts"))
  
  # Apply your standard pipeline's QC filter to see what actually gets tested
  groups <- unique(pseudo_seurat$group)
  keep_list <- lapply(groups, function(g) {
    # Match sample IDs containing the group prefix
    samples_in_group <- colnames(counts_matrix)[grepl(g, colnames(counts_matrix))]
    group_size <- length(samples_in_group)
    rowSums(counts_matrix[, samples_in_group, drop = FALSE] >= 10) >= group_size
  })
  keep <- Reduce(`|`, keep_list)
  filtered_counts <- counts_matrix[keep, ]  #after filtering
  #filtered_counts <- counts_matrix          # before filtering, choose only 1
  
  # Melt for plotting (using log1p to handle zeros cleanly)
  log_counts <- log2(filtered_counts + 1)
  melted_counts <- melt(log_counts)
  colnames(melted_counts) <- c("Gene", "Sample", "Log2_Expression")
  melted_counts$Cluster <- paste0("Cluster ", clust, " (", cell_type_label, ")")
  
  plot_data <- rbind(plot_data, melted_counts)
}

#plot
profile_plot <- ggplot(plot_data, aes(x = Log2_Expression, fill = Cluster)) +
  geom_density(alpha = 0.5) +
  theme_minimal() +
  labs(
    title = "Expression Profile Distribution (after QC Genes)",
    subtitle = "Comparing the ratio of low-expression vs. high-expression genes",
    x = "Log2 (Raw Counts + 1)",
    y = "Density",
    fill = "Cell Type"
  ) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.subtitle = element_text(face = "italic", hjust = 0.5, color = "grey30"),
    legend.position = "top"
  )

# Save Plot
plot_file <- paste0("Diagnostics_Expression_Profile_Comparison_8.png")
ggsave(plot_file, plot = profile_plot, width = 8, height = 5, dpi = 300)
message("--> Saved Expression Profile Plot: ", plot_file)









#3


#==========================
# ambient rna revision
#==========================



# Convert your existing Seurat object to SingleCellExperiment
seurat_obj <- JoinLayers(se_integrated)
sce <- as.SingleCellExperiment(seurat_obj, assay = "RNA")




# 1.  QC IDENTIFICATION
# Identify mitochondrial genes and calculate per-cell QC metrics
sce <- addPerCellQC(sce, subsets=list(Mt=grep("^mt-", rownames(sce))))
summary(sce$subsets_Mt_percent == 0)

# Run adaptive thresholding for QC metrics
stats <- quickPerCellQC(colData(sce), sub.fields="subsets_Mt_percent")
colSums(as.matrix(stats))

# mitochondrial outlier threshold 
stats$high_subsets_Mt_percent <- isOutlier(sce$subsets_Mt_percent, 
                                           type="higher", min.diff=0,5)          #specify percentage of mt genes that allowed
stats$discard <- Reduce("|", stats[, colnames(stats) != "discard"])
colSums(as.matrix(stats))

# Visualize the QC metrics
plotColData(sce, x="group", y="subsets_Mt_percent",
            colour_by=I(stats$high_subsets_Mt_percent))

plotColData(sce, x="sample", y="subsets_Mt_percent",
            colour_by=I(stats$high_subsets_Mt_percent))


# AMBIENT RNA CORRECTION 


# Distinguish true cell/nuclei droplets from empty droplets
e.out <- emptyDrops(counts(sce))
summary(e.out$FDR <= 0.001)

#  Estimate the profile of the ambient background RNA pool
ambient <- estimateAmbience(counts(sce), round=FALSE, good.turing=FALSE)

#  Sum up counts across all identified true nuclei droplets
nuclei <- rowSums(counts(sce)[, which(e.out$FDR <= 0.001)])

# Count and log how many genes have absolutely 0 expression across the dataset
num_zero_genes <- sum(rowSums(counts(sce)) == 0)
cat("Number of genes with zero expression:", num_zero_genes, "\n")

#  Define your mitochondrial genes using the rownames 
is_mito_clean <- grepl("^mt-", rownames(sce))


# Filter out the unexpressed genes from raw inputs BEFORE calculating contam
expressed_genes  <- nuclei > 0
nuclei_filtered  <- nuclei[expressed_genes]
ambient_filtered <- ambient[expressed_genes]

# Get numerical positions of mitochondrial genes relative to our filtered data
is_mito_filtered_indices <- which(is_mito_clean[expressed_genes])

# Calculate ambient contamination using the mathematically clean vectors
contam_fixed <- controlAmbience(
  y = nuclei_filtered, 
  ambient = ambient_filtered, 
  features = is_mito_filtered_indices, 
  mode = "proportion"
)

# Extract the first column as a clean vector for plotting
contam_plot <- contam_fixed[, 1]
is_mito_plot_logical <- is_mito_clean[expressed_genes]


# PLOTTING THE CONTAMINATION PROFILE


plot_mask <- is.finite(log10(nuclei_filtered + 1)) & is.finite(contam_plot)
x_data    <- log10(nuclei_filtered[plot_mask] + 1)
y_data    <- contam_plot[plot_mask] * 100
color_vec <- ifelse(is_mito_plot_logical[plot_mask], "red", "grey")

plot(
  x = x_data, 
  y = y_data, 
  col = color_vec, 
  pch = 16,
  xlab = "Log-nuclei expression", 
  ylab = "Contamination (%)",
  main = "Ambient RNA Contamination Profile"
)



# ACTUAL REMOVAL: Clean the counts matrix by subtracting ambient RNA background

sce_clean_cells <- sce[rowSums(counts(sce)) > 0, !stats$discard]

# Run removeAmbience on the optimized matrix -- runs approx 20-30 m
cleaned_counts <- removeAmbience(
  counts(sce_clean_cells), 
  ambient = ambient[rowSums(counts(sce)) > 0], 
  groups = sce_clean_cells$group 
)

assay(sce_clean_cells, "counts", withDimnames=FALSE) <- cleaned_counts

#Remove the 13 mitochondrial genes row-wise
is_mito_gene <- grep("^mt-", rownames(sce_clean_cells))
sce_final    <- sce_clean_cells[-is_mito_gene, ]



# SUBSETTING/FILTERING THE CELL MATRIX 


# Track original dimensions for your final count report
initial_cells <- ncol(sce)
initial_genes <- nrow(sce)

cells_after_qc <- ncol(sce_clean_cells)
cells_removed  <- initial_cells - cells_after_qc

#Filter out mitochondrial genes entirely from the matrix 
is_mito_gene           <- grep("^mt-", rownames(sce_clean_cells))
sce_final              <- sce_clean_cells[-is_mito_gene, ]
genes_after_filtering  <- nrow(sce_final)
mito_genes_removed     <- initial_genes - genes_after_filtering

# Print your report to the console so you can see the final numbers
cat("QC Report:\n",
    "Cells removed:", cells_removed, "\n",
    "Cells remaining:", cells_after_qc, "\n",
    "Mito genes removed:", mito_genes_removed, "\n",
    "Genes remaining:", genes_after_filtering, "\n")



# Convert the filtered, ambient-corrected SCE object back to Seurat
final_seurat_obj_07.07 <- as.Seurat(sce_final, counts = "counts", data = NULL) 


# visualization
# 1. Normalize the ambient-cleaned raw counts
final_seurat_obj_07.07 <- NormalizeData(final_seurat_obj_07.07)

# 2. Identify highly variable genes
final_seurat_obj_07.07 <- FindVariableFeatures(final_seurat_obj_07.07, selection.method = "vst", nfeatures = 2000)

# 3. Scale the data (regress out variations)
final_seurat_obj_07.07 <- ScaleData(final_seurat_obj_07.07)

# 4. Run PCA (This creates the 'pca' reduction that was missing!)
final_seurat_obj_07.07 <- RunPCA(final_seurat_obj_07.07, features = VariableFeatures(object = final_seurat_obj_07.07))

final_seurat_obj_07.07 <- FindNeighbors(final_seurat_obj_07.07, graph.name = "cluster", dims = 1:11)  # specify n of PC based on rna data

final_seurat_obj_07.07 <- FindClusters(final_seurat_obj_07.07, graph.name = "cluster", 
                                       resolution = 0.6)         # specify with rule of thumb
Idents(final_seurat_obj_07.07) <-  "cluster_res.0.6"
final_seurat_obj_07.07 <- RunUMAP(final_seurat_obj_07.07, dims = 1:11)                  # specify n of PC based on rna data

saveRDS(object = `merged_seurat_filtered_11`, file = "11dims_0.6res_all_clusters_29.06.26.rds")  # SAVE IF CORRECT

DimPlot(final_seurat_obj_07.07, reduction = "umap", group.by = "cluster_res.0.6", label = TRUE) + ggtitle("dims 11/ res.0.6  -- cleaned seurat obj 0.5%")


# markers identification
# findConserved markers, specify where is from your data

seurat_clean_jo<- JoinLayers(seurat_clean)
Idents(seurat_clean_jo) <- "clean_clusters_res.0.4"

# actual function, need to be run 1 by 1
markers_cluster_7<- Seurat::FindConservedMarkers(seurat_clean_jo,
                                                 ident.1 = '7',
                                                 grouping.var = 'group')
View(markers_cluster_7)





#==========================================
#removing of cluster and reclustering
#==========================================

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
seurat_clean <- RunUMAP(seurat_clean, dims = 1:10)

# 8. Save your new clean object
saveRDS(object = seurat_clean, file = "cleaned_cells_10dims_0.3res.rds")

# 9. Plot the fresh results
DimPlot(seurat_clean, reduction = "umap", group.by = "clean_clusters_res.0.3", label = TRUE) + 
  ggtitle("only Unknown Cluster Removed 10dims_0.3res")





#======================================================
#removing mt and not expressed genes and reclustering
#=======================================================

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






