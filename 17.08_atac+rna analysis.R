library(Seurat)
library(Signac)
library(TxDb.Mmusculus.UCSC.mm10.knownGene)
library(dplyr)
library(ggplot2)
library(GenomeInfoDb)
library(patchwork)
library(DESeq2)
library(AnnotationDbi)
library(org.Mm.eg.db) # Mouse database
library(JASPAR2020)
library(TFBSTools)
library(BSgenome.Mmusculus.UCSC.mm10)
library(data.table)
library(stringr)
library(fgsea)
library(msigdbr)
library(tibble)
library(readr)
set.seed(42)







#=====================================================================================================
# 1    Joint datasets visualization
#=====================================================================================================


my_object <- readRDS("R:/Biochemistry_and_Medical_Genetics/Labs/Jones/LabUsers/Rehina/data/with_atac/processed/13 dims + cleaned/29.07_se_integrated_atac_clean_filtered_p0.5_6.rds")


# 1. Set the active identity to cell_type
Idents(my_object) <- "cell_type"

my_object <- RenameIdents(
  my_object,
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

# save into a new, clear metadata column (Recommended)
my_object$celltype_named <- Idents(my_object)
saveRDS(my_object, file = "29.07_se_integrated_atac_clean_filtered_p0.5_6.rds")


# 1. Compute multimodal neighbors using your EXISTING reductions
my_object <- FindMultiModalNeighbors(
  object = my_object,
  reduction.list = list("pca", "lsi"),
  dims.list = list(
    1:11, # RNA
    2:13  # ATAC
  ),
  modality.weight.name = "RNA.weight"
)

# 2. Generate a new UMAP based on the combined WNN graph
my_object <- RunUMAP(
  my_object, 
  nn.name = "weighted.nn", 
  reduction.name = "wnn.umap", 
  reduction.key = "wnnUMAP_"
)

# 3. Find joint clusters
my_object <- FindClusters(
  my_object, 
  graph.name = "wsnn", 
  algorithm = 3, 
  resolution = 0.8
)


#visualization 
# 1. Compute individual UMAPs if they don't already exist in your object
my_object <- RunUMAP(my_object, reduction = "pca", dims = 1:11, reduction.name = "umap.rna")
my_object <- RunUMAP(my_object, reduction = "lsi", dims = 2:13, reduction.name = "umap.atac")

# 2. Plot all three side-by-side using your new WNN cluster IDs
p1 <- DimPlot(my_object, reduction = "umap.rna", label = TRUE, repel = TRUE) + ggtitle("RNA Only")
p2 <- DimPlot(my_object, reduction = "umap.atac", label = TRUE, repel = TRUE) + ggtitle("ATAC Only")
p3 <- DimPlot(my_object, reduction = "wnn.umap", label = TRUE, repel = TRUE) + ggtitle("WNN (Joint)")

p1 + p2 + p3 & NoLegend() & theme(plot.title = element_text(hjust = 0.5))



# Set the metadata column that contains your 9 cell types
# (Change "cell_type" if your column is named "predicted.id" or "celltype_named")
celltype_col <- "celltype_named" 

# 1. Create individual plots explicitly grouped by cell type
p1 <- DimPlot(
  my_object, 
  reduction = "umap.rna", 
  group.by = celltype_col, 
  label = TRUE, 
  label.size = 3.5, 
  repel = TRUE
) + ggtitle("RNA Only")

p2 <- DimPlot(
  my_object, 
  reduction = "umap.atac", 
  group.by = celltype_col, 
  label = TRUE, 
  label.size = 3.5, 
  repel = TRUE
) + ggtitle("ATAC Only")

p3 <- DimPlot(
  my_object, 
  reduction = "wnn.umap", 
  group.by = celltype_col, 
  label = TRUE, 
  label.size = 3.5, 
  repel = TRUE
) + ggtitle("WNN (Joint)")

# 2. Combine and display side-by-side
(p1 | p2 | p3) & theme(plot.title = element_text(hjust = 0.5))






#=====================================================================================================
# 2  Joint scRNA/scATAC Downstream Analysis: TF Motifs & GSEA
#=====================================================================================================


# -------------------------------------------------------------------------
# Design: ~ early_life + late_life + early_life:late_life
# Outputs: Full Gene Tables (for GSEA/Integration) & Significant DEG Tables
# -------------------------------------------------------------------------



# 1. Preprocessing & Data Cleaning


# Load Seurat object if not already present in workspace
seurat_obj <- readRDS("R:/Biochemistry_and_Medical_Genetics/Labs/Jones/LabUsers/Rehina/data/no_atac/processed/09.07_cleaned_cells_11dims_0.4res.rds")

my_object <- seurat_obj        
target_resolution <- "clean_clusters_res.0.4"  

# Merge layers across groups (Seurat v5 compatibility)
my_object_jo <- JoinLayers(my_object, cells = c("group"))

# 1. Identify mitochondrial genes (mouse prefix "^mt-")
mt_genes <- grep(pattern = "^mt-", x = rownames(my_object_jo), value = TRUE)
message("Found ", length(mt_genes), " mitochondrial genes to remove.")

# 2. Identify genes with zero expression across all cells
raw_counts <- GetAssayData(my_object_jo, assay = "RNA", layer = "counts")
total_counts_per_gene <- rowSums(raw_counts)
zero_expressed_genes <- names(total_counts_per_gene[total_counts_per_gene == 0])
message("Found ", length(zero_expressed_genes), " zero-expressed genes to remove.")

# 3. Determine genes to KEEP
genes_to_keep <- rownames(my_object_jo)[
  !(rownames(my_object_jo) %in% mt_genes) & 
    !(rownames(my_object_jo) %in% zero_expressed_genes)
]

# 4. Subset Seurat object
my_object_cleaned <- my_object_jo[genes_to_keep, ]

message("\nOriginal object: ", nrow(my_object_jo), " genes and ", ncol(my_object_jo), " cells.")
message("Cleaned object:  ", nrow(my_object_cleaned), " genes and ", ncol(my_object_cleaned), " cells.")

my_object <- my_object_cleaned

# Map cluster numbers to official cell type labels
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

# Set active identity to target resolution
Idents(my_object) <- target_resolution
all_clusters <- levels(factor(my_object@meta.data[[target_resolution]]))

# Setup output folder for CSVs
output_dir <- "./DEG_results_full_and_sig/"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)


# 2. Main Processing Loop (Cell Type / Cluster Level)

for (clust in all_clusters) {
  message("\n=======================================================")
  message(" Processing Cluster: ", clust)
  message("=======================================================")
  
  cell_type_label <- ifelse(clust %in% names(cluster_to_cell_type), 
                            cluster_to_cell_type[clust], 
                            "Unknown")
  
  cluster_subset <- subset(my_object, idents = clust)
  
  # Cell count safety filter
  if (ncol(cluster_subset) < 10) {
    warning("Skipping cluster ", clust, " due to insufficient cells (< 10).")
    next
  }
  
  # Step A: Create Pseudobulk Aggregation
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
  
  counts_matrix <- GetAssayData(pseudo_seurat, assay = "RNA", layer = "counts")
  
  # Step B: Prepare Metadata (colData)
  coldata <- data.frame(
    sample_id = colnames(counts_matrix),
    group     = pseudo_seurat$group,
    row.names = colnames(counts_matrix)
  )
  
  coldata$early_life <- factor(ifelse(grepl("^CS", coldata$sample_id), "CS", "CTRL"), levels = c("CTRL", "CS"))
  coldata$late_life  <- factor(ifelse(grepl("-N_", coldata$sample_id), "N", "R"), levels = c("N", "R"))
  
  if (!all(colnames(counts_matrix) == rownames(coldata))) {
    warning("Metadata alignment failed for cluster ", clust, ". Skipping.")
    next
  }
  
  # Step C: Low-Count Gene Filtering per Sample Group
  groups <- unique(coldata$group)
  keep_list <- lapply(groups, function(g) {
    samples_in_group <- coldata$sample_id[coldata$group == g]
    group_size <- length(samples_in_group)
    rowSums(counts_matrix[, samples_in_group, drop = FALSE] >= 10) >= group_size
  })
  
  keep <- Reduce(`|`, keep_list)
  counts_matrix <- counts_matrix[keep, ]
  
  if (nrow(counts_matrix) < 100) {
    warning("Too few genes passed QC for cluster ", clust, ". Skipping.")
    next
  }
  
  # Step D: Fit DESeq2 Interaction Model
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
  
  
  # 3. Explicit Contrast Setup
  
  
  # Confirm available coefficient names in DESeq2 object
  res_names <- resultsNames(dds)
  
  # Define explicit biological contrasts
  contrasts <- list(
    # 1. Main Interaction Term: Synergistic / Priming Effect
    "synergy_interaction" = "early_lifeCS.late_lifeR",
    
    # 2. Response to Late-Life Re-exposure in CTRL animals (CTRL_R vs CTRL_N)
    "late_life_in_CTRL"   = "late_life_R_vs_N",
    
    # 3. Baseline Early-Life Effect prior to Re-exposure (CS_N vs CTRL_N)
    "early_life_baseline" = "early_life_CS_vs_CTRL",
    
    # 4. Response to Late-Life Re-exposure in CS animals (CS_R vs CS_N)
    # Calculated as: (late_life_R_vs_N) + (early_lifeCS.late_lifeR)
    "late_life_in_CS"     = list(c("late_life_R_vs_N", "early_lifeCS.late_lifeR"))
  )
  
  
  # 4. Extract, Annotate, and Export Results (Full & Sig Tables)
  
  for (contrast_name in names(contrasts)) {
    contrast_spec <- contrasts[[contrast_name]]
    
    # Extract results dynamically (handles single coefficients and list contrasts)
    res <- if (is.list(contrast_spec)) {
      results(dds, contrast = contrast_spec)
    } else {
      results(dds, name = contrast_spec)
    }
    
    res_df <- as.data.frame(res)
    res_df$gene_id <- rownames(res_df)
    
    # Calculate unlogged, intuitive Fold Change (+2 for 2-fold up, -2 for 2-fold down)
    res_df$fold_change <- ifelse(
      res_df$log2FoldChange >= 0,
      2^(res_df$log2FoldChange),
      -1 * (2^abs(res_df$log2FoldChange))
    )
    
    # -----------------------------------------------------------------------
    # Annotate ALL Genes (Full Dataset)
    # -----------------------------------------------------------------------
    if (nrow(res_df) > 0) {
      
      first_valid_id <- na.omit(res_df$gene_id)[1]
      key_type <- ifelse(grepl("^ENSMUS", first_valid_id), "ENSEMBL", "SYMBOL")
      
      tryCatch({
        res_df$gene_name   <- mapIds(org.Mm.eg.db, keys = res_df$gene_id, column = "SYMBOL", keytype = key_type, multiVals = "first")
        res_df$chromosome  <- mapIds(org.Mm.eg.db, keys = res_df$gene_id, column = "CHR", keytype = key_type, multiVals = "first")
        res_df$description <- mapIds(org.Mm.eg.db, keys = res_df$gene_id, column = "GENENAME", keytype = key_type, multiVals = "first")
      }, error = function(e) {
        warning("Annotation mapping failed for cluster ", clust, " (", contrast_name, "): ", e$message)
        res_df$gene_name   <- NA
        res_df$chromosome  <- NA
        res_df$description <- NA
      })
      
      res_df$cell_type      <- cell_type_label
      res_df$cluster_number <- clust
      res_df$contrast       <- contrast_name
      
      preferred_order <- c(
        "gene_id", "gene_name", "chromosome", "description", 
        "log2FoldChange", "fold_change", "pvalue", "padj", 
        "cell_type", "cluster_number", "contrast"
      )
      
      cols_to_move <- intersect(preferred_order, names(res_df))
      remaining_cols <- setdiff(names(res_df), cols_to_move)
      res_df <- res_df[, c(cols_to_move, remaining_cols), drop = FALSE]
      
      # Sort FULL table by raw p-value (required for GSEA ranking)
      res_df <- res_df[order(res_df$pvalue), ]
      
      # -----------------------------------------------------------------------
      # Export FULL DEG Table (ALL Genes)
      # -----------------------------------------------------------------------
      full_file_name <- file.path(output_dir, paste0("FULL_DEG_Table_Cluster_", clust, "_", cell_type_label, "_", contrast_name, ".csv"))
      write.csv(res_df, file = full_file_name, row.names = FALSE)
      message("--> Saved FULL table (all genes): ", full_file_name)
      
      # -----------------------------------------------------------------------
      # Export SIGNIFICANT DEG Table (padj < 0.05)
      # -----------------------------------------------------------------------
      sig_df <- res_df[!is.na(res_df$padj) & res_df$padj < 0.05, ]
      
      if (nrow(sig_df) > 0) {
        sig_df <- sig_df[order(sig_df$padj), ]
        
        sig_file_name <- file.path(output_dir, paste0("SIG_DEG_Table_Cluster_", clust, "_", cell_type_label, "_", contrast_name, ".csv"))
        write.csv(sig_df, file = sig_file_name, row.names = FALSE)
        message("--> Saved SIGNIFICANT table (padj < 0.05, n = ", nrow(sig_df), "): ", sig_file_name)
      } else {
        message("No significant DEGs (padj < 0.05) found for cluster ", clust, " (", contrast_name, ")")
      }
    }
  }
}

message("\nAnalysis Complete! Results stored in: ", normalizePath(output_dir))







#=====================================================================
# 3    scATAC-seq Downstream Analysis: RNA-Filtered TF Motifs & GSEA
#======================================================================


# 1. ATAC Peak Coordinate Sanitation, Chromatin Assay Reconstruction & JASPAR TF Motif Initialization 

seurat_atac <- readRDS("R:/Biochemistry_and_Medical_Genetics/Labs/Jones/LabUsers/Rehina/data/29.07_se_integrated_atac_clean_filtered_p0.5_6.rds")
DefaultAssay(seurat_atac) <- "ATAC"

# Load JASPAR Motifs
pfm <- getMatrixSet(
  x = JASPAR2020,
  opts = list(collection = "CORE", tax_group = 'vertebrates', all_versions = FALSE)
)

# Clean Out-of-Bounds Peak Coordinates
peaks_gr <- granges(seurat_atac[["ATAC"]])
peaks_gr <- keepStandardChromosomes(peaks_gr, pruning.mode = "coarse")
peaks_gr <- peaks_gr[seqnames(peaks_gr) != "chrM"]

seqinfo(peaks_gr) <- seqinfo(BSgenome.Mmusculus.UCSC.mm10)[seqlevels(peaks_gr)]
peaks_gr <- trim(peaks_gr)
peaks_gr <- peaks_gr[width(peaks_gr) > 0]

counts_matrix <- GetAssayData(seurat_atac, assay = "ATAC", layer = "counts")
peak_names_clean <- paste0(seqnames(peaks_gr), "-", start(peaks_gr), "-", end(peaks_gr))

common_peaks <- intersect(rownames(counts_matrix), peak_names_clean)
counts_matrix <- counts_matrix[common_peaks, ]
peaks_gr <- peaks_gr[peak_names_clean %in% common_peaks]

# Rebuild Clean Assay inside seurat_atac
new_atac_assay <- CreateChromatinAssay(
  counts = counts_matrix,
  ranges = peaks_gr,
  genome = "mm10",
  annotation = Annotation(seurat_atac[["ATAC"]])
)

seurat_atac[["ATAC"]] <- new_atac_assay

# Add Motifs & Region Stats
message("Adding motifs and calculating region statistics...")
seurat_atac <- AddMotifs(object = seurat_atac, genome = BSgenome.Mmusculus.UCSC.mm10, pfm = pfm)
seurat_atac <- RegionStats(object = seurat_atac, genome = BSgenome.Mmusculus.UCSC.mm10)


# 2. GROUP-AWARE RNA FILTERING

filter_motifs_by_rna <- function(motifs_df, seurat_obj, cluster_id, min_pct_cells = 0.05, pval_cutoff = 0.05, group_col = "group") {
  if (is.null(motifs_df) || nrow(motifs_df) == 0) return(NULL)
  
  # 1. P-value Filtering: Try padj first; fall back to nominal pvalue if empty/unavailable
  if ("p.adjust" %in% colnames(motifs_df) && any(!is.na(motifs_df$p.adjust) & motifs_df$p.adjust < pval_cutoff)) {
    motifs_df <- motifs_df %>% dplyr::filter(!is.na(p.adjust) & p.adjust < pval_cutoff)
  } else if ("pvalue" %in% colnames(motifs_df)) {
    motifs_df <- motifs_df %>% dplyr::filter(!is.na(pvalue) & pvalue < pval_cutoff)
  }
  
  if (nrow(motifs_df) == 0) return(NULL)
  
  # 2. Extract RNA data safely for Seurat v5
  cluster_cells <- tryCatch({ WhichCells(seurat_obj) }, error = function(e) NULL)
  if (is.null(cluster_cells) || length(cluster_cells) == 0) return(motifs_df)
  
  rna_matrix <- tryCatch({
    obj_rna <- seurat_obj[["RNA"]]
    if ("data" %in% Layers(obj_rna)) {
      LayerData(obj_rna, layer = "data")[, cluster_cells, drop = FALSE]
    } else {
      joined_rna <- JoinLayers(obj_rna)
      LayerData(joined_rna, layer = "data")[, cluster_cells, drop = FALSE]
    }
  }, error = function(e) {
    tryCatch({
      GetAssayData(seurat_obj, assay = "RNA", slot = "data")[, cluster_cells, drop = FALSE]
    }, error = function(e2) NULL)
  })
  
  if (is.null(rna_matrix)) return(motifs_df)
  
  # 3. Group-Specific Filter: Check if TF is expressed in >= min_pct_cells in AT LEAST ONE group
  cell_groups <- if (group_col %in% colnames(seurat_obj@meta.data)) {
    seurat_obj@meta.data[cluster_cells, group_col]
  } else {
    rep("all", length(cluster_cells))
  }
  
  unique_groups <- unique(cell_groups)
  expressed_in_any_group <- c()
  
  for (g in unique_groups) {
    grp_cells <- cluster_cells[cell_groups == g]
    if (length(grp_cells) >= 5) {
      grp_matrix <- rna_matrix[, grp_cells, drop = FALSE]
      pct_grp <- rowSums(grp_matrix > 0) / length(grp_cells)
      genes_in_grp <- names(pct_grp[pct_grp >= min_pct_cells])
      expressed_in_any_group <- unique(c(expressed_in_any_group, genes_in_grp))
    }
  }
  
  # 4. Match TF names to expressed RNA genes
  motifs_df$gene_symbol_title <- stringr::str_to_title(gsub("\\(.*\\)", "", motifs_df$motif.name))
  motifs_df$gene_symbol_upper <- toupper(gsub("\\(.*\\)", "", motifs_df$motif.name))
  expressed_upper <- toupper(expressed_in_any_group)
  
  filtered_motifs <- motifs_df %>% 
    dplyr::filter(
      gene_symbol_title %in% expressed_in_any_group | 
      gene_symbol_upper %in% expressed_upper | 
      motif.name %in% expressed_in_any_group
    )
  
  return(filtered_motifs)
}


# 3. SETUP DATA & OBJECT PREPARATION

seurat_atac[["RNA"]] <- JoinLayers(seurat_atac[["RNA"]])
DefaultAssay(seurat_atac) <- "ATAC"

species_name <- "Mus musculus" 
m_df <- msigdbr(species = species_name, category = "C5", subcategory = "BP")
fgsea_sets <- m_df %>% split(x = .$gene_symbol, f = .$gs_name)

base_net_path <- "//research-smb/RFHS/Biochemistry_and_Medical_Genetics/Labs/Jones/LabUsers/Rehina/data"

contrast_dirs <- list(
  "1_Priming_Wald"    = paste0(base_net_path, "/with_atac/processed/13 dims + cleaned/29.07_early_late_wald/synergy_interaction_results"),
  "2_Only_Late_Wald"     = paste0(base_net_path, "/with_atac/processed/13 dims + cleaned/29.07_late_wald"),
  "3_Priming_LRT"        = paste0(base_net_path, "/with_atac/processed/13 dims + cleaned/29.07_synergy_lrt_results"),
  "4_Early_Life_Baseline_Wald" = paste0(base_net_path, "/with_atac/processed/13 dims + cleaned/29.07_early_life_baseline")
)

master_output <- paste0(base_net_path, "/downstream_results_4_contrasts")
dir.create(master_output, showWarnings = FALSE, recursive = TRUE)

cluster_map <- c(
  "0" = "EC", "1" = "AT2", "2" = "Col13+FB", "3" = "AT1", 
  "4" = "club", "5" = "cill", "6" = "cEC", "7" = "AM", 
  "8" = "Peri", "9" = "Mes"
)

# 4. MAIN LOOP

for (contrast_label in names(contrast_dirs)) {
  
  target_dir <- contrast_dirs[[contrast_label]]
  if (!dir.exists(target_dir)) next
  
  csv_files <- list.files(path = target_dir, pattern = "\\.csv$", full.names = TRUE)
  if (any(grepl("Candidate_Hits", csv_files, ignore.case = TRUE))) {
    csv_files <- csv_files[grepl("Candidate_Hits", csv_files, ignore.case = TRUE)]
  }
  
  message("\n==================================================================")
  message(" PROCESSING CONTRAST: ", contrast_label)
  message("==================================================================")
  
  for (file_path in csv_files) {
    
    file_name <- basename(file_path)
    peaks_df <- tryCatch({ as.data.frame(readr::read_csv(file_path, show_col_types = FALSE, progress = FALSE)) }, error = function(e) NULL)
    if (is.null(peaks_df) || nrow(peaks_df) == 0) next
    
    cluster_num <- gsub(".*Cluster_([0-9]+).*", "\\1", file_name)
    cell_type_name <- cluster_map[cluster_num]
    
    sub_out <- paste0(master_output, "/", contrast_label, "/Cluster_", cluster_num, "_", cell_type_name)
    dir.create(sub_out, showWarnings = FALSE, recursive = TRUE)
    
    cell_subset <- tryCatch({
      if (!is.na(cell_type_name) && cell_type_name %in% Idents(seurat_atac)) {
        subset(seurat_atac, idents = cell_type_name)
      } else {
        subset(seurat_atac, subset = cell_type == cluster_num)
      }
    }, error = function(e) NULL)
    
    if (is.null(cell_subset) || ncol(cell_subset) < 10) next
    DefaultAssay(cell_subset) <- "ATAC"
    
    # Identify key columns
    fc_col   <- intersect(c("log2FoldChange", "log2FoldC", "avg_log2FC", "stat"), colnames(peaks_df))[1]
    pval_col <- intersect(c("pvalue", "p_val", "p.value"), colnames(peaks_df))[1]
    padj_col <- intersect(c("padj", "p.adjust", "fdr"), colnames(peaks_df))[1]
    gene_col <- intersect(c("SYMBOL", "gene_name", "gene", "gene_id", "nearestGene"), colnames(peaks_df))[1]
    peak_id_col <- intersect(c("peak_id", "peak", "feature", "query_region"), colnames(peaks_df))[1]
    if (is.na(peak_id_col)) peak_id_col <- colnames(peaks_df)[1]
    
    # Filter DAP hits for Motifs: Try padj first, fall back to pvalue
    if (!is.na(padj_col) && sum(!is.na(peaks_df[[padj_col]]) & peaks_df[[padj_col]] < 0.05) >= 3) {
      sig_df <- peaks_df %>% dplyr::filter(!is.na(!!sym(padj_col)) & !!sym(padj_col) < 0.05)
    } else if (!is.na(pval_col)) {
      sig_df <- peaks_df %>% dplyr::filter(!is.na(!!sym(pval_col)) & !!sym(pval_col) < 0.05)
    } else {
      sig_df <- peaks_df
    }
    
    write.csv(sig_df, paste0(sub_out, "/Significant_DAP_Hits.csv"), row.names = FALSE)
    message("  --> Cluster ", cluster_num, " (", cell_type_name, "): ", nrow(sig_df), " candidate peaks for motifs")
    
    # --------------------------------------------------------------------------
    # A. TF MOTIF ANALYSIS
    # --------------------------------------------------------------------------
    MIN_TF_EXPRESSION_PCT <- 0.05
    
    if (!is.na(fc_col) && nrow(sig_df) > 0) {
      gained_peaks   <- sig_df %>% dplyr::filter(!!sym(fc_col) > 0) %>% pull(!!sym(peak_id_col))
      dampened_peaks <- sig_df %>% dplyr::filter(!!sym(fc_col) < 0) %>% pull(!!sym(peak_id_col))
      
      # 1. Gained Motifs
      if (length(gained_peaks) >= 3) {
        motifs_up <- tryCatch({ FindMotifs(object = cell_subset, features = gained_peaks) }, error = function(e) NULL)
        
        if (!is.null(motifs_up) && nrow(motifs_up) > 0) {
          motifs_up_filt <- filter_motifs_by_rna(
            motifs_df = motifs_up, 
            seurat_obj = cell_subset, 
            cluster_id = cell_type_name, 
            min_pct_cells = MIN_TF_EXPRESSION_PCT,
            pval_cutoff = 0.05,
            group_col = "group"
          )
          
          if (!is.null(motifs_up_filt) && nrow(motifs_up_filt) > 0) {
            write.csv(motifs_up_filt, paste0(sub_out, "/Enriched_TF_Motifs_Gained_RNA_Filtered.csv"), row.names = TRUE)
            
            p_mot_up <- MotifPlot(object = cell_subset, motifs = head(rownames(motifs_up_filt), 6)) + 
              ggtitle(paste0("Expressed TF Motifs Gained: ", cell_type_name))
            
            ggsave(paste0(sub_out, "/TF_Motifs_Gained_Filtered.png"), plot = p_mot_up, width = 8, height = 6)
            message("     [Saved] Filtered Gained TF Motifs (RNA-backed)")
          } else {
            message("     [Notice] No gained motifs met expression threshold AND p/padj < 0.05")
          }
        }
      }
      
      # 2. Dampened Motifs
      if (length(dampened_peaks) >= 3) {
        motifs_dn <- tryCatch({ FindMotifs(object = cell_subset, features = dampened_peaks) }, error = function(e) NULL)
        
        if (!is.null(motifs_dn) && nrow(motifs_dn) > 0) {
          motifs_dn_filt <- filter_motifs_by_rna(
            motifs_df = motifs_dn, 
            seurat_obj = cell_subset, 
            cluster_id = cell_type_name, 
            min_pct_cells = MIN_TF_EXPRESSION_PCT,
            pval_cutoff = 0.05,
            group_col = "group"
          )
          
          if (!is.null(motifs_dn_filt) && nrow(motifs_dn_filt) > 0) {
            write.csv(motifs_dn_filt, paste0(sub_out, "/Enriched_TF_Motifs_Dampened_RNA_Filtered.csv"), row.names = TRUE)
            
            p_mot_dn <- MotifPlot(object = cell_subset, motifs = head(rownames(motifs_dn_filt), 6)) + 
              ggtitle(paste0("Expressed TF Motifs Dampened: ", cell_type_name))
            
            ggsave(paste0(sub_out, "/TF_Motifs_Dampened_Filtered.png"), plot = p_mot_dn, width = 8, height = 6)
            message("     [Saved] Filtered Dampened TF Motifs (RNA-backed)")
          } else {
            message("     [Notice] No dampened motifs met expression threshold AND p/padj < 0.05")
          }
        }
      }
    }
    
    # --------------------------------------------------------------------------
    # B. GSEA PATHWAY ENRICHMENT
    # --------------------------------------------------------------------------
    if (!is.na(gene_col) && !is.na(fc_col)) {
      gene_rank_df <- peaks_df %>% 
        dplyr::filter(!is.na(!!sym(gene_col)) & !is.na(!!sym(fc_col))) %>%
        dplyr::group_by(!!sym(gene_col)) %>%
        dplyr::summarise(rank_metric = mean(!!sym(fc_col), na.rm = TRUE)) %>%
        dplyr::arrange(desc(rank_metric))
      
      ranks <- deframe(gene_rank_df)
      
      if (length(ranks) >= 5) {
        fgsea_res <- tryCatch({ fgsea(pathways = fgsea_sets, stats = ranks, minSize = 3, maxSize = 500) }, error = function(e) NULL)
        
        if (!is.null(fgsea_res) && nrow(fgsea_res) > 0) {
          fgsea_res$leadingEdge <- sapply(fgsea_res$leadingEdge, function(x) paste(x, collapse = ", "))
          fgsea_sorted <- fgsea_res %>% dplyr::arrange(padj)
          
          write.csv(fgsea_sorted, paste0(sub_out, "/GSEA_Pathway_Enrichment.csv"), row.names = FALSE)
          
          top_pathways <- rbind(
            head(fgsea_sorted %>% dplyr::filter(NES > 0), 10), 
            tail(fgsea_sorted %>% dplyr::filter(NES < 0), 10)
          )
          
          if (nrow(top_pathways) > 0) {
            p_gsea <- ggplot(top_pathways, aes(reorder(pathway, NES), NES, fill = NES > 0)) +
              geom_col() + coord_flip() + theme_bw() +
              labs(x = "Pathway", y = "NES", title = paste0("GSEA Pathways: ", cell_type_name)) +
              scale_fill_manual(values = c("TRUE" = "red", "FALSE" = "blue"), guide = "none")
            
            ggsave(paste0(sub_out, "/GSEA_Pathways_Plot.png"), plot = p_gsea, width = 9, height = 7)
          }
        }
      }
    }
  }
}

message("\nAll 4 contrasts and clusters processed successfully!")