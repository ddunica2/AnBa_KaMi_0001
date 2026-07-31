#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# goal: to merge seu objects (formerly lists but merged in previous step) and
# use BPCells on-disc storage and sketch to handle 3.1million pig cells
#
# Previously I was writing each pig e.g. kasseri list to one seu object
# Now, merge kasseri, edam_, leerdamer etc (all pigs and all cells)....to one mega 
# object
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~


# Make sure libPath points to where seurat_env is located
.libPaths("/gpfs/igmmfs01/eddie/ddunica2-proj/donncha_conda_envs/seurat_env/lib/R/library")

# Load libraries
source("scripts/libraries_with_helper_function.R")

# Set global seed
set.seed(123L)

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Deal with previously run samples and top-up samples.
# Convert each object to BPCells-backed Seurat object. Include path 
# to topped_up merged_qs, and exclude legacy merged.qs that are superceded by topups
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

files <- sort(list.files("data", pattern = "_merged\\.qs$", full.names = TRUE))
topup_files <- sort(list.files("data/merged_with_topups", pattern = "_topup_replaced_merged\\.qs$", full.names = TRUE))

files_key <- sub("_merged.qs$", "", basename(files))
topup_files_keys <- sub("_topup_replaced_merged\\.qs$", "", basename(topup_files))

files <- files[!(files_key %in% topup_files_keys)]

final_files <- sort(c(files, topup_files))

# check keys on final_file
final_keys <- basename(final_files)
final_keys <- sub("_topup_replaced_merged\\.qs$", "", final_keys)
final_keys <- sub("_merged\\.qs$", "", final_keys)
stopifnot(!anyDuplicated(final_keys))

# Store on-disk BPCells matrices
dir.create("data/bpcells", showWarnings = FALSE)
 
# Store Seurat objects that point to BPCells matrices
dir.create("data/bpcells_objects", showWarnings = FALSE)
 
for (f in final_files) {
    cat("Reading:", f, "\n")
    obj <- qread(f)

    obj$source_file <- basename(f)
    obj$is_topup_replacement <- grepl("_topup_replaced_merged\\.qs$", basename(f))
    
    counts <- LayerData(obj, assay = "RNA", layer = "counts")

    sample_name <- sub("\\.qs$", "", basename(f))
    bp_dir <- file.path("data/bpcells", paste0(sample_name, "_RNA_counts"))

    cat("Writing BPCells matrix:", bp_dir, "\n")
    write_matrix_dir(counts, dir = bp_dir)

    cat("Reopening BPCells matrix\n")
    bp_counts <- open_matrix_dir(bp_dir)

    cat("Creating BPCells-backed Seurat object\n")
    obj_bp <- CreateSeuratObject(
        counts = bp_counts,
        meta.data = obj[[]]
    )

    if (length(Assays(obj)) > 0 && DefaultAssay(obj) %in% names(Assays(obj_bp@assays))) {

        DefaultAssay(obj_bp) <- "RNA"
    }

    if (length(levels(Idents(obj))) > 0) {

        Idents(obj_bp) <- Idents(obj)
    }

    out_file <- file.path("data/bpcells_objects", paste0(sample_name, "_BP.qs"))
    cat("Saving:", out_file, "\n")
    qsave(obj_bp, out_file)

    rm(obj, counts, bp_counts, obj_bp)
    gc()
}

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Combine the separate BPCells directories
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# List all the BPCells directories created in the loop
bp_dirs <- list.dirs("data/bpcells", full.names = TRUE, recursive = FALSE)

# Open each directory as an on-disk pointer and collect them in a list
bp_matrices_list <- list()
for (d in bp_dirs) {
    sample_id <- basename(d)
    bp_matrices_list[[sample_id]] <- open_matrix_dir(d)
}

# Horizontally bind all 3.1 million cells together. Takes less than a second 
# because it only links the disk pointers!
merged_bp_pointer <- do.call(cbind, bp_matrices_list)

# Write master 3.1M matrix to its own folder. Optimises disk read speeds for 
# downstream tasks
final_master_dir <- "data/bpcells_master_3M_counts"
write_matrix_dir(merged_bp_pointer, dir = final_master_dir)

# Final unified master matrix
final_counts <- open_matrix_dir(final_master_dir)

if (anyDuplicated(colnames(final_counts))) {
    stop("Duplicated cell names in final_counts")
}

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Create the Master 3.1M Cell Seurat Object
#
# Gather and combine the metadata from your saved Seurat objects
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
object_files <- list.files("data/bpcells_objects", pattern = "_BP\\.qs$", full.names = TRUE)

meta_list <- list()
for (f in object_files) {
    print(paste0("qread", f))
    obj_tmp <- qread(f)
    meta_list[[f]] <- obj_tmp[[]]
    rm(obj_tmp)
    gc()
}

names(meta_list) <- NULL

# Combine all metadata rows into one master data frame
master_metadata <- do.call(rbind, meta_list)

if (anyDuplicated(rownames(master_metadata))) {
    stop("Duplicated cell names in master_metadata")
}

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Ensure metadata row names exactly match the cell columns in master matrix
# BPCells will throw an error if the matrix column names and metadata rownames 
# don't match.
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Ensure metadata contains exactly the same cells as the BPCells matrix
stopifnot(setequal(rownames(master_metadata), colnames(final_counts)))

# Reorder metadata to match count matrix column order
master_metadata <- master_metadata[colnames(final_counts), , drop = FALSE]

# Final strict check
stopifnot(identical(rownames(master_metadata), colnames(final_counts)))

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Create your ultimate 3.1-million-cell Seurat Object. This object will only 
# take up a few megabytes of RAM, which is pretty cool.
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
mega_obj <- CreateSeuratObject(
    counts = final_counts,
    meta.data = master_metadata
)

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# SketchData
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# SketchData takes a normalised dataset and a set of variable features 
mega_obj <- NormalizeData(mega_obj, verbose = TRUE)
mega_obj <- FindVariableFeatures(mega_obj, nfeatures = 2000, verbose = TRUE)

# Save master object pointer
qsave(mega_obj, "data/mega_obj_3.1M_cells_BPCells.qs")

# Run SketchData with 50K 'cells', leverage.score method and seed
mySket <- SketchData(
    object = mega_obj,
    ncells = 50000,
    method = "LeverageScore",
    var.name = "leverage.score",
    sketched.assay = "sketch",
    features = VariableFeatures(mega_obj),
    verbose = TRUE,
    seed = 123L
)

# Switch Assay to analyse the sketched dataset (in-memory)
DefaultAssay(mySket) <- 'sketch'

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Now perform standard clustering and visualization of the pre-harmony 50,000 'cell' dataset
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
set.seed(123L)
mySket <- FindVariableFeatures(mySket, verbose = TRUE)
mySket <- ScaleData(mySket, vars.to.regress = "percent.mt", verbose = TRUE)
mySket <- RunPCA(mySket, verbose = TRUE, seed.use = 123L)

# Check elbow plot
ElbowPlot(mySket, reduction = "pca", ndims = 50) +
    ggplot2::ggtitle("PCA elbow plot on 50k sketch: FindNeighbors and\nRunUMAP dimensions determination") +
    geom_vline(xintercept = 12, 
               color = "forestgreen", 
               linetype = "dotted", 
               linewidth = 1
               ) +
    annotate(
        "text",
        x = 14,
        y = Inf,
        label = "dims(n)",
        # angle = 90,
        vjust = 1.2, hjust = 0.1
    ) 
# saved as pca_elbowplot_50k_sketch.png

mySket <- FindNeighbors(mySket, dims = 1:15, verbose = TRUE)
mySket <- FindClusters(mySket, resolution = 0.2, verbose = TRUE, random.seed = 123L)
mySket <- RunUMAP(mySket, dims = 1:15, return.model = TRUE, seed.use = 123L)

qsave(mySket, "data/mySket.qs")

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# FindMarkers analysis - pre-harmony
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Make sure assay set to the the sketched dataset (in-memory)
DefaultAssay(mySket) <- "sketch"
Idents(mySket) <- "sketch_snn_res.0.2"

# FindMarkers
markers_pos_strict_sketch_dataset_pre_harmony <- FindAllMarkers(
    mySket,
    assay = "sketch",
    slot = "data",
    only.pos = TRUE,
    min.pct = 0.7,
    logfc.threshold = 0.75, 
    verbose = TRUE,
    random.seed = 123L
)

qsave(
    markers_pos_strict_sketch_dataset_pre_harmony, 
    "data/markers_pos_strict_sketch_dataset_pre_harmony_dims1:15_res_0.2.qs"
    )

dim1 <- DimPlot(mySket, 
                label = TRUE, 
                label.size = 3, 
                reduction = 'umap', 
                group.by = "sketch_snn_res.0.2"
                ) +
    NoLegend() + 
    ggtitle("pre-harmony integration:\n 50K sketch pig atlas") +
    coord_fixed(ratio = 1)
# saved as `plots/pre-harmony_integration_50K_sketch_pig_atlas.png`

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Integration
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
set.seed(123L)

intSket <- RunHarmony(
    object = mySket,
    group.by.vars = "sequencing_date",
    reduction.use = "pca",
    dims.use = 1:15,
    verbose = TRUE
)

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Now perform standard clustering and visualization of the post-harmony 50,000 'cell' dataset
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Make sure assay set to the the sketched dataset (in-memory)
DefaultAssay(intSket) <- "sketch"

set.seed(123L)

intSket <- FindVariableFeatures(intSket, verbose = TRUE)
intSket <- ScaleData(intSket, vars.to.regress = "percent.mt", verbose = TRUE)
intSket <- RunPCA(intSket, verbose = TRUE, seed.use = 123L)
intSket <- FindNeighbors(intSket, dims = 1:15, verbose = TRUE)
intSket <- FindClusters(intSket, resolution = 0.2, verbose = TRUE, 
                        random.seed = 123L)
intSket <- RunUMAP(intSket, dims = 1:15, return.model = TRUE, seed.use = 123L, 
                   verbose = TRUE)

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# FindMarkers analysis - post-harmony
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Make sure the Idents are for the `sketch_snn_res.0.2`
Idents(intSket) <- "sketch_snn_res.0.2"
head(Idents(intSket))
table(Idents(intSket), useNA = "ifany")

# FindMarkers
markers_pos_strict_sketch_dataset_post_harmony <- FindAllMarkers(
    intSket,
    assay = "sketch",
    slot = "data",
    only.pos = TRUE,
    min.pct = 0.7,
    logfc.threshold = 0.75, 
    verbose = TRUE,
    random.seed = 123L
)

qsave(
    markers_pos_strict_sketch_dataset_post_harmony, 
    "data/markers_pos_strict_integrated_sketch_dims1:15_res_0.2.qs"
    )

dim2 <- DimPlot(intSket, 
                label = TRUE, 
                label.size = 3, 
                reduction = 'umap', 
                group.by = "sketch_snn_res.0.2"
) +
    NoLegend() + 
    ggtitle("post-harmony integration:\n 50K sketch pig atlas") +
    coord_fixed(ratio = 1)
# saved as `plots/post-harmony_integration_50K_sketch_pig_atlas.png`

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# check distribution of the 'cells' from each animal in the sketch
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
sketch_nuclei <- rownames(Embeddings(mySket, "umap"))
pig_counts <- table(mySket$pig_name[sketch_nuclei])

bp_sketch <- barplot(
    pig_counts,
    col = "steelblue",
    ylab = "Number of sketch nuclei",
    xlab = "",
    main = "Sketch nuclei per pig",
    names.arg = rep("", length(pig_counts))
)

text(
    x = bp_sketch,
    y = par("usr")[3] - 0.04 * diff(par("usr")[3:4]),
    labels = names(pig_counts),
    srt = 45,
    adj = 1,
    xpd = TRUE,
    cex = 0.8
)

# Saved as "plots/sketch_nuclei_per_pig.png"

all_pig_counts <- table(mySket@meta.data$pig_name)

all_bp_sketch <- barplot(
    all_pig_counts,
    col = "steelblue",
    ylab = "Number of nuclei",
    xlab = "",
    main = "All nuclei per pig",
    names.arg = rep("", length(pig_counts))
)

text(
    x = all_bp_sketch,
    y = par("usr")[3] - 0.04 * diff(par("usr")[3:4]),
    labels = names(all_pig_counts),
    srt = 45,
    adj = 1,
    xpd = TRUE,
    cex = 0.8
)

# Saved as "plots/all_nuclei_per_pig.png"

qsave(intSket, "data/intSket.qs")

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Annotating the integrated `sketched object`
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
myClus <- sort(unique(markers_pos_strict_sketch_dataset_post_harmony$cluster))
for(i in myClus) {
    print(i)
    print(
        markers_pos_strict_sketch_dataset_post_harmony |> dplyr::filter(cluster == i) |> head(n = 25) |> pull(gene)
    ) 
}



#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# ProjectData analysis
#
# ProjectData extends the cluster labels and dimensional reductions learned on 
# the sketched cells to the full dataset. The ProjectData function projects the 
# on-disk data, onto the sketch assay. It returns a Seurat object that 
# includes a:
#   -  Dimensional reduction (PCA): The pca.full dimensional reduction extends 
#      the pca reduction on the sketched cells to all cells in the dataset
#   -  Dimensional reduction (UMAP): The full.umap dimensional reduction extends 
#      the umap reduction on the sketched cells to all cells in the dataset
#    - Cluster labels: The cluster_full column in the object metadata now labels 
#      all cells in the dataset with one of the cluster labels derived from the
#      sketched cells
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# set future globals as required (trial and error)
options(future.globals.maxSize = 4 * 1024^3)

# ProjectData
intSket <- ProjectData(
    object = intSket,
    assay = "RNA",
    full.reduction = "pca.full",
    sketched.assay = "sketch",
    sketched.reduction = "pca",
    umap.model = "umap",
    dims = 1:15,
    refdata = list(cluster_full = "sketch_snn_res.0.2")
)

# Set Assay as 'RNA'
DefaultAssay(intSket) <- "RNA"

# DimPlot of full dataset seurat clusters
dim3 <- DimPlot(
    intSket,
    reduction = "full.umap",
    group.by = "cluster_full",
    label = TRUE,
    label.size = 3,
    alpha = 0.1
) + 
    NoLegend() +
    coord_fixed(ratio = 1) +
    ggtitle("post-harmony integration:\n full dataset sketch projection pig atlas") 

# saved as `plots/post-harmony_integration_full_dataset_sketch_projection_pig_atlas.png`

# DefaultAssay(intSket) <- 'sketch'
# p1 <- FeaturePlot(intSket, 'CD68')
# DefaultAssay(intSket) <- 'RNA'
# p2 <- FeaturePlot(intSket, 'CD68')
# p1 | p2



# Save integrated object with projected data
qsave(intSket, "data/intSket.qs")

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# FindMarkers analysis - post-harmony on `cluster_full`
# Note: it is not feasible to look for markers in the full dataset. For one-vs-all 
# marker testing, Seurat is repeatedly comparing hundreds of thousands of cells 
# against millions of others. 
# Instead, add arg to specify no more than 10000 nuclei from each cluster which
# is 10000*15 = 150000 nuclei in the FindAllMarkers
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Make sure the Idents are for the full dataset
Idents(intSket) <- "cluster_full"
head(Idents(intSket))
table(Idents(intSket), useNA = "ifany")

# FindMarkers
markers_pos_strict_full_dataset <- FindAllMarkers(
    intSket,
    assay = "RNA",
    layer = "data",
    only.pos = TRUE,
    min.pct = 0.7,
    logfc.threshold = 0.75, 
    verbose = TRUE,
    max.cells.per.ident = 10000,
    random.seed = 123L
)

qsave(markers_pos_strict_full_dataset, "data/markers_pos_strict_full_data_set_dims1:15_res_0.2.qs")

# The max.cells.per.ident was stalling - possibly due to BPCells inefficiencies.

# Downsample full dataset (n = 15 clusters * ~ 5K nuclei), in line with sketch 
# (n=50K), and repeat FindAllMarkers.


set.seed(123L)

Idents(intSket) <- "cluster_full"  # use your projected cluster column

max_cells_per_cluster <- 5000

cells_use <- unlist(
    lapply(levels(Idents(intSket)), function(cl) {
        
        message(paste0("WhichCells cluster number ", cl))
        cells <- WhichCells(intSket, idents = cl)
        
        message(paste0("Sampling cluster number ", cl))
        sample(cells, min(length(cells), max_cells_per_cluster))
        
    }),
    use.names = FALSE
)

length(cells_use)
table(Idents(intSket)[cells_use])

# Create downsampled object
intSket_ds <- subset(intSket, cells = cells_use)

Idents(intSket_ds) <- "cluster_full"
DefaultAssay(intSket_ds) <- "RNA"

# Run FindAllMarkers on downsampled object....this takes about ~ 2 hr
markers_pos_strict_downsampled_full_dataset <- FindAllMarkers(
    intSket_ds,
    assay = "RNA",
    layer = "data",
    only.pos = TRUE,
    min.pct = 0.7,
    logfc.threshold = 0.75,
    verbose = TRUE
)














# `markers_pos_strict_full_dataset` only gave markers for cluster2 (which reassuringly
# overlap with markers cluster2 in pre- and post-harmony lists). Repeat less strict
Idents(intSket) <- "cluster_full"
DefaultAssay(intSket) <- "RNA"
markers_pos_relax_full_dataset <- FindAllMarkers(
    intSket,
    only.pos = TRUE,
    min.pct = 0.4,
    logfc.threshold = 0.5, 
    verbose = TRUE
)

# This failed with I/O error...
# options



# Using the sketch annotation FindMarkers like below, I took the top markers
# per cluster, fed them the UOE ELM chatgpt which returned the sketch_cluster_annotations

myClus <- sort(unique(markers_pos_strict$cluster))
for(i in myClus) {
    print(i)
    print(
        markers_pos_strict |> dplyr::filter(cluster == i) |> head(n = 15) |> pull(gene)
    ) 
}

sketch_cluster_annotations <- c(
    "0"  = "Fibroblast",
    "1"  = "Activated mesenchymal / myofibroblast-like",
    "2"  = "Endothelial-like vascular-associated",
    "3"  = "Endothelial",
    "4"  = "Contractile smooth muscle cell",
    "5"  = "Contractile smooth muscle / myofibroblast-like",
    "6"  = "Activated mesenchymal / myofibroblast-like",
    "7"  = "Mural / vascular smooth muscle",
    "8"  = "Adventitial fibroblast / stromal",
    "9"  = "Lymphoid immune",
    "10" = "Schwann / peripheral glial-like",
    "11" = "Endothelial subtype",
    "12" = "Lymphatic endothelial",
    "13" = "Mural / pericyte-SMC intermediate",
    "14" = "Adipocyte",
    "15" = "Schwann / peripheral glial-like subtype"
)

# or alternatively tidier
# cluster_annotations <- c(
#     "0"  = "Fibro",
#     "1"  = "Act_Mesen",
#     "2"  = "Vasc_Endo",
#     "3"  = "Endo",
#     "4"  = "SMC",
#     "5"  = "SMC_Myo",
#     "6"  = "Act_Mesen",
#     "7"  = "Mural",
#     "8"  = "Adv_Fibro",
#     "9"  = "Lymphoid",
#     "10" = "Schwann",
#     "11" = "Endo_2",
#     "12" = "Lymph_Endo",
#     "13" = "Mural_2",
#     "14" = "Adipo",
#     "15" = "Schwann_2"
# )


# transfer sketch annotations to full datasset
intSket$celltype_full <- unname(sketch_cluster_annotations[as.character(intSket$cluster_full)])

#===============================================================================
#........................................
intSket$pig_number <- factor(intSket$pig_number)
intSket$pig_name <- factor(intSket$pig_name)
intSket$timepoint <- factor(intSket$timepoint)
intSket$final_id <- factor(intSket$final_id)
intSket$sequencing_date <- factor(intSket$sequencing_date)

intSket <- intSket |> 
    FindNeighbors(reduction = "harmony", dims = 1:15, verbose = TRUE) |> 
    FindClusters(resolution = 0.2, verbose = TRUE, random.seed = 123L) |> 
    RunUMAP(reduction = "harmony", dims = 1:15,
            seed.use = 123L, verbose = TRUE)

dim2 <- DimPlot(intSket, 
                label = TRUE, 
                label.size = 3, 
                reduction = 'umap', 
                group.by = "seurat_clusters"
                ) + 
    NoLegend() + 
    ggtitle("post-harmony integration:\n 50K sketch pig atlas") +
    coord_fixed(ratio = 1)

dim1 | dim2
qsave(intSket, "data/integrated_50K_sketch.qs")

# We can now extend the cluster labels and dimensional reductions learned on the 
# sketched cells to the full dataset

options(future.globals.maxSize = 8 * 1024^3)

intSket <- ProjectData(
    object = intSket,
    assay = 'RNA',
    full.reduction = 'pca.full',
    sketched.assay = 'sketch',
    sketched.reduction = 'pca',
    umap.model = 'umap',
    dims = 1:15,
    refdata = list(cluster_full = 'seurat_clusters'))
# now that we have projected the full dataset, switch back to analyzing all cells
DefaultAssay(intSket) <- 'RNA'




# Look the effect of harmony on nuclei and the makeup of their nearest neighbours
library(lisi)

set.seed(123)

cells_use <- sample(rownames(Embeddings(intSket, "harmony")), 20000)
myEmb_har <- Embeddings(intSket, "harmony")[cells_use, ]
myEmb_pca <- Embeddings(intSket, "pca")[cells_use, ]
myMeta <- intSket@meta.data[cells_use, ]

# sequencing_date
lisi_har_seq_date <- compute_lisi(myEmb_har, myMeta, "sequencing_date")
lisi_pca_seq_date <- compute_lisi(myEmb_pca, myMeta, "sequencing_date")

ggplot(lisi_har_seq_date, aes(x = sequencing_date)) +
    geom_density(fill = "steelblue", alpha = 0.4) +
    theme_bw() +
    labs(x = "LISI (sequencing_date)", 
         y = "Density", 
         title = "post-harmony lisi (on harmony)")

ggplot(lisi_pca_seq_date, aes(x = sequencing_date)) +
    geom_density(fill = "steelblue", alpha = 0.4) +
    theme_bw() +
    labs(x = "LISI (sequencing_date)", 
         y = "Density", 
         title = "pre-harmony lisi (on pca)")

lisi_seq_date_df <- data.frame(
    value = c(lisi_pca_seq_date$sequencing_date, lisi_har_seq_date$sequencing_date),
    method = rep(c("PCA", "Harmony"), each = length(lisi_pca_seq_date$sequencing_date))
)

p1 <- ggplot(lisi_seq_date_df, aes(method, value, fill = method)) +
    geom_violin() +
    geom_boxplot(width = 0.12, outlier.shape = NA, fill = "white") +
    scale_fill_manual(values = c("Harmony" = "grey65", "PCA" = "steelblue4")) +
    coord_cartesian(ylim = c(1, 8)) +
    labs(x = "Embedding", y = "LISI score", title = "LISI by seq_date")
