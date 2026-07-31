# This scripts is an EDA of the pilot pig samples (n=8, day3 `SV` and `Mid`)

# This script follows these steps:
#     
# 1) Loads SoupX-corrected and Scrublet-annotated Seurat object lists, removes\
# Scrublet-predicted doublets, and performs sanity checks on QC/doublet filtering.
# 
# 2) Compares pre- and post-Scrublet nuclei counts per sample and generates summary\
# plots of doublet removal.
# 
# 3) Merges the per-sample Seurat objects into one dataset and prepares the RNA\
# assay/layers for Seurat v5 analysis.
# 
# 4) Normalises the merged object with `SCTransform`, regressing out mitochondrial\
# percentage, then performs PCA and preliminary UMAP visualisation before integration.
# 
# 5) Applies Harmony integration using `sample_id` as the batch variable, with\
# dimensions chosen from the PCA elbow plot.
# 
# 6) Builds the integrated neighbour graph, clusters the data at resolution 0.2, runs\
# UMAP on the Harmony embedding, and saves the integrated object.
# 
# 7) Evaluates integration quality using DimPlots split by sample, pig and sequencing\
# date, cluster composition tables/heatmaps, and LISI scores comparing PCA versus\
# Harmony embeddings.
# 
# 8) Identifies cluster marker genes using `FindAllMarkers` with strict and relaxed\
# thresholds.
# 
# 9) Performs first-pass manual cell type annotation using marker genes, known\
# vascular marker panels, cluster markers, FeaturePlots/DotPlots, and ELM-assisted\
# interpretation.
# 
# 10) Adds manual annotations to the Seurat metadata and generates marker-validation\
# plots using human great saphenous vein, Baker lab, and ELM-derived vascular/immune marker sets.
# 
# 11) Saves the final integrated and manually annotated Seurat object to `data/integrated.qs`.


#-------------------------------------------------------------------------------
# Work in the seurat_env library
#-------------------------------------------------------------------------------
.libPaths("/gpfs/igmmfs01/eddie/ddunica2-proj/donncha_conda_envs/seurat_env/lib/R/library")

#-------------------------------------------------------------------------------
# Load libraries and functions
#-------------------------------------------------------------------------------
source("scripts/libraries.R")
source("functions/functions.R")
source("scripts/functions_pig_bespoke.R")

#-------------------------------------------------------------------------------
# Set global seed
#-------------------------------------------------------------------------------
set.seed(123L)

#-------------------------------------------------------------------------------
# Read in metadata. Update: 290526 - added run_date(number) information
#-------------------------------------------------------------------------------
metadata <- read_csv(
  file.path(
    "metadata",
    "pig_vgf_snRNAseq_metadata_run_info.csv"
  ),
  show_col_types = FALSE
)

#-------------------------------------------------------------------------------
# Read in post-scrublet seurat object
# Update changed input from 110526 to 290526(includes sequencing_date metadata)
#-------------------------------------------------------------------------------

seu_list <- qread("data/seurat_subset_list_soupx_scrublet.qs")

#-------------------------------------------------------------------------------
# Plot scrublet rate
#-------------------------------------------------------------------------------
doublet_summary <- purrr::map_dfr(names(seu_list), function(nm) {
  myOb <- seu_list[[nm]]
  as.data.frame(table(myOb@meta.data$scrublet_predicted_doublet, useNA = "ifany")) |>
    dplyr::rename(scrublet_predicted_doublet = Var1, n = Freq) |>
    dplyr::mutate(sample = nm)
})

ggplot(doublet_summary, aes(sample, n, fill = scrublet_predicted_doublet)) +
  geom_col(position = "stack") + 
  scale_fill_manual(values = c("FALSE" = "grey65", "TRUE" = "steelblue4")) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "Doublet counts per sample", x = "Sample", y = "Nuclei(n)", fill = "Predicted doublet")
#`plots/doublet_counts_per_sample.png`

#-------------------------------------------------------------------------------
# Filter out doublets for all samples using meta.data predicted_doublet
#-------------------------------------------------------------------------------
seu_list <- lapply(
  seu_list, function(x) { 
    x <- subset(x,  subset = scrublet_predicted_doublet == FALSE) 
    return(x)
  }
)

#-------------------------------------------------------------------------------
# Sanity check filtering doublet filtering. Should be all zero, if QCfilter ok
#-------------------------------------------------------------------------------
for (nm in names(seu_list)) {
  myOb <- seu_list[[nm]]
  md <- myOb@meta.data
  
  summary_vec <- c(
    low_counts = sum(md$nCount_RNA <= 500, na.rm = TRUE),
    high_counts = sum(md$nCount_RNA >= 50000, na.rm = TRUE),
    low_features = sum(md$nFeature_RNA <= 200, na.rm = TRUE),
    high_features = sum(md$nFeature_RNA >= 6000, na.rm = TRUE),
    high_mt = sum(md$percent.mt > 30, na.rm = TRUE)
  )
  
  cat("\n", nm, "\n", sep = "")
  print(summary_vec)
}

#-------------------------------------------------------------------------------
# Sanity doublet filtering. Should be all FALSE if doublets filtered out
#-------------------------------------------------------------------------------
for (nm in names(seu_list)) {
  myOb <- seu_list[[nm]]
  cat("\nSample:", nm, "\n")
  print(summary(myOb@meta.data$scrublet_predicted_doublet))
}

#-------------------------------------------------------------------------------
# Compare pre- and -post scrublet cell counts
#-------------------------------------------------------------------------------

# For metrics - counting pre-soupx - this object was generated by cellranger
raw <- qread("data/seurat_subset_list.qs")
for(nm in names(raw)) {print(paste(nm, ncol(raw[[nm]]), sep = " - "))}
# [1] "SVG13_D3_Midgraft - 5960"
# [1] "SVG14_D3_Midgraft - 30674"
# etc...

# For metrics - counting post-soupX
for(nm in names(seu_list)) {print(paste(nm, ncol(seu_list[[nm]]), sep = " - "))}
# [1] "SVG13_D3_Midgraft - 5858"
# [1] "SVG14_D3_Midgraft - 30437"
# etc...

# pre-scrublet df
df_pre <- data.frame(
  pig_sample = names(raw),
  n_nuclei = sapply(raw, ncol)
)

# post-scrublet df
df_post <- data.frame(
  pig_sample = names(seu_list),
  n_nuclei = sapply(seu_list, ncol)
)
 
#-------------------------------------------------------------------------------
# barpplot 
#-------------------------------------------------------------------------------
df_pre$stage <- "pre_scrublet"
df_post$stage <- "post_scrublet"
all_df <- rbind(df_pre, df_post)
  
ggplot(all_df, aes(x = pig_sample, y = n_nuclei, fill = stage)) +
  geom_col(position = "dodge") +
  scale_fill_manual(
    values = c(
      "steelblue4", "grey65"
    )
  )  +
  theme_bw() +
  theme(
      axis.text.x = element_text(angle = 45, hjust = 1)
    ) +
    labs(title = "Barplot: pre-scrublet v post-scrublet counts",
         y = "Number of nuclei", 
         x = "Sample")
#`plots/barplot_pre_v_postscrublet_counts.png`

# Free memory
rm(raw)

#-------------------------------------------------------------------------------
# merge the objects
#-------------------------------------------------------------------------------
merged <- merge(seu_list[[1]], y = seu_list[-1], add.cell.ids = names(seu_list))

# Free memory
rm(seu_list)

#-------------------------------------------------------------------------------
# Change Assay version (soupX,scrublet,h5ad to h5seurat conversion can mess 
# with Assay)
#-------------------------------------------------------------------------------
merged[["RNA"]] <- as(merged[["RNA"]], "Assay5")
inherits(merged[["RNA"]], "Assay5")

# JoinLayers
merged[["RNA"]] <- JoinLayers(merged[["RNA"]])

# Use split on the assay5 object (R will dispatch the S3 method split.Assay5())
merged[["RNA"]] <- split(merged[["RNA"]], f = merged$sample_id)

qsave(merged, "data/merged.qs")

#-------------------------------------------------------------------------------
# SCTransform - normalise
#-------------------------------------------------------------------------------

# Set future globals
options(future.globals.maxSize = 4 * 1024^3)

# run SCTransform; `regressing out` percent.mt
merged <- SCTransform(
  merged,
  assay = "RNA",
  vars.to.regress = "percent.mt",
  verbose = TRUE,
  seed.use = 123L
)

#-------------------------------------------------------------------------------
#  PCA on SCT assay and dimplots
#-------------------------------------------------------------------------------
merged <- RunPCA(merged, assay = "SCT", verbose = TRUE, seed.use = 123L)

merged <- RunUMAP(
  merged,
  reduction = "pca",
  dims = 1:12,
  reduction.name = "umap_pre",
  reduction.key = "UMAPPRE_",
  seed.use = 123L
)

qsave(merged, "data/merged.qs")

p1 <- DimPlot(merged, reduction = "umap_pre", group.by = "sample_id") + 
  labs(title = "DimPlot - preHarmony - sample_id") + 
  coord_fixed(ratio = 1)
p2 <- DimPlot(merged, reduction = "umap_pre", group.by = "pig_name") + 
  labs(title = "DimPlot - preHarmony - pig_name") + 
  coord_fixed(ratio = 1)
p3 <- DimPlot(merged, reduction = "umap_pre", group.by = "graft_update") + 
  labs(title = "DimPlot - preHarmony - graft_update") + 
  coord_fixed(ratio = 1)
p1 | p2 | p3
#`plots/dimplot_umap_pre_harmony_integration.png`

#-------------------------------------------------------------------------------
# check if number of dims chosen excessive - elbow plot
#-------------------------------------------------------------------------------
p1 <- ElbowPlot(merged, reduction = "pca", ndims = 50) +
  ggplot2::ggtitle("PCA elbow plot: FindNeighbors and\nRunUMAP dimensions determination") +
  geom_vline(xintercept = 12, color = "forestgreen", linetype = "dotted", linewidth = 1) +
  annotate(
    "text",
    x = 14,
    y = Inf,
    label = "dims(n)",
    # angle = 90,
    vjust = 1.2, hjust = 0.1
  )
#`plots/pca_elbow_dimensions_determination.png`

#-------------------------------------------------------------------------------
# Integration - based on elbow plot inflexion, dims 1:12
#-------------------------------------------------------------------------------
set.seed(123L)
int_obj <- RunHarmony(
  object = merged,
  group.by.vars = "sample_id",
  reduction.use = "pca",
  dims.use = 1:12
)

int_obj <- RunUMAP(
    int_obj,
    reduction = "harmony",
    dims = 1:12,
    reduction.name = "umap_harmony",
    reduction.key = "UMAPHARMONY_"
)

p1 <- DimPlot(int_obj, reduction = "umap_harmony", group.by = "sample_id") + 
  labs(title = "DimPlot - postHarmony - sample_id") + 
  coord_fixed(ratio = 1)
p2 <- DimPlot(int_obj, reduction = "umap_harmony", group.by = "pig_name") + 
  labs(title = "DimPlot - postHarmony - pig_name") + 
  coord_fixed(ratio = 1)
p3 <- DimPlot(int_obj, reduction = "umap_harmony", group.by = "graft_update") + 
  labs(title = "DimPlot - postHarmony - graft_update") + 
  coord_fixed(ratio = 1)
p1 | p2 | p3
#`plots/dimplot_umap_post_harmony_integration.png`

#-------------------------------------------------------------------------------
# Set factors, seurat RunUMAP workflow 
#-------------------------------------------------------------------------------
DefaultAssay(int_obj) <- "SCT" 
int_obj$sample_id <- factor(int_obj$sample_id)
int_obj$pig_number <- factor(int_obj$pig_number)
int_obj$pig_name <- factor(int_obj$pig_name)
int_obj$timepoint <- factor(int_obj$timepoint)
int_obj$final_id <- factor(int_obj$final_id)

# Note: I tweaked resolution, not shown. res=0.2 gave a reasonable cluster number
# FindClusters(resolution = c(0.2, 0.5, 0.8, 1.2))

# Count clusters at each resolution:
# sapply(
#   c("SCT_snn_res.0.2", "SCT_snn_res.0.5", "SCT_snn_res.0.8",
#     "SCT_snn_res.1.2"),
#   function(x) length(unique(merged_library[[x]][,1]))
# )

int_obj <- int_obj |> 
  FindNeighbors(reduction = "harmony", dims = 1:12) |> 
  FindClusters(resolution = 0.2, random.seed = 123L) |> 
  RunUMAP(reduction = "harmony", dims = 1:12,
          reduction.name = "umap_harmony",
          reduction.key = "UMAPHARMONY_",
          seed.use = 123L,
          )

DimPlot(int_obj, group.by = "seurat_clusters", reduction = "umap_harmony", label = T)

qsave(int_obj, "./data/integrated.qs")
# Plot to check integration - are the sample_ids mixed through the clusters
p1 <- DimPlot(int_obj, group.by = "seurat_clusters", split.by = "sample_id", 
              ncol = 4, pt.size = 1, reduction = "umap_harmony") + 
  ggtitle("Integration check:\nSplit by sample_id") + 
  coord_fixed()
#`dimplot_by_pig_name`
p2 <- DimPlot(int_obj, group.by = "seurat_clusters", split.by = "pig_name", 
              ncol = 2, pt.size = 1, reduction = "umap_harmony") + 
  ggtitle("Integration check:\nSplit by pig_name") + 
  coord_fixed()

#`dimplot_by_sequencing_date`
p3 <- DimPlot(int_obj, group.by = "seurat_clusters", split.by = "sequencing_date", 
              ncol = 2, pt.size = 1, reduction = "umap_harmony") + 
  ggtitle("Integration check:\nSplit by sequencing_date") + 
  coord_fixed()

(p1 | p2 | p3) 
#`plots/dimplot_showing_integration_between_pigs.png`

#-------------------------------------------------------------------------------
# Per-cluster composition tables - are pigs similarly distribued between
# clusters.
#-------------------------------------------------------------------------------
cluster_comp(int_obj, "sample_id", "seurat_clusters") # 8 samples
cluster_comp(int_obj, "pig_name", "seurat_clusters") # 4 pigs
cluster_comp(int_obj, "graft_orig", "seurat_clusters") # 2 `locations`

# optional heatmap-style plot of cluster composition
sct_choice <- "SCT_snn_res.0.2"

p1 <- plot_cluster_comp(int_obj, 
                        "final_id", 
                        sct_choice,
                        "pig_name integration:\n sample_id composition")  + 
  theme(plot.title = element_text(size = 9), 
        axis.text.x = element_text(angle = 45, hjust = 1)
        )

p2 <- plot_cluster_comp(int_obj, 
                        "pig_name", 
                        sct_choice,
                        "pig_name integration:\n pig_name composition")  + 
  theme(plot.title = element_text(size = 9), 
        axis.text.x = element_text(angle = 45, hjust = 1)
        )

p3 <- plot_cluster_comp(int_obj, 
                        "graft_orig", 
                        sct_choice,
                        "pig_name integration:\n graft_orig composition") + 
  theme(plot.title = element_text(size = 9), 
        axis.text.x = element_text(angle = 45, hjust = 1)
        )

(p1 | p2 | p3)
#`plots/cluster_comp_plots.png`
#-------------------------------------------------------------------------------
# Use lisi (local inverse simpson index) to call if - “For each nucleus, are its 
# nearest neighbours a good mixture of samples/pigs/conditions, or mostly from 
# the same sample/pig/condition?”
#-------------------------------------------------------------------------------
library(lisi)

set.seed(12L)

cells_use <- sample(colnames(int_obj), 20000)
myEmb_har <- Embeddings(int_obj, "harmony")[cells_use, ]
myEmb_pca <- Embeddings(int_obj, "pca")[cells_use, ]
myMeta <- int_obj@meta.data[cells_use, ]

# sample_id
lisi_har_sample <- compute_lisi(
    X = myEmb_har,
    meta_data = myMeta,
    label_colnames = "sample_id",
    perplexity = 30,
    nn_eps = 0
)

lisi_pca_sample <- compute_lisi(
    X = myEmb_pca,
    meta_data = myMeta,
    label_colnames = "sample_id",
    perplexity = 30,
    nn_eps = 0
)

ggplot(lisi_har_sample, aes(x = sample_id)) +
  geom_density(fill = "steelblue", alpha = 0.4) +
  theme_bw() +
  labs(x = "LISI (sample_id)", y = "Density")

ggplot(lisi_pca_sample, aes(x = sample_id)) +
  geom_density(fill = "steelblue", alpha = 0.4) +
  theme_bw() +
  labs(x = "LISI (sample_id)", y = "Density")

lisi_sample_df <- data.frame(
  value = c(lisi_pca_sample$sample_id, lisi_har_sample$sample_id),
  method = rep(c("PCA", "Harmony"), each = length(lisi_pca_sample$sample_id))
)

p1 <- ggplot(lisi_sample_df, aes(method, value, fill = method)) +
  geom_violin() +
  geom_boxplot(width = 0.12, outlier.shape = NA, fill = "white") +
  scale_fill_manual(values = c("Harmony" = "grey65", "PCA" = "steelblue4")) +
  coord_cartesian(ylim = c(1, 8)) +
  labs(x = "Embedding", y = "LISI score", title = "LISI by sample_id")

# pig_name
lisi_har_pig_name <- compute_lisi(
    X = myEmb_har,
    meta_data = myMeta,
    label_colnames = "pig_name",
    perplexity = 30,
    nn_eps = 0
)

lisi_pca_pig_name <- compute_lisi(
    X = myEmb_pca,
    meta_data = myMeta,
    label_colnames = "pig_name",
    perplexity = 30,
    nn_eps = 0
)

ggplot(lisi_har_pig_name, aes(x = pig_name)) +
  geom_density(fill = "steelblue", alpha = 0.4) +
  theme_bw() +
  labs(x = "LISI (pig_name)", y = "Density")

ggplot(lisi_pca_pig_name, aes(x = pig_name)) +
  geom_density(fill = "steelblue", alpha = 0.4) +
  theme_bw() +
  labs(x = "LISI (pig_name)", y = "Density")

lisi_pig_name_df <- data.frame(
  value = c(lisi_pca_pig_name$pig_name, lisi_har_pig_name$pig_name),
  method = rep(c("PCA", "Harmony"), each = length(lisi_pca_pig_name$pig_name))
)

p2 <- ggplot(lisi_pig_name_df, aes(method, value, fill = method)) +
  geom_violin() +
  geom_boxplot(width = 0.12, outlier.shape = NA, fill = "white") +
  scale_fill_manual(values = c("Harmony" = "grey65", "PCA" = "steelblue4")) +
  coord_cartesian(ylim = c(1, 4)) +
  labs(x = "Embedding", y = "LISI score", title = "LISI by pig_name")

# graft_update
lisi_har_graft <- compute_lisi(
    X = myEmb_har,
    meta_data = myMeta,
    label_colnames = "graft_update",
    perplexity = 30,
    nn_eps = 0
)

lisi_pca_graft <- compute_lisi(
    X = myEmb_pca,
    meta_data = myMeta,
    label_colnames = "graft_update",
    perplexity = 30,
    nn_eps = 0
)

ggplot(lisi_har_graft, aes(x = graft_update)) +
  geom_density(fill = "steelblue", alpha = 0.4) +
  theme_bw() +
  labs(x = "LISI (graft_update)", y = "Density")

ggplot(lisi_pca_graft, aes(x = graft_update)) +
  geom_density(fill = "steelblue", alpha = 0.4) +
  theme_bw() +
  labs(x = "LISI (graft_update)", y = "Density")

lisi_graft_df <- data.frame(
  value = c(lisi_pca_graft$graft_update, lisi_har_graft$graft_update),
  method = rep(c("PCA", "Harmony"), each = length(lisi_pca_graft$graft_update))
)

p3 <- ggplot(lisi_graft_df, aes(method, value, fill = method)) +
  geom_violin() +
  geom_boxplot(width = 0.12, outlier.shape = NA, fill = "white") +
  scale_fill_manual(values = c("Harmony" = "grey65", "PCA" = "steelblue4")) +
  coord_cartesian(ylim = c(1, 2)) +
  labs(x = "Embedding", y = "LISI score", title = "LISI by graft_update")

p1 + p2 + p3 
#`plots/lisi_score_violin_boxplots.png`

#-------------------------------------------------------------------------------
# Cell type marker preservation
#-------------------------------------------------------------------------------
DefaultAssay(int_obj) <- "SCT"

# hsv = human great saphenous vein (See: https://www.mdpi.com/2073-4409/11/17/2711)
hsv_celltype_markers <- list(
  EC = c("CCL14","ACKR1","VWF","PECAM1","AQP1"),
  FB = c("CXCL14","CFD","DCN","FBLN1","LUM"),
  SMC = c("RERGL","MYH11","ACTA2","TPM2","TAGLN"),
  NEU = c("CSF3R","NCF1","FCGR3B","G0S2","MDNA"),
  MAS = c("TPSB2","TPSAB1","CTSG","HPGD","CPA3"),
  MAC = c("CXCL8","CCL3","C1QA","C1QC","CD83"),
  MON = c("LYZ","S100A9","FCN1","S100A8","CTSS"),
  LEC = c("CCL21","TFF3","MMRN1","LYVE1","NR2F1"),
  TNK = c("GNLY","NKG7","CCL5","CCL4","IL7R"),
  B = c("MS4A1","BANK1","CD79A","CD37","CD69"),
  SCH = c("APOD", "PTGDS", "ANGPTL7", "MEG3", "CDH19"), 
  PER = c("ECRG4", "STEAP4", "IGFBP5", "KCNJ8", "RGS5")
)

for(ct in names(hsv_celltype_markers)) {
  
  print(ct)
  
  myPlot <- FeaturePlot(int_obj,
                        features = hsv_celltype_markers[[ct]]) + 
  patchwork::plot_annotation(title = paste0("pig_name integration - humGSV_", ct, "_markers")
                        )
  
  print(myPlot)
}

#-------------------------------------------------------------------------------
# Let's find markers
#-------------------------------------------------------------------------------
int_obj <- PrepSCTFindMarkers(int_obj)

qsave(int_obj, "./data/integrated.qs")

markers_pos_strict <- FindAllMarkers(
    int_obj,
    only.pos = TRUE,
    min.pct = 0.5,
    logfc.threshold = 0.5
)

 qsave(markers_pos_strict, "data/markers_pos_strict_dims1:12_res_0.2.qs")

# Top hits per cluster were input to ELM AI UOE to predict celltype, tweak
# with head(n = x)
# e.g. cluster 11
markers_pos_strict |> filter(cluster == "11") |> head() |> pull(gene)

# Isolating highlighted clusters. e.g. cluster 11
DimPlot(
   int_obj,
   cells.highlight = WhichCells(int_obj, idents = "11")
   ) 


qsave(int_obj, "./data/integrated.qs")

# markers search less stringent
markers_pos_relax <- FindAllMarkers(
  int_obj,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25
)

qsave(markers_pos_relax, "data/markers_pos_relax_dims1:12_res_0.2.qs")

#-------------------------------------------------------------------------------
# Loop to grab cluster top markers.  Input to ELM UOE AI and get celltype 
# tentative predictions
#-------------------------------------------------------------------------------
cl_ran <- names(table(int_obj@meta.data$seurat_clusters))

for(i in cl_ran) {print(i); print(markers_pos_strict |> filter(cluster == i) |> 
                                  head(n = 25) |> pull(gene))}

for(i in cl_ran) {print(i); print(markers_pos_relax |> filter(cluster == i) |> 
                                  head(n = 25) |> pull(gene))}

# count cells in each cluster
table(Idents(int_obj))

#-------------------------------------------------------------------------------
# Add ELM UOE chatgpt annotations from list to integrated object `int_obj`
#-------------------------------------------------------------------------------

# Add the manual annotations to object meta.data
man_anno_map <- c(
    "0"  = "Fibroblasts_ECM",
    "1"  = "ECM_stress_stromal",
    "2"  = "Fibroblasts_ECM_remodeling",
    "3"  = "Endothelial_1",
    "4"  = "Macrophages",
    "5"  = "Mural_SMC_like",
    "6"  = "Activated_stromal",
    "7"  = "Stress_fibroblast",
    "8"  = "Endothelial_2",
    "9"  = "Pericytes",
    "10" = "T_NK",
    "11" = "Smooth_muscle",
    "12" = "Peripheral_nerve",
    "13" = "Mito_high_stress",
    "14" = "Mast_cells",
    "15" = "Mixed_mast_mural"
)

# Add lineage to metadata
int_obj$manual_anno <- unname(man_anno_map[as.character(Idents(int_obj))])
Idents(int_obj) <- "manual_anno"

DimPlot(int_obj, group.by = "manual_anno", reduction = "umap_harmony", label = T)

qsave(int_obj, "data/integrated.qs")

#-------------------------------------------------------------------------------
# Per-cluster composition tables - are pigs similarly distributed between clusters?
#-------------------------------------------------------------------------------
cluster_comp(int_obj, "sample_id", "manual_anno") # 8 samples
cluster_comp(int_obj, "pig_name", "manual_anno") # 4 pigs
cluster_comp(int_obj, "graft_orig", "manual_anno") # 2 `locations`

# Heatmaps of cluster composition; choose either seurat_clusters or manual_anno


sct_choice <- "manual_anno"     # sct_choice <- "seurat_clusters"

p1 <- plot_cluster_comp(int_obj, 
                        "final_id", 
                        sct_choice,
                        "pig_name integration:\n sample_id composition")  + 
  theme(plot.title = element_text(size = 9), 
        axis.text.x = element_text(angle = 45, hjust = 1)
  )

p2 <- plot_cluster_comp(int_obj, 
                        "pig_name", 
                        sct_choice,
                        "pig_name integration:\n pig_name composition")  + 
  theme(plot.title = element_text(size = 9), 
        axis.text.x = element_text(angle = 45, hjust = 1)
  )

p3 <- plot_cluster_comp(int_obj, 
                        "graft_orig", 
                        sct_choice,
                        "pig_name integration:\n graft_orig composition") + 
  theme(plot.title = element_text(size = 9), 
        axis.text.x = element_text(angle = 45, hjust = 1)
  )

(p1 | p2 | p3)
#`plots/cluster_comp_plots_annotated.png`

#-------------------------------------------------------------------------------
# VlnPlots of seu obj metrics (eg nFeature_RNA etc)
#-------------------------------------------------------------------------------
vl1 <- VlnPlot(
  int_obj ,
     features = c("nFeature_RNA"),
     group.by = "manual_anno",
     pt.size = 0
   ) + 
  theme(plot.title = element_text(size = 9), 
        axis.text.x = element_text(angle = 45, hjust = 1, size = 9)
  ) + NoLegend()

vl2 <- VlnPlot(
  int_obj,
  features = c( "nCount_RNA"),
  group.by = "manual_anno",
  pt.size = 0
) + 
  theme(plot.title = element_text(size = 9), 
        axis.text.x = element_text(angle = 45, hjust = 1, size = 9)
  ) + NoLegend()

vl3 <- VlnPlot(
  int_obj,
  features = c("percent.mt"),
  group.by = "manual_anno",
  pt.size = 0
) + 
  theme(plot.title = element_text(size = 9), 
        axis.text.x = element_text(angle = 45, hjust = 1, size = 9)
  ) + NoLegend()

vl4 <- VlnPlot(
  int_obj,
  features = c("percent.mt"),
  group.by = "manual_anno",
  pt.size = 0
) + 
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        legend.text = element_text(size = 9),
        legend.title = element_text(size = 9),
        legend.key.size = unit(0.4, "cm")
  )

vl_leg <- get_legend(vl4)

vl1 | vl2 | vl3 | vl_leg
#`plots/vlnpot_nFeature_nCount_percent.mt.png`


#-------------------------------------------------------------------------------
# Sun markers (see sun_et_al_markers.R).
# TLDR: # Human great saphenous vein scRNASeq
# https://www.mdpi.com/2073-4409/11/17/2711
#-------------------------------------------------------------------------------
BasicVesselMarkersSun <- list(
  "EC" = c("CCL14", "ACKR1", "VWF", "PECAM1", "AQP1"),   #ECs
  "FB" = c("CXCL14", "CFD", "DCN", "FBLN1", "LUM"),      #Fibs
  "SMC" = c("RERGL","MYH11", "ACTA2", "TPM2", "TAGLN"),   #SMC
  "PC" = c("STEAP4", "IGFBP5", "KCNJ8", "RGS5"),         #PC
  "MAC" = c("CXCL8", "CCL3", "C1QA", "C1QC", "CD83"),     #Mac
  "TNK" = c("GNLY", "NKG7", "CCL5", "CCL4", "IL7R"),      #TNK
  "NEU" = c("CSF3R", "NCF1", "FCGR3B", "GOS2", "MNDA"),   #Neutro
  "LEC" = c("CCL21", "TFF3", "MMRN1", "LYVE1","NR2F1"),   #LEC
  "MON" = c("LYZ", "S100A9","FCN1", "S100A8", "CTSS"),    #Mono
  "MAS" = c("TPSB2","TPSAB1", "CTSG", "HPGD", "CPA3"),    #Mast
  "SCH" = c("APOD", "PTGDS", "MEG3", "CDH19","ANGPTL7"),  #Schwan
  "BC" = c("MS4A1", "BANK1", "CD79A", "CD37", "CD69")    #B cell
)

#-------------------------------------------------------------------------------
# DotPlot loop for hGSV markers (R list) over pig data
#-------------------------------------------------------------------------------
for(cl in names(BasicVesselMarkersSun)){
  myPlot <- (DotPlot(int_obj, 
                features = BasicVesselMarkersSun[[cl]]
                ) + labs(x = "Sun et al Features", y = "Manual annotation", title = paste0("Manual cluster ", cl)) +
                           theme(
                             axis.text.x = element_text(angle = 45, hjust = 1, size = 9, face = "italic"),
                             axis.text.y = element_text(size = 9, face = "italic"),
                             axis.title.x = element_text(size = 10, face = "bold"),
                             axis.title.y = element_text(size = 10, face = "bold"),
                             plot.title = element_text(size = 12),
                             legend.text = element_text(size = 7),
                             legend.title = element_text(size = 7),
                             legend.key.size = unit(0.3, "cm")
                           ) +
        coord_fixed(ratio = 1)
        )
  print(myPlot)
}

#-------------------------------------------------------------------------------
# DotPlot loop for hGSV markers (one long vector) over pig data
#-------------------------------------------------------------------------------
BasicVesselMarkersSun_2 <-  c("CCL14", "ACKR1", "VWF", "PECAM1", "AQP1",   #ECs
 "CXCL14", "CFD", "DCN", "FBLN1", "LUM",      #Fibs
 "RERGL","MYH11", "ACTA2", "TPM2", "TAGLN",   #SMC
  "STEAP4", "IGFBP5", "KCNJ8", "RGS5",         #PC
 "CXCL8", "CCL3", "C1QA", "C1QC", "CD83",     #Mac
  "GNLY", "NKG7", "CCL5", "CCL4", "IL7R",      #TNK
  "CSF3R", "NCF1", "FCGR3B", "GOS2", "MNDA",   #Neutro
  "CCL21", "TFF3", "MMRN1", "LYVE1","NR2F1",   #LEC
  "LYZ", "S100A9","FCN1", "S100A8", "CTSS",    #Mono
  "TPSB2","TPSAB1", "CTSG", "HPGD", "CPA3",    #Mast
  "APOD", "PTGDS", "MEG3", "CDH19","ANGPTL7",  #Schwan
  "MS4A1", "BANK1", "CD79A", "CD37", "CD69"   #B cell
)

DotPlot(int_obj, 
        features = BasicVesselMarkersSun_2) + 
  labs(x = "Sun et al Features", y = "Manual annotation", title = paste0("Manual clusters\nvs Sun et al")) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 9, face = "italic"),
    axis.text.y = element_text(size = 9, face = "italic"),
    axis.title.x = element_text(size = 10, face = "bold"),
    axis.title.y = element_text(size = 10, face = "bold"),
    plot.title = element_text(size = 12),
    legend.text = element_text(size = 7),
    legend.title = element_text(size = 7),
    legend.key.size = unit(0.3, "cm")
  ) +
  coord_fixed(ratio = 1)
#`plots/sun_et_al_markers_dotplot.png`

#-------------------------------------------------------------------------------
# DotPlot loop for Baker lab classic markers (R list) over pig data
#-------------------------------------------------------------------------------
# Look at baker_lab_markers
#baker_markers <- read.delim("metadata/BasicVesselMarkers_matt_bennett.txt")
baker_markers <- list("SMC" = c("ACTA2", "MYLK", "MYH11", "TAGLN", "CNN1"), 
                    "SMC_more" = c("MYOCD", "CARMN", "PTEN"), 
                    "mural_general" = c("PDGFRB", "CSPG4"), 
                    "PC" = c("ABCC9", "RGS5", "MCAM", "NES", "DES", "ANPEP", "CD248"), 
                    "FIB" = c("DCN", "LUM", "PDGFRA", "FBLN1", "DPEP1"),
                    "EC" = c("PECAM1", "VWF", "CLDN5", "CDH5"), 
                    "LEC" = c("LYVE1", "PROX1"), 
                    "MAC" = c("CD68", "C1QA"), 
                    "MON" = c("CD14"), 
                    "TC" = c("CD3G", "CD8A", "IL17R"), 
                    "BC" = c("IGKC", "IGHM", "CD19"),  
                    "NK" = c("KLRB1C", "NCR1", "EOMES"),
                    "SCH" = c("S100B", "NRXN1", "SCN7A"), 
                    "NEU" = c("CXCR2", "CSF3R", "FPR1"), 
                    "RBC_various" = c("HBA1", "HBA2", "HBB"), 
                    "CYC" = c("MKI67", "CENPF", "UBE2C") 
)

for(cl in names(baker_markers[1])){
  myPlot <- (DotPlot(int_obj, 
                     features = baker_markers[[cl]]
  ) + labs(x = "Baker lab Features", y = "Manual annotation", title = paste0("Manual clusters\nvs Baker: ", cl)) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 9, face = "italic"),
      axis.text.y = element_text(size = 9, face = "italic"),
      axis.title.x = element_text(size = 10, face = "bold"),
      axis.title.y = element_text(size = 10, face = "bold"),
      plot.title = element_text(size = 12),
      legend.text = element_text(size = 7),
      legend.title = element_text(size = 7),
      legend.key.size = unit(0.3, "cm")
    ) +
    coord_fixed(ratio = 1)
  )
  print(myPlot)
}

#-------------------------------------------------------------------------------
# DotPlot loop for Baker lab classic markers (R vector) over pig data
#-------------------------------------------------------------------------------
baker_markers_2 <- c("ACTA2", "MYLK", "MYH11", "TAGLN", "CNN1", #SMC (arterial enriched, venous depleted but still marks generally)
                     "MYOCD", "CARMN", "PTEN", #more SMC
                     "PDGFRB", "CSPG4", #general mural pops SMC/PC
                     "ABCC9", "RGS5", "MCAM", "NES", "DES", "ANPEP", "CD248", #PC
                     "DCN", "LUM", "PDGFRA", "FBLN1", "DPEP1", #Fib
                     "PECAM1", "VWF", "CLDN5", "CDH5", #EC
                     "LYVE1", "PROX1", #lec
                     "CD68", "C1QA", #macro
                     "CD14", #mono
                     "CD3G", "CD8A", "IL17R", #T cell 
                     "IGKC", "IGHM", "CD19",  #B cell
                     "KLRB1C", "NCR1", "EOMES", # NK
                     "S100B", "NRXN1", "SCN7A", #schwann
                     "CXCR2", "CSF3R", "FPR1", #neutrophils
                     "HBA1", "HBA2", "HBB", #RBC/lysis/low qual
                     "MKI67", "CENPF", "UBE2C" #cycling
)

DotPlot(int_obj, 
        features = baker_markers_2) + 
  labs(x = "Baker lab Features", y = "Manual annotation", title = paste0("Manual clusters\nvs Baker")) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 9, face = "italic"),
    axis.text.y = element_text(size = 9, face = "italic"),
    axis.title.x = element_text(size = 10, face = "bold"),
    axis.title.y = element_text(size = 10, face = "bold"),
    plot.title = element_text(size = 12),
    legend.text = element_text(size = 7),
    legend.title = element_text(size = 7),
    legend.key.size = unit(0.3, "cm")
  ) +
  coord_fixed(ratio = 1)
#`plots/baker_lab_markers_dotplot.png`


#-------------------------------------------------------------------------------
# Cluster composition heatmaps - annotated - over pig_name, sample_id, graft_update
#-------------------------------------------------------------------------------
# Get cluster composition
cluster_comp(int_obj, "pig_name", "manual_anno")
cluster_comp(int_obj, "sample_id", "manual_anno")
cluster_comp(int_obj, "graft_update", "manual_anno")

# Get cluster composition heatmaps
p1 <- plot_cluster_comp(int_obj, "sample_id", "manual_anno") +
  labs(title = "Cluster composition:\nsample_id", x = "Grouping variable", y = "Manual annotation") + 
  theme(
  axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
  axis.text.y = element_text(angle = 45, hjust = 1, size = 8),
  axis.title.x = element_text(size = 10),
  axis.title.y = element_text(size = 10),
  title = element_text(size = 10, face = "bold"),
  legend.text = element_text(size = 9),
  legend.title = element_text(size = 9),
  legend.key.size = unit(0.4, "cm")
  )
p2 <- plot_cluster_comp(int_obj, "pig_name", "manual_anno") +
  labs(title = "Cluster composition:\npig", x = "Grouping variable", y = "Manual annotation") + 
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
    axis.text.y = element_text(angle = 45, hjust = 1, size = 8),
    axis.title.x = element_text(size = 10),
    axis.title.y = element_text(size = 10),
    title = element_text(size = 10, face = "bold"),
    legend.text = element_text(size = 9),
    legend.title = element_text(size = 9),
    legend.key.size = unit(0.4, "cm")
  )
p3 <- plot_cluster_comp(int_obj, "graft_update", "manual_anno")+
  labs(title = "Cluster composition:\ngraft", x = "Grouping variable", y = "Manual annotation") + 
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
    axis.text.y = element_text(angle = 45, hjust = 1, size = 8),
    axis.title.x = element_text(size = 10),
    axis.title.y = element_text(size = 10),
    title = element_text(size = 10, face = "bold"),
    legend.text = element_text(size = 9),
    legend.title = element_text(size = 9),
    legend.key.size = unit(0.4, "cm")
  )
p1 | p2 | p3
#`plots/cluster_composition_heatmaps.png`


#-------------------------------------------------------------------------------
# DotPlot loop for ELM chatgpt generated markers (R list) over pig data
#-------------------------------------------------------------------------------
# Ask ELM UOE chatgpt for markers of the following celltypes eg. EC endothelial cell etc:
elm_markers <- list(
    EC = c("PECAM1", "VWF", "KDR", "EMCN", "FLT1", "ESAM", "CDH5", "CLDN5", "PTPRB", "EGFL7"),
    
    FIB = c("COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "PDGFRA", "DPT", "THY1", "COL5A1", "FBLN1"),
    
    SMC = c("ACTA2", "TAGLN", "MYH11", "MYLK", "CNN1", "DES", "TPM2", "CALD1", "ACTG2", "SMTN"),
    
    PC = c("RGS5", "CSPG4", "PDGFRB", "MCAM", "NOTCH3", "KCNJ8", "ABCC9", "CD248", "PEAR1"),
    
    MAC = c("CD68", "CSF1R", "CD163", "LYZ", "TYROBP", "FCER1G", "AIF1", "CTSB", "SPI1", "LILRB1"),
    
    TNK = c("PTPRC", "CD3D", "CD3E", "TRAC", "IL7R", "LTB", "NKG7", "KLRD1", "HCST", "SKAP1"),
    
    NEU = c("S100A8", "S100A9", "FCGR3B", "CSF3R", "CXCR2", "MMP9", "FPR1", "MNDA", "TYMP", "C5AR1"),
    
    LEC = c("PROX1", "PDPN", "FLT4", "LYVE1", "CCL21", "PECAM1", "CLDN5", "EMCN", "CDH5"),
    
    MON = c("LYZ", "S100A8", "S100A9", "CTSS", "FCN1", "TYMP", "SAT1", "CSF3R", "MNDA", "FCER1G"),
    
    MAS = c("KIT", "TPSB2", "TPSAB1", "CPA3", "MS4A2", "HDC", "GATA2", "HPGDS", "RGS13", "ENOX2"),
    
    SCH = c("PLP1", "MPZ", "SOX10", "S100B", "NGFR", "CDH19", "PMP22", "GFRA3", "ERBB3", "MAL"),
    
    BC = c("CD79A", "CD79B", "MS4A1", "CD37", "HVCN1", "BANK1", "PAX5", "BLNK", "FCRL1", "CD22")
)

elm_markers_unique <- unique(unlist(elm_markers, use.names = FALSE))

DotPlot(int_obj, 
        features = elm_markers_unique) + 
  labs(x = "ELM UOE chatgpt Features", y = "Manual annotation", title = paste0("Manual clusters\nvs ELM AI")) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 9, face = "italic"),
    axis.text.y = element_text(size = 9, face = "italic"),
    axis.title.x = element_text(size = 10, face = "bold"),
    axis.title.y = element_text(size = 10, face = "bold"),
    plot.title = element_text(size = 12),
    legend.text = element_text(size = 7),
    legend.title = element_text(size = 7),
    legend.key.size = unit(0.3, "cm")
  ) +
  coord_fixed(ratio = 1)
#`plots/ELM_chatgpt_markers_dotplot.png`