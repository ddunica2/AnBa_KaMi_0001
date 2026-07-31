# QC on all samples

# pre soupx, pre scrublet

# Challenge. Some `files` are duplicated due to topups. As topups....qs last
# in `files` vector, we can retain last occurence

# set .libPaths()
.libPaths("/gpfs/igmmfs01/eddie/ddunica2-proj/donncha_conda_envs/seurat_env/lib/R/library")

# load libraries
source("scripts/libraries_with_helper_function.R")

# load functions
source("scripts/functions_pig_bespoke.R")

# Point to files of unprocessed, post-cellranger seurat objects
# Note, there will be duplicates in the topups. Useful for comparsion run_no_topup
# vs run_with_topup

files <- sort(list.files("data", pattern = "at_subset_list\\.qs|_[12]_subset_list\\.qs", full.names = TRUE, recursive = TRUE))

#
pig_mt_genes <- c(
    "ATP6", "ATP8", "COX1", "COX2", "COX3", 
    "CYTB", "ND2", "ND3", "ND4", "ND5", "ND6"
)

pig_mt_genes  <- paste(pig_mt_genes, collapse = "|")

dir.create("plots/qc/pre_qc", recursive = TRUE)
dir.create("plots/qc/post_qc", recursive = TRUE)

#-------------------------------------------------------------------------------
# Calcs %MT, plots nFeat,nCoun,%MT before and after QC
#-------------------------------------------------------------------------------
for (f in files) {
    seu_list <- qread(f)
    
    for (sample in names(seu_list)) {
        message(paste0("PercentageFeatureSet: ", sample))
        obj <- seu_list[[sample]]
        obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = pig_mt_genes)

        # Pre-QC VlnPlot
        message(paste0("Pre-QC VlnPlot: ", sample))

        med_nFeature <- median(obj$nFeature_RNA, na.rm = TRUE)
        med_nCount   <- median(obj$nCount_RNA, na.rm = TRUE)
        med_percent  <- median(obj$percent.mt, na.rm = TRUE)

        med_lab <- paste0(
            "Medians\n",
            "nFeature_RNA: ", round(med_nFeature, 1), "\n",
            "nCount_RNA: ", round(med_nCount, 1), "\n",
            "percent.mt: ", round(med_percent, 2)
        )

    p <- VlnPlot(
        obj, 
        features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), 
        ncol = 3, 
        layer = "counts", 
        pt.size = 0.1, 
        cols = "steelblue4",
        alpha = 0.3
        ) +
        
        patchwork::plot_annotation(
        title = paste0("Pre-QC ", sample),
        caption = med_lab
        ) & theme(
            plot.caption = element_text(
            hjust = 1,
            vjust = 1,
            size = 12,
            face = "plain"
        ),
    
        plot.title = element_text(
        hjust = 0.5,
        size = 14,
        face = "bold"
    )
)

png(
    filename = paste0("plots/qc/pre_qc/", sample, "_preQC_vlnplot.png"),
    width = 1200,
    height = 800
)
print(p)
dev.off()


# Perform QCsteps 
message(paste0("QCmetrics: ", sample))
obj <- QCmetrics(obj)
        
message(paste0("QCfilter: ", sample))
obj <- QCfilter(obj)
        
seu_list[[sample]] <- obj  

# Post-QC VlnPlot
message(paste0("Post-QC VlnPlot: ", sample))

med_nFeature <- median(obj$nFeature_RNA, na.rm = TRUE)
med_nCount   <- median(obj$nCount_RNA, na.rm = TRUE)
med_percent  <- median(obj$percent.mt, na.rm = TRUE)

med_lab <- paste0(
    "Medians\n",
    "nFeature_RNA: ", round(med_nFeature, 1), "\n",
    "nCount_RNA: ", round(med_nCount, 1), "\n",
    "percent.mt: ", round(med_percent, 2)
)

p <- VlnPlot(
    obj, 
    features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), 
    ncol = 3, 
    layer = "counts", 
    pt.size = 0.1, 
    cols = "grey60",
    alpha = 0.3
) +
    
    patchwork::plot_annotation(
        title = paste0("Post-QC ", sample),
        caption = med_lab
    ) & theme(
        plot.caption = element_text(
            hjust = 1,
            vjust = 1,
            size = 12,
            face = "plain"
        ),
        
        plot.title = element_text(
            hjust = 0.5,
            size = 14,
            face = "bold"
        )
    )

png(
    filename = paste0("plots/qc/post_qc/", sample, "_postQC_vlnplot.png"),
    width = 1200,
    height = 800
)
print(p)
dev.off()

    }
}
#-------------------------------------------------------------------------------

#-------------------------------------------------------------------------------
# Post-QC plots of FeatureScatters
#-------------------------------------------------------------------------------
dir.create("plots/qc/featureScatter/pre_soupX_scrublet", recursive = TRUE)

for (f in files) {
    seu_list <- qread(f)
    
    for (sample in names(seu_list)) {
        message(paste0("PercentageFeatureSet: ", sample))
        obj <- seu_list[[sample]]
        obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = pig_mt_genes)
        
        # Perform QCsteps 
        message(paste0("QCmetrics: ", sample))
        obj <- QCmetrics(obj)
        
        message(paste0("QCfilter: ", sample))
        obj <- QCfilter(obj)
        
        seu_list[[sample]] <- obj  
        
        # Title hides, plot.cor. Do it manually
        r1 <- cor(obj$nCount_RNA, obj$percent.mt, use = "complete.obs")
        r2 <- cor(obj$nCount_RNA, obj$nFeature_RNA, use = "complete.obs")
        
        p1 <- FeatureScatter(
            obj,
            feature1 = "nCount_RNA",
            feature2 = "percent.mt",
            cols = "steelblue4",
            smooth = TRUE,
            plot.cor = TRUE
        ) +
            ggtitle(paste0("FeatureScatter - Count v %MT: ", sample)) +
            annotate(
                "text",
                x = Inf, y = Inf,
                label = paste0("r = ", round(r1, 2)),
                hjust = 1.1, vjust = 1.5,
                size = 5
            ) +
            theme(
                plot.title = element_text(
                    hjust = 0.5,
                    size = 14,
                    face = "bold"
                )
            )
        
        p2 <- FeatureScatter(
            obj,
            feature1 = "nCount_RNA",
            feature2 = "nFeature_RNA",
            cols = "steelblue4",
            smooth = TRUE,
            plot.cor = TRUE
        ) +
            ggtitle(paste0("FeatureScatter - Count v Feature: ", sample)) +
            annotate(
                "text",
                x = Inf, y = Inf,
                label = paste0("r = ", round(r2, 2)),
                hjust = 1.1, vjust = 1.5,
                size = 5
            ) +
            theme(
                plot.title = element_text(
                    hjust = 0.5,
                    size = 14,
                    face = "bold"
                )
            )
        
        p3 <- p1 + p2 
        
        png(
            filename = paste0("plots/qc/featureScatter/pre_soupX_scrublet/", sample, "_featureScatters.png"),
            width = 1200,
            height = 800
        )
        print(p3)
        dev.off()
    }
}
#-------------------------------------------------------------------------------
# Create pre-QC summaries
dir.create("tables/raw_qc/", recursive = TRUE)

for (f in files) {
    seu_list <- qread(f)

    qc_summary <- lapply(names(seu_list), function(sample) {
        
        message(paste0("PercentageFeatureSet: ", sample))
        obj <- seu_list[[sample]]
        obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = pig_mt_genes)
        meta <- obj[[]]
        
        message(paste("Making dataframe", sample))
        data.frame(
            sample_id = sample,
            n_cells = ncol(obj),
            n_genes = nrow(obj),
            median_nFeature_RNA = median(meta$nFeature_RNA, na.rm = TRUE),
            median_nCount_RNA = median(meta$nCount_RNA, na.rm = TRUE),
            median_percent_mt = median(meta$percent.mt, na.rm = TRUE),
            mean_percent_mt = mean(meta$percent.mt, na.rm = TRUE)
        )
    }
    ) |>
    bind_rows()

    write.csv(
            qc_summary,
            paste0("tables/raw_qc/", 
                   sub("\\.qs$", "", basename(f)), 
                   "_raw_prefilter_qc_summary.csv"),
            row.names = FALSE
    )

}

# Create post-QC summaries
dir.create("tables/post_qc/", recursive = TRUE)

for (f in files) {
    seu_list <- qread(f)
    
    qc_summary <- lapply(names(seu_list), function(sample) {
        
        message(paste0("PercentageFeatureSet: ", sample))
        obj <- seu_list[[sample]]
        obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = pig_mt_genes)
        
        message(paste0("QCmetrics: ", sample))
        obj <- QCmetrics(obj)
        
        message(paste0("QCfilter: ", sample))
        obj <- QCfilter(obj)
        
        meta <- obj[[]]
        
        message(paste("Making dataframe", sample))
        data.frame(
            sample_id = sample,
            n_cells = ncol(obj),
            n_genes = nrow(obj),
            median_nFeature_RNA = median(meta$nFeature_RNA, na.rm = TRUE),
            median_nCount_RNA = median(meta$nCount_RNA, na.rm = TRUE),
            median_percent_mt = median(meta$percent.mt, na.rm = TRUE),
            mean_percent_mt = mean(meta$percent.mt, na.rm = TRUE)
        )
    }
    ) |>
        bind_rows()
    
    write.csv(
        qc_summary,
        paste0("tables/post_qc/", 
               sub("\\.qs$", "", basename(f)), 
               "_post_filter_qc_summary.csv"),
        row.names = FALSE
    )
    
}