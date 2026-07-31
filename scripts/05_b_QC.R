# 05_b_QC.R

# QC on all samples. In contrast to `00_b_QC.R`, seurat objects have been soupx
# corrected, scrublet estimated and QC'd.

# set .libPaths()
.libPaths("/gpfs/igmmfs01/eddie/ddunica2-proj/donncha_conda_envs/seurat_env/lib/R/library")

# load libraries
source("scripts/libraries_with_helper_function.R")

# load functions
source("scripts/functions_pig_bespoke.R")

# Point to files of processed, post-cellranger/soupx/scrublet/qc seurat objects
# Note, there will be duplicates in the topups. Useful for comparsion run_no_topup
# vs run_with_topup

# files <- sort(list.files("data", pattern = "_scrublet_tidied.qs", full.names = TRUE, recursive = TRUE))

files <- sort(list.files("data", pattern = "_subset_list_soupx_scrublet_tidied.qs", full.names = TRUE, recursive = TRUE))


for (f in files) {
    
    print(basename(f)) 
    
    myFile <- qread(f)
     
     for (s in names(myFile)) {
         print(s)
         print(ncol(myFile[[s]]))
         }
     }

#
dir.create("plots/qc/post_qc_soupx_scrublet", recursive = TRUE)

for (f in files) {
    seu_list <- qread(f)
    
    for (sample in names(seu_list)) {

        obj <- seu_list[[sample]]

        # Pre-QC VlnPlot
        message(paste0("post_qc_soupx_scrublet VlnPlot: ", sample))
        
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
                title = paste0("Post-QC/soupX/scrublet ", sample),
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
            filename = paste0("plots/qc/post_qc_soupx_scrublet/", sample, "_postQC_soupX_scrublet_vlnplot.png"),
            width = 1200,
            height = 800
        )
        print(p)
        dev.off()
        
    }
}

#-------------------------------------------------------------------------------
# Post-QC plots of FeatureScatters
#-------------------------------------------------------------------------------
dir.create("plots/qc/featureScatter/post_qc_soupX_scrublet", recursive = TRUE)

for (f in files) {
    seu_list <- qread(f)
    
    for (sample in names(seu_list)) {
        
        obj <- seu_list[[sample]]
        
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
            ggtitle(paste0("FeatureScatter - post-QC/soupX/scrublet - \nCount v %MT: ", sample)) +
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
            ggtitle(paste0("FeatureScatter - post-QC/soupX/scrublet - \nCount v Feature: ", sample)) +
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
            filename = paste0("plots/qc/featureScatter/post_qc_soupX_scrublet/", sample, "_featureScatters.png"),
            width = 1200,
            height = 800
        )
        print(p3)
        dev.off()
    }
}

# Create post-QC/soupX/scrublet summaries
dir.create("tables/post_qc_soupX_scrublet/", recursive = TRUE)

for (f in files) {
    seu_list <- qread(f)
    
    qc_summary <- lapply(names(seu_list), function(sample) {
        
        obj <- seu_list[[sample]]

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
        paste0("tables/post_qc_soupX_scrublet/", 
               sub("\\.qs$", "", basename(f)), 
               "_post_filter_qc_soupX_scrublet_summary.csv"),
        row.names = FALSE
    )
    
}

#-------------------------------------------------------------------------------
# Pre and post-doublet filtering table per sample
#-------------------------------------------------------------------------------

# Pre-scrublet files
pre_files <- sort(list.files("data", pattern = "_subset_list_soupx_scrublet.qs", full.names = TRUE, recursive = TRUE))

# Post-scrublet filtered files
post_files <- sort(list.files("data", pattern = "_subset_list_soupx_scrublet_tidied.qs", full.names = TRUE, recursive = TRUE))

# extract counts helper
get_counts <- function(files, phase) {
    do.call(rbind, lapply(files, function(f) {
        message(paste0("Reading", f))
        seuOb <- qread(f)
        message("Making seuObj dataframe...")
        data.frame(
            sample = names(seuOb),
            pig_number = sapply(seuOb, function(x)
                x@meta.data$pig_number[1]),
            n_cells = sapply(seuOb, ncol),
            phase = phase,
            file = basename(f),
            stringsAsFactors = FALSE
        )
    }))
}

pre_tbl  <- get_counts(pre_files, phase = "pre")
post_tbl <- get_counts(post_files, phase = "post")

# Mark which samples are from a "topup" file
is_topup_file <- function(file) grepl("topup", file, ignore.case = TRUE) 

pre_tbl$is_topup  <- is_topup_file(pre_tbl$file)
post_tbl$is_topup  <- is_topup_file(post_tbl$file)

# Keep the topups, not the older duplicates
keep_topups <- function(tbl) {
    tbl <- tbl[order(tbl$is_topup, decreasing = TRUE), ]
    tbl <- tbl[!duplicated(tbl$sample), ]
    rownames(tbl) <- tbl$sample
    tbl
}

pre_tbl  <- keep_topups(pre_tbl)
post_tbl <- keep_topups(post_tbl)



# Merge tables
all_tbl <- merge(
    pre_tbl[ , c("sample",  "pig_number", "n_cells")], 
    post_tbl[ , c("sample", "n_cells")], 
    by = "sample", 
    suffixes = c("_pre", "_post"),
    all = TRUE
)

# Replace NA with 0 or appropriate missing value if needed:
all_tbl$n_cells_pre[is.na(all_tbl$n_cells_pre)] <- NA
all_tbl$n_cells_post[is.na(all_tbl$n_cells_post)] <- NA

# Calculate difference and percent remaining
all_tbl$lost <- all_tbl$n_cells_pre - all_tbl$n_cells_post
all_tbl$percent_retained <- round(100 * all_tbl$n_cells_post / all_tbl$n_cells_pre, 2)

# Tidy by sample name
all_tbl <- all_tbl[order(all_tbl$sample), ]

# View or write to .csv
print(all_tbl)
write.csv(all_tbl, "tables/nuclei_counts_pre_post_scrublet.csv", row.names = FALSE)
#-------------------------------------------------------------------------------