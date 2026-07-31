# Point to correct .libPaths()
.libPaths("/gpfs/igmmfs01/eddie/ddunica2-proj/donncha_conda_envs/seurat_env/lib/R/library")

# Load libraries
library(Seurat)
library(readr)
library(qs)


# Point to directory where scrublet .csv outputs reside e.g. Modified for the topups
scrublet_dir <- "/exports/cmvm/eddie/sbms/groups/bhf-bio-core/AnBa_KaMi_0001/scanpy_scrublet_outputs/June_2026_TopUps/"

# Point to where the soupx correct seurat object list reside. e.g. Points to topup sample
soupx_list <- list.files(path = "data", pattern = "^topups.*_soupx\\.qs$", full.names = T)

# Create nested loop: cycles through suerat object lists(eg in this case, just one the topup....)
# followed by nesting cycling through each seurat object per list
for(sl in soupx_list) {
  
  seurat_list <- qread(sl)
  
  for (nm in names(seurat_list)) {
  csv_path <- file.path(scrublet_dir, nm, "tables", paste0(nm, "_scrublet_per_cell.csv"))
  
  if (!file.exists(csv_path)) {
    message("Missing CSV for: ", nm)
    next
  }
  
  scr <- read_csv(csv_path, show_col_types = FALSE)
  scr <- as.data.frame(scr)
  
  rownames(scr) <- scr$barcode
  scr$barcode <- NULL
  
  scr_sub <- scr[colnames(seurat_list[[nm]]), c("doublet_score", "predicted_doublet"), drop = FALSE]
  
  colnames(scr_sub) <- c("scrublet_doublet_score", "scrublet_predicted_doublet")
  
  seurat_list[[nm]] <- AddMetaData(seurat_list[[nm]], metadata = scr_sub)
  
  message("Added scrublet metadata to: ", nm)
  }
  
  out_file <- sub("_soupx\\.qs$", "_soupx_scrublet.qs", sl)
  qsave(seurat_list, out_file)
  
  message("Saved: ", out_file)
}
