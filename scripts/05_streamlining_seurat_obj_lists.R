# Goal: reduce memory footprint of preprocessed suerat object lists

# Things to deal with:

# 1. doublets not yet filtered
# 2. Add metadata column with prefix seuObj name on barcode (in case barcode overlap
# between samples)
# 3. Keep only the metadata columns you really want
# 4. Optionally factorize repeated character columns


# Point to correct seurat_env libPath
.libPaths("/gpfs/igmmfs01/eddie/ddunica2-proj/donncha_conda_envs/seurat_env/lib/R/library")

# Load libraries
source("scripts/libraries_with_helper_function.R")

# Read in list of ......soupx_scrublet.qs compressed seurat object lists 
input_files <- list.files(path = "data", pattern = "_soupx_scrublet\\.qs")

# Set TASK_ID per soupx_scrublet.qs compressed object
i <- as.integer(Sys.getenv("SGE_TASK_ID"))

# Check if i makes sense
stopifnot(i >= 1, i <= length(input_files))

# Create infile
infile <- input_files[i]

# Read in infile
y <- qread(file.path("data", infile))

# *IF* doublets TRUE remain, they need to be filtered out.
for(nm in names(y)){print(nm); print(head(y[[nm]]@meta.data)); print(table(y[[nm]]@meta.data$scrublet_predicted_doublet))}

# Filters out doublets, prepends cell names with sample_id
for (nm in names(y)) {
    
    message(paste0("Processing ", nm))
    
    obj <- y[[nm]]
    
    obj <- subset(obj, subset = scrublet_predicted_doublet == FALSE)

    obj <- RenameCells(obj, add.cell.id = nm)
    
    obj@meta.data <- obj@meta.data[, !(colnames(obj@meta.data) %in% c(
								      "sample_id", 
								      "graft_orig", 
								      "graft_update", 
								      "scrublet_predicted_doublet")), 
								      drop = FALSE] 
    
   y[[nm]] <- obj
}

# Create and save tidied outfiles
outfile <- sub("\\.qs$", "_tidied.qs", infile)
qsave(y, file.path("data",outfile))