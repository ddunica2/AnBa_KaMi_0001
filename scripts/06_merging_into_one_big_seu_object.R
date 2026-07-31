# goal: to merge seu object lists into single seu objects


# libPath
.libPaths("/gpfs/igmmfs01/eddie/ddunica2-proj/donncha_conda_envs/seurat_env/lib/R/library")

# libraries
source("scripts/libraries_with_helper_function.R")

# Read in files

input_files <- list.files(path = "data", pattern = "seurat_subset_list_soupx_scrublet_tidied.qs")

i <- as.integer(Sys.getenv("SGE_TASK_ID"))

stopifnot(i >= 1, i <= length(input_files))

infile <- input_files[i]

y <- qread(file.path("data", infile))

combined <- merge(x = y[[1]], y = y[-1])

outfile <- sub("\\.qs$", "_merged.qs", infile)

qsave(combined, file.path("data", outfile))
