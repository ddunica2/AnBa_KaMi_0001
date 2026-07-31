# Point to correct .libPaths()
.libPaths("/gpfs/igmmfs01/eddie/ddunica2-proj/donncha_conda_envs/seurat_env/lib/R/library")

# load libs
library(qs)
library(Seurat)
library(readr)
library(patchwork)
library(glmGamPoi)
library(scCustomize)
library(Azimuth)
library(SeuratData)
library(reshape2)
library(ggplot2)
library(dplyr)
library(DESeq2)
library(apeglm)
library(AnnotationDbi)
library(org.Hs.eg.db)
library(clusterProfiler)
library(fgsea)
library(BiocParallel)
library(readr)
library(SoupX)
library(DropletUtils)
library(DoubletFinder)

#-------------------------------------------------------------------------------
# Read in metadata
#-------------------------------------------------------------------------------
metadata <- read_csv(
		       file.path(
				     "metadata", 
				         "pig_vgf_snRNAseq_metadata_run_info_topup.csv"
				       ),
		       show_col_types = FALSE
		       )

# e.g. `samples_to_use`. Did them in batches. This is for batch `pigs_extra_2`
samples_to_use <- c("2","18","28","32","43","64","73","100") # pigs_extra_2
metadata_subset <- metadata[metadata$`Sample code` %in% samples_to_use, ]

#-------------------------------------------------------------------------------
# Read in all filtered samples as a list
# e.g. This example was for the top-up samples
#-------------------------------------------------------------------------------
seurat_list <- lapply(seq_len(nrow(metadata_subset)), function(i) {
			      s <- metadata_subset[i, ]	  
			      print(c("Reading in sample code...", s$`Sample code`))
			      data <- Read10X_h5(
						 file.path(paste0("cellranger9/June_2026_TopUps/cellranger9_CombinedRuns_", s$`Sample code`), "filtered_feature_bc_matrix.h5"
						 )
			      )
			      message("Creating seu obj")
			      seu <- CreateSeuratObject(
							counts = data,
							project = s$`Pig number`
			      )
			      message("Adding metadata")
			      # Add metadata
			      seu$sequencing_date <- s$sequencing_date
			      seu$sample_id <- s$`Sample code`
			      seu$pig_number <- s$`Pig number`
			      seu$pig_name <- s$`Pig name`
			      seu$timepoint <- s$Timepoint
			      seu$graft_orig <- s$`Graft region original`
			      seu$graft_update <- s$`Graft region updated`
			      seu$final_id <- s$`Final ID`
			      return(seu)
		       }
)

# Assign names of list elements as sample_id
names(seurat_list) <- metadata_subset$`Final ID`

# Save the suerat object list. e.g. This output was for the topup samples
qsave(seurat_list, "data/topups_090626_seurat_subset_list.qs")

#-------------------------------------------------------------------------------
# Read in all raw samples as a list
# e.g. This example was for the top-up samples
#-------------------------------------------------------------------------------
seurat_raw_list <- lapply(seq_len(nrow(metadata_subset)), function(i) {
				  s <- metadata_subset[i, ]
				  print(c("Reading in sample code...", s$`Sample code`))
				  data <- Read10X_h5(
						     file.path(paste0("cellranger9/June_2026_TopUps/cellranger9_CombinedRuns_", s$`Sample code`), "raw_feature_bc_matrix.h5"
							       )
						     )
				  message("Creating seu obj")
				  seu <- CreateSeuratObject(
							    counts = data,
							     project = s$`Pig number`
							    )
				  message("Adding metadata")
				  # Add metadata
				  seu$sequencing_date <- s$sequencing_date
				  seu$sample_id <- s$`Sample code`
				  seu$pig_number <- s$`Pig number`
				  seu$pig_name <- s$`Pig name`
				  seu$timepoint <- s$Timepoint
				  seu$graft_orig <- s$`Graft region original`
				  seu$graft_update <- s$`Graft region updated`
				  seu$final_id <- s$`Final ID`
				  return(seu)
}
)

# Assign names of list elements as sample_id
names(seurat_raw_list) <- metadata_subset$`Final ID`

# Save the suerat object list. e.g. This output was for the raw topup samples
qsave(seurat_raw_list, "data/topups_090626_raw_subset_list.qs")
