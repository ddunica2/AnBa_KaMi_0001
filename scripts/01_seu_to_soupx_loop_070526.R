# Point to correct .libPaths()
.libPaths("/gpfs/igmmfs01/eddie/ddunica2-proj/donncha_conda_envs/seurat_env/lib/R/library")

# load libs
library(Seurat)
library(SoupX)
library(DropletUtils)
library(ggplot2)
library(knitr)
library(qs)
library(DoubletFinder)

# Session qsub settings 
#$ -pe sharedmem 20
#$ -l h_rt=48:00:00
#$ -l h_rss=16G


# Load functions
source("scripts/functions_pig_bespoke.R")

# Samples were run in batches!

# Note: Sample `SVG15_D3_SVCAd` failed at autoContEst consistently.
# Decided to estimate rho from mean rho of three other SVCAd samples
# Three rho came from SVG13,14,16 D3 SVCAd
# rho_manual <- mean(0.177, 0.033, 0.208)
# soup.channel <- setContaminationFraction(soup.channel, rho_manual)
# corrected_counts <- adjustCounts(soup.channel, roundToInt = T)

# Read in seurat object lists of filtered and raw data
# e.g. Data for pig `jarlsberg` 
seurat_list <- qread("data/jarlsberg_seurat_subset_list.qs")
seurat_raw_list <- qread("data/jarlsberg_seurat_raw_subset_list.qs")

# Note: soupX was initially failing due to autoContEst errors.
# Adding pre-soupX QCmetrics/filter fixed this.

raw_counts_backup_list <- list()

seurat_output <- list()

for(nm in names(seurat_list)){
	  
	  message(paste0("GetAssayData...", nm))
    seu <- seurat_list[[nm]]
    seu <- QCmetrics(seu)
    seu <- QCfilter(seu)
    seu_raw <- seurat_raw_list[[nm]]
    
    filt.matrix <- GetAssayData(seu, layer = "counts")
    raw.matrix <- GetAssayData(seu_raw, layer = "counts")
      
    message(paste0("Populating backup counts", nm))
    raw_counts_backup_list[[nm]] <- filt.matrix
        
    # Account for differences in genes in raw vs filt
    common.genes <- intersect(rownames(raw.matrix), rownames(filt.matrix))
    raw.matrix <- raw.matrix[common.genes, ]
    filt.matrix <- filt.matrix[common.genes, ]
	    
	  # Check overlap
	  all(rownames(filt.matrix) %in% rownames(raw.matrix))
	  stopifnot(identical(rownames(raw.matrix), rownames(filt.matrix)))
	      
	  # temp object for clustering
	  message(paste0("CreateSeuratObject...", nm))
	  srat <- CreateSeuratObject(counts = filt.matrix)
	        
	  options(future.globals.maxSize = 2 * 1024^3)
	        
	  message(paste0("Seurat std workflow...", nm))
		message(paste0("Seurat SCTransform...", nm))
		srat <- SCTransform(srat, verbose = T)
		message(paste0("Seurat RunPCA...", nm))
		srat <- RunPCA(srat, verbose = T)
		message(paste0("Seurat RunUMAP...", nm))
		srat <- RunUMAP(srat, dims = 1:30, verbose = T)
		message(paste0("Seurat FindNeighbours...", nm))
		srat <- FindNeighbors(srat, dims = 1:30, verbose = T)
 	        message(paste0("Seurat FindClusters...", nm))
		srat <- FindClusters(srat, verbose = T)
			    
		message(paste0("SoupChannel...", nm))
		meta <- srat@meta.data
		umap <- srat@reductions$umap@cell.embeddings
			      
		soup.channel <- SoupChannel(raw.matrix, filt.matrix)
			        
		soup.channel <- setClusters(soup.channel, setNames(meta$seurat_clusters, rownames(meta)))
		soup.channel <- setDR(soup.channel, umap)
				  
		message(paste0("Plotting rho...", nm))
		png(filename = file.path("plots", paste0(nm, "_soupx_rho.png")),
		width = 1600, height = 1200, res = 300)
				    
	soup.channel <- autoEstCont(soup.channel)
				    
	dev.off()
				      
	message(paste0("Finalising...", nm))
	adj.matrix <- adjustCounts(soup.channel, roundToInt = T)
				        
	adj.matrix <- adj.matrix[rownames(seu), , drop = FALSE]
				        
	seu_corrected <- CreateSeuratObject(counts = adj.matrix, meta.data = seu@meta.data)
	seurat_output[[nm]] <- seu_corrected
}

qsave(seurat_output, "data/jarlsberg_seurat_subset_list_soupx.qs")
qsave(raw_counts_backup_list, "data/jarlsberg_raw_counts_backup_subset_list.qs")
