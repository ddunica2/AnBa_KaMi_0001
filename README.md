## Project AnBa_KaMi_0001: Single nuclear RNA sequencing - pig graft study

**Author:** Dr Donncha Dunican **Date:** 08-07-2026

## 1. Background

-   In autologous saphenous vein grafting of coronary arteries, patency rates at\
    1 year are 80%, dropping to 50% at 10 years. Saphenous vein is the most common\
    conduit used in over 2-million coronary and peripheral bypass operations performed\
    worldwide yearly.

-   Grafts require to arterialise via adaptive remodelling within the arterial\
    environment; yet simultaneous pathological remodelling also occurs, leading to\
    graft failure. There is no treatment, except for percutaneous interventions or\
    repeating bypass surgery, which is considered challenging and high risk.

-   Here, we will apply a multi-omics approach using single nuclear RNA sequencing\
    (snRNAseq) integrated with spatial transcriptomics (to be obtained at a later\
    date) for an unbiased approach to dissect the remodelling processes\
    longitudinally for the first time, creating critical new insights into how we\
    can then selectively target pathological remodelling.

-   We will validate the pig model *in vivo* and pair it with human graft analysis\
    to reliably translate our findings to the clinical setting.

Specific goals of this study :

1)  Perform extensive QC on snRNAseq data including: soupX ambient RNA counts\
    removal; doublet/multiplet/empty droplet flagging and removal; standard QC\
    metrics and filtering (nFeatures, nCounts, percent.mt).

2)  Perform SCTransform, integration and cell type annotation.

3)  Extract PT cells and determine cluster markers.

**Library preparation & sequencing**\

| Sample Library | Number | Barcode | Kit | Instrument |
|----------------|--------|---------|-----|------------|

To be confirmed by Katarina.

## 2. RNA-seq samples

A total of n = 103 pig samples were sequenced across 16 individual animals from various\
anatomical sources.

5x Graft sub-regions:

-   Saphenous vein (SV)

-   Right carotid artery (RCA)

-   Proximal carotid artery + saphenous vein junction (pCA_SV)

-   Saphenous vein + distal carotid artery junction (SV_CAd)

-   Mid-graft (Mid)

| Sample code | Pig number | Pig name | Timepoint | Graft region original | Graft region updated | Final ID |
|:----------|:----------|:----------|----------:|:----------|:----------|:----------|
| 1 | SVG02 | Brie | 7 | SV | SV | SVG02_D7_SV |
| 2 | SVG02 | Brie | 7 | RCA | RCA | SVG02_D7_RCA |
| 3 | SVG02 | Brie | 7 | pCA_SV | pCA_SV | SVG02_D7_pCASV |
| 4 | SVG02 | Brie | 7 | Mid adv | Mid adv | SVG02_D7_Mid_Adv |
| 5 | SVG02 | Brie | 7 | dSV_CAd | SV_CAd | SVG02_D7_SVCAd |
| 6 | SVG01 | Airedale | 28 | pCA_SV | pCA_SV | SVG01_D28_pCASV |
| 7 | SVG01 | Airedale | 28 | Mid adv | Mid adv | SVG01_D28_Mid_Adv |
| 8 | SVG01 | Airedale | 28 | SV_CAd | SV_CAd | SVG01_D28_SVCAd |
| 9 | SVG10 | Jarlsberg | 7 | SV | SV | SVG10_D7_SV |
| 10 | SVG10 | Jarlsberg | 7 | RCA | RCA | SVG10_D7_RCA |
| 11 | SVG10 | Jarlsberg | 7 | pCA_SV adv | pCA_SV adv | SVG10_D7_pCASV_Adv |
| 12 | SVG10 | Jarlsberg | 7 | pCA_SV lumen | pCA_SV lumen | SVG10_D7_pCASV_Lumen |
| 13 | SVG10 | Jarlsberg | 7 | Mid adv | Mid adv | SVG10_D7_Mid_Adv |
| 14 | SVG10 | Jarlsberg | 7 | Mid lumen | Mid lumen | SVG10_D7_Mid_Lumen |
| 15 | SVG10 | Jarlsberg | 7 | SV_CAd adv | SV_CAd adv | SVG10_D7_SVCAd_Adv |
| 16 | SVG10 | Jarlsberg | 7 | SV_CAd lumen | SV_CAd lumen | SVG10_D7_SVCAd_Lumen |
| 17 | SVG11 | Kasseri | 7 | SV | SV | SVG11_D7_SV |
| 18 | SVG11 | Kasseri | 7 | RCA | RCA | SVG11_D7_RCA |
| 19 | SVG11 | Kasseri | 7 | pCA_SV adv | pCA_SV adv | SVG11_D7_pCASV_Adv |
| 20 | SVG11 | Kasseri | 7 | pCA_SV lumen | pCA_SV lumen | SVG11_D7_pCASV_Lumen |
| 21 | SVG11 | Kasseri | 7 | Mid adv | Mid adv | SVG11_D7_Mid_Adv |
| 22 | SVG11 | Kasseri | 7 | Mid lumen | Mid lumen | SVG11_D7_Mid_Lumen |
| 23 | SVG11 | Kasseri | 7 | SV_CAd adv | SV_CAd adv | SVG11_D7_SVCAd_Adv |
| 24 | SVG11 | Kasseri | 7 | SV_CAd lumen | SV_CAd lumen | SVG11_D7_SVCAd_Lumen |
| 25 | SVG12 | Leerdamer | 7 | SV | SV | SVG12_D7_SV |
| 26 | SVG12 | Leerdamer | 7 | RCA | RCA | SVG12_D7_RCA |
| 27 | SVG12 | Leerdamer | 7 | pCA_SV adv | pCA_SV adv | SVG12_D7_pCASV_Adv |
| 28 | SVG12 | Leerdamer | 7 | pCA_SV lumen | pCA_SV lumen | SVG12_D7_pCASV_Lumen |
| 29 | SVG12 | Leerdamer | 7 | Mid adv | Mid adv | SVG12_D7_Mid_Adv |
| 30 | SVG12 | Leerdamer | 7 | Mid lumen | Mid lumen | SVG12_D7_Mid_Lumen |
| 31 | SVG12 | Leerdamer | 7 | SV_CAd adv | SV_CAd adv | SVG12_D7_SVCAd_Adv |
| 32 | SVG12 | Leerdamer | 7 | SV_CAd lumen | SV_CAd lumen | SVG12_D7_SVCAd_Lumen |
| 33 | SVG07 | Gouda | 28 | SV | SV | SVG07_D28_SV |
| 34 | SVG07 | Gouda | 28 | RCA | RCA | SVG07_D28_RCA |
| 35 | SVG07 | Gouda | 28 | pCA_SV adv | pCA_SV adv | SVG07_D28_pCASV_Adv |
| 36 | SVG07 | Gouda | 28 | pCA_SV lumen | pCA_SV lumen | SVG07_D28_pCASV_Lumen |
| 37 | SVG07 | Gouda | 28 | Mid adv | Mid adv | SVG07_D28_Mid_Adv |
| 38 | SVG07 | Gouda | 28 | Mid lumen | Mid lumen | SVG07_D28_Mid_Lumen |
| 39 | SVG07 | Gouda | 28 | SV_CAd adv | SV_CAd adv | SVG07_D28_SVCAd_Adv |
| 40 | SVG07 | Gouda | 28 | SV_CAd lumen | SV_CAd lumen | SVG07_D28_SVCAd_Lumen |
| 41 | SVG08 | Halloumi | 28 | SV | SV | SVG08_D28_SV |
| 42 | SVG08 | Halloumi | 28 | RCA | RCA | SVG08_D28_RCA |
| 43 | SVG08 | Halloumi | 28 | pCA_SV | pCA_SV | SVG08_D28_pCASV |
| 44 | SVG08 | Halloumi | 28 | Mid adv | Mid adv | SVG08_D28_Mid_Adv |
| 45 | SVG08 | Halloumi | 28 | Mid lumen | Mid lumen | SVG08_D28_Mid_Lumen |
| 46 | SVG08 | Halloumi | 28 | SV_CAd | SV_CAd | SVG08_D28_SVCAd |
| 47 | SVG09 | Ibores | 28 | SV | SV | SVG09_D28_SV |
| 48 | SVG09 | Ibores | 28 | RCA | RCA | SVG09_D28_RCA |
| 49 | SVG09 | Ibores | 28 | pCA_SV | pCA_SV | SVG09_D28_pCASV |
| 50 | SVG09 | Ibores | 28 | Mid adv | Mid adv | SVG09_D28_Mid_Adv |
| 51 | SVG09 | Ibores | 28 | Mid lumen | Mid lumen | SVG09_D28_Mid_Lumen |
| 52 | SVG09 | Ibores | 28 | SV_CAd | SV_CAd | SVG09_D28_SVCAd |
| 53 | SVG13 | Mozzarella | 3 | SV | SV | SVG13_D3_SV |
| 54 | SVG13 | Mozzarella | 3 | RCA | RCA | SVG13_D3_RCA |
| 55 | SVG13 | Mozzarella | 3 | pCA_SV | pCA_SV | SVG13_D3_pCASV |
| 56 | SVG13 | Mozzarella | 3 | Midgraft | Mid | SVG13_D3_Midgraft |
| 57 | SVG13 | Mozzarella | 3 | SV_CAd | SV_CAd | SVG13_D3_SVCAd |
| 58 | SVG14 | Neufchatel | 3 | SV | SV | SVG14_D3_SV |
| 59 | SVG14 | Neufchatel | 3 | RCA | RCA | SVG14_D3_RCA |
| 60 | SVG14 | Neufchatel | 3 | pCA_SV | pCA_SV | SVG14_D3_pCASV |
| 61 | SVG14 | Neufchatel | 3 | Midgraft | Mid | SVG14_D3_Midgraft |
| 62 | SVG14 | Neufchatel | 3 | SV_CAd | SV_CAd | SVG14_D3_SVCAd |
| 63 | SVG15 | Orla | 3 | SV | SV | SVG15_D3_SV |
| 64 | SVG15 | Orla | 3 | RCA | RCA | SVG15_D3_RCA |
| 65 | SVG15 | Orla | 3 | pCA_SV | pCA_SV | SVG15_D3_pCASV |
| 66 | SVG15 | Orla | 3 | Midgraft | Mid | SVG15_D3_Midgraft |
| 67 | SVG15 | Orla | 3 | SV_CAd | SV_CAd | SVG15_D3_SVCAd |
| 68 | SVG16 | Parmesan | 3 | SV | SV | SVG16_D3_SV |
| 69 | SVG16 | Parmesan | 3 | RCA | RCA | SVG16_D3_RCA |
| 70 | SVG16 | Parmesan | 3 | pCA_SV | pCA_SV | SVG16_D3_pCASV |
| 71 | SVG16 | Parmesan | 3 | Midgraft | Mid | SVG16_D3_Midgraft |
| 72 | SVG16 | Parmesan | 3 | SV_CAd | SV_CAd | SVG16_D3_SVCAd |
| 73 | SVG03 | Camembert | 84 | SV | SV | SVG03_D84_SV |
| 74 | SVG03 | Camembert | 84 | RCA | RCA | SVG03_D84_RCA |
| 75 | SVG03 | Camembert | 84 | pCA_SV | pCA_SV | SVG03_D84_pCASV |
| 76 | SVG03 | Camembert | 84 | Mid proximal | Mid proximal | SVG03_D84_MidProximal |
| 77 | SVG03 | Camembert | 84 | Mid distal | Mid distal | SVG03_D84_MidDistal |
| 78 | SVG03 | Camembert | 84 | SV_CAd adv | SV_CAd adv | SVG03_D84_SVCAdAdv |
| 79 | SVG03 | Camembert | 84 | SV_CAd lumen | SV_CAd lumen | SVG03_D84_SVCAdLumen |
| 80 | SVG04 | Dolcelatte | 84 | SV | SV | SVG04_D84_SV |
| 81 | SVG04 | Dolcelatte | 84 | RCA | RCA | SVG04_D84_RCA |
| 82 | SVG04 | Dolcelatte | 84 | pCA_SV | pCA_SV | SVG04_D84_pCASV |
| 83 | SVG04 | Dolcelatte | 84 | Mid proximal | Mid proximal | SVG04_D84_MidProximal |
| 84 | SVG04 | Dolcelatte | 84 | Mid distal | Mid distal | SVG04_D84_MidDistal |
| 85 | SVG04 | Dolcelatte | 84 | SV_CAd adv | SV_CAd adv | SVG04_D84_SVCAdAdv |
| 87 | SVG05 | Edam | 84 | SV | SV | SVG05_D84_SV |
| 88 | SVG05 | Edam | 84 | RCA | RCA | SVG05_D84_RCA |
| 89 | SVG05 | Edam | 84 | pCA_SV adv | pCA_SV adv | SVG05_D84_pCASVAdv |
| 90 | SVG05 | Edam | 84 | pCA_SV lumen | pCA_SV lumen | SVG05_D84_pCASVLumen |
| 91 | SVG05 | Edam | 84 | Mid adv | Mid adv | SVG05_D84_MidAdv |
| 92 | SVG05 | Edam | 84 | Mid lumen | Mid lumen | SVG05_D84_MidLumen |
| 93 | SVG05 | Edam | 84 | SV_CAd | SV_CAd | SVG05_D84_SVCAd |
| 94 | SVG06 | Feta | 84 | SV | SV | SVG06_D84_SV |
| 95 | SVG06 | Feta | 84 | RCA | RCA | SVG06_D84_RCA |
| 96 | SVG06 | Feta | 84 | pCA_SV | pCA_SV | SVG06_D84_pCASV |
| 97 | SVG06 | Feta | 84 | Mid proximal | Mid proximal | SVG06_D84_MidProximal |
| 98 | SVG06 | Feta | 84 | Mid distal | Mid distal | SVG06_D84_MidDistal |
| 99 | SVG06 | Feta | 84 | SV_CAd adv | SV_CAd adv | SVG06_D84_SVCAdAdv |
| 100 | SVG06 | Feta | 84 | SV_CAd lumen | SV_CAd lumen | SVG06_D84_SVCAdLumen |
| 35plus | SVG07 | Gouda | 28 | pCA_SV adv | pCA_SV adv | SVG07_D28_pCASV_Adv_rerun |
| 31plus32 | SVG12 | Leerdamer | 7 | SV_CAd adv+lumen | SV_CAd | SVG12_D7_SVCAd_rerun |
| 86plus | SVG04 | Dolcelatte | 84 | SV_CAd lumen | SV_CAd lumen | SVG04_D84_SVCAdLumen |

For each pig samples sequenced included:

1)  Individual pigs/animals: n = 16

2)  Four individual timepoints: 3, 7, 28, 84 (days)

3)  Fifteen individual sample isolates, from different animals; total counts per isolate type given:

| Graft region original | Count |
|:----------------------|------:|
| Mid adv               |     9 |
| Mid distal            |     3 |
| Mid lumen             |     9 |
| Mid proximal          |     3 |
| Midgraft              |     4 |
| RCA                   |    16 |
| SV                    |    16 |
| SV_CAd                |     8 |
| SV_CAd adv            |     7 |
| SV_CAd adv+lumen      |     1 |
| SV_CAd lumen          |     7 |
| dSV_CAd               |     1 |
| pCA_SV                |    11 |
| pCA_SV adv            |     6 |
| pCA_SV lumen          |     5 |

## 3. Analysis strategy

To analyse this data in the context of the deliverables (AnDe_KaMi_0001), and given\
the variables (e.g. scale of entire dataset) it was decided to begin with a pilot\
set of samples.

The samples chosen were day 3 saphenous vein and midgraft:

| Sample code | Pig number | Pig name | Timepoint | Graft region original | Graft region updated | Final ID |
|:----------|:----------|:----------|----------:|:----------|:----------|:----------|
| 56 | SVG13 | Mozzarella | 3 | Midgraft | Mid | SVG13_D3_Midgraft |
| 61 | SVG14 | Neufchatel | 3 | Midgraft | Mid | SVG14_D3_Midgraft |
| 66 | SVG15 | Orla | 3 | Midgraft | Mid | SVG15_D3_Midgraft |
| 71 | SVG16 | Parmesan | 3 | Midgraft | Mid | SVG16_D3_Midgraft |
| 53 | SVG13 | Mozzarella | 3 | SV | SV | SVG13_D3_SV |
| 58 | SVG14 | Neufchatel | 3 | SV | SV | SVG14_D3_SV |
| 63 | SVG15 | Orla | 3 | SV | SV | SVG15_D3_SV |
| 68 | SVG16 | Parmesan | 3 | SV | SV | SVG16_D3_SV |

Using the pilot dataset, code was generated to:

1)  correct RNA counts for ambient RNA contamination
2)  flag and remove doublets and multiplets
3)  carry out basic QC filtering
4)  SCTransform, runUMAP
5)  sample integration to mitigate non-biological batch/processing effects
6)  empirical testing various of integration variables to maximise cluster representations
7)  manual celltype annotation (published markers, Baker lab expertise, published datasets, UOE ELM llm)
8)  figure production (DotPlot, FeaturePlot, DimPlot, heatmap etc)

During the project, a number of top-up samples were added to the workflow:

| Sample code | Pig number | Pig name | Timepoint | Graft region original | Graft region updated | Final ID |
|:----------|:----------|:----------|----------:|:----------|:----------|:----------|
| 2 | SVG02 | Brie | 7 | RCA | RCA | SVG02_D7_RCA |
| 18 | SVG11 | Kasseri | 7 | RCA | RCA | SVG11_D7_RCA |
| 28 | SVG12 | Leerdamer | 7 | pCA_SV lumen | pCA_SV lumen | SVG12_D7_pCASV_Lumen |
| 32 | SVG12 | Leerdamer | 7 | SV_CAd lumen | SV_CAd lumen | SVG12_D7_SVCAd_Lumen |
| 43 | SVG08 | Halloumi | 28 | pCA_SV | pCA_SV | SVG08_D28_pCASV |
| 64 | SVG15 | Orla | 3 | RCA | RCA | SVG15_D3_RCA |
| 73 | SVG03 | Camembert | 84 | SV | SV | SVG03_D84_SV |
| 100 | SVG06 | Feta | 84 | SV_CAd lumen | SV_CAd lumen | SVG06_D84_SVCAdLumen |

These had to be integrated into the pipeline from the pipeline beginning. In\
addition, data had to be re-analysed in the context of missing batch metadata\
`Sequencing date` which was run from the beginning.

## 4. Deliverables

The deliverables include:

1)  Perform extensive QC on snRNAseq data including: soupX ambient RNA counts\
    removal; doublet/multiplet/empty droplet flagging and removal; standard QC\
    metrics and filtering (nFeatures, nCounts, percent.mt).

2)  Perform SCTransform, integration and cell type annotation on a sample subset.

3)  Integrate top-up samples into main dataset.

4)  Extend normalisation, integration and celltype annotation to all samples, using\
    sketch and BPCells

## 5. Analysis hardware / software

1.  FASTQ outputs from the MODEL?? instrument?? were mapped and counted using\
    CellRanger (v9.0.01 ? v10.0.0) on Eddie HPC (Rocky Linux 9.7 (Blue Onyx)) and/or\
    using the 10x Genomics Cloud platform.

    -   **Pipeline:** Cell Ranger Multi v9.0.1? Check with Matt
    -   **Library type:** ? Check with Katarina
    -   **Reference:** Sscrofa11.1

2.  Downstream tools were run using local machine RStudio (Windows 11) or on\
    the Eddie HPC (Sun Grid Engine)

## 6. Prepare R Project Directory

Create new project directory: /exports/cmvm/eddie/sbms/groups/bhf-bio-core/AnBa_KaMi_0001

This project was run using conda environments on the Eddie HPC, together with rstudio\
server to run the analysis on locahosts within a browser. See: `conda_env_yml/README.txt`\
for details.

## 7. Phase 1: pilot dataset list - R scripts running order

Conda environments were created to run R and python scripts. Shell scripts were\
written to run non-interactive SGE sessions with the appropriate environments\
loaded. To run Seurat (RStudio) see `scripts/run_rstudio_conda_qsub.sh` and to run\
scrublet (python) see `scripts/run_scrublet_array.sh`

### 7.1. Convert cellranger data to a seurat object list.

Use `00_cellranger_to_seu_obj.R` with the seurat_env conda environment in an RStudio\
server session. Reads selected pig vein graft snRNA-seq Cell Ranger outputs and creates\
per-sample Seurat objects for the specified sample batch. Samples were processed\
in batches to reduce memory footprints. Metadata from the run information table\
is added to each object, and both filtered and raw count matrices are saved as\
`.qs` Seurat object lists for downstream QC, SoupX/doublet detection, and integration.

Inputs (various):

-   sample_filtered_feature_bc_matrix.h5
-   sample_raw_feature_bc_matrix.h5

Outputs (various. \* e.g. pilot subset):

-   seurat_subset_list.qs\*
-   seurat_raw_subset_list.qs\*

Use `00_b_QC.R` with the seurat_env conda environment in an RStudio server session.\
This script performs per-sample QC on all pig snRNA-seq Seurat objects (pre and\
post SoupX/doublet removal). For each sample, generates violin plots of QC metrics\
(nFeature_RNA, nCount_RNA, percent.mt) and FeatureScatter plots before and after\
filtering, saving PNG images and summary tables. Handles duplicates/topups by\
retaining only the latest version of each sample. Outputs summary CSVs and figures\
for batch and downstream assessment.

Inputs (various):

-   `at_subset_list\\.qs\|\_[12]\_subset_list\\.qs (basically all seuObj lists post cellranger)`

Outputs (various):

-   post-cellranger pre-QC filtering VlnPlot (nFeature_RNA/nCount_RNA/percent.mt)
-   post-cellranger post-QC filtering VlnPlot (nFeature_RNA/nCount_RNA/percent.mt)
-   post-cellranger post-QC filtering featureScatters (Count v %MT/Count v Feature)
-   post-cellranger pre-QC filtering summary tables
-   post-cellranger post-QC filtering summary tables

### 7.2. Run soupX to correct seurat object counts for ambient RNA.

Use `01_seu_to_soupx_loop_070526.R` with the seurat_env conda environment in an RStudio\
server session. Initially, soupX code was tested on one sample using `seu_to_soupx.R`.\
This was then extended to run on all samples with `01_seu_to_soupx_loop_070526.R`\
which performs per-sample ambient RNA correction using SoupX on pig vein graft\
snRNA-seq Seurat objects. For each sample, filtered and raw Cell Ranger matrices\
are aligned, pre-SoupX QC/filtering is applied, temporary clustering/UMAP is generated\
for contamination estimation, corrected count matrices are saved as new Seurat objects,\
and original filtered counts are backed up for traceability.

This script was run in batches/troubleshooting blocks for different pig/sample\
groups where some samples required separate handling due to autoEstCont()/rho-plot\
failures.

Important: this script overwrites the non-corrected seurat object counts with\
soupX-corrected counts. The pre-existing raw uncorrected counts are stored as a\
raw counts list.

Inputs (various):

-   data/seurat_subset_list.qs
-   data/seurat_raw_subset_list.qs

Outputs (various):

-   data/seurat_subset_list_soupx_290526.qs
-   data/raw_counts_backup_subset_list_290526.qs

### 7.3. Estimate if nuclei represent doublets or multiplets using scrublet in python.

Use `02_run_scrublet_array.sh` with the scrublet_env conda environment - this calls\
and runs the python script `02_scrublet_array.py`. Runs per-sample Scanpy/Scrublet\
doublet detection for pig vein graft snRNA-seq Cell Ranger outputs. The script\
takes a single `Sample code` as a command-line argument, uses the metadata file\
to map it to the corresponding `Final ID`, reads the filtered 10x `.h5` matrix,\
applies basic pig-specific QC filtering, runs Scrublet, and saves per-cell doublet\
calls, QC summaries, doublet rate, diagnostic plots, and pre-/post-Scrublet `.h5ad`\
objects.

Inputs:

-   pig_vgf_snRNAseq_metadata.csv
-   filtered_feature_bc_matrix.h5 (various)
-   raw_feature_bc_matrix.h5 (various)

Output:

-   figures (various):

    -   umap_post_scrublet_sampleX.png
    -   umap_pre_scrublet_sampleX.png
    -   violin_sampleX_qc_violin.png

-   h5ad (various):

    -   adata_post_scrublet_sampleX.h5ad
    -   adata_pre_scrublet_sampleX.h5ad

-   table (various):

    -   sampleX_doublet_rate.txt
    -   sampleX_qc_summary.csv
    -   sampleX_scrublet_per_cell.csv

Designed for array-style HPC submission, with one sample processed per job.

### 7.4. Extract scrublet metrics from .csv files and append to seurat object list.

Use `03_scrublet_metric_to_seu_object_list.R` and `03_scrublet_metric_to_seu_object_list.sh`,\
with the seurat_env conda environment in an RStudio server session. This script\
adds Scrublet doublet-detection results back into SoupX-corrected Seurat object\
lists. For each `.qs` Seurat list, the script locates the matching per-sample\
Scrublet CSV output, aligns cells by barcode, adds `scrublet_doublet_score` and\
`scrublet_predicted_doublet` to Seurat metadata, and saves updated lists with a\
`_soupx_scrublet.qs` suffix.

The accompanying Grid Engine shell script runs this R script on the HPC using the\
`seurat_env` conda environment, with logs written to `logs/`.

Input (various):

-   seurat_subset_list_soupx.qs

Output (various):

-   seurat_subset_list_soupx_scrublet.qs

### 7.5. Core script that informs final SCTransform, integration and annotation analyses.

Use `04_integration.R`, with the seurat_env conda environment in an RStudio server\
session. This script runs on a subset of the pig data. Namely samples:

| Sample code | Pig number | Pig name | Timepoint | Graft region original | Graft region updated | Final ID |
|:----------|:----------|:----------|----------:|:----------|:----------|:----------|
| 56 | SVG13 | Mozzarella | 3 | Midgraft | Mid | SVG13_D3_Midgraft |
| 61 | SVG14 | Neufchatel | 3 | Midgraft | Mid | SVG14_D3_Midgraft |
| 66 | SVG15 | Orla | 3 | Midgraft | Mid | SVG15_D3_Midgraft |
| 71 | SVG16 | Parmesan | 3 | Midgraft | Mid | SVG16_D3_Midgraft |
| 53 | SVG13 | Mozzarella | 3 | SV | SV | SVG13_D3_SV |
| 58 | SVG14 | Neufchatel | 3 | SV | SV | SVG14_D3_SV |
| 63 | SVG15 | Orla | 3 | SV | SV | SVG15_D3_SV |
| 68 | SVG16 | Parmesan | 3 | SV | SV | SVG16_D3_SV |

The exploratory findings from the subset can be carried forward to the downstream analyses on the entire dataset.

This script follows these steps:

1)  Loads SoupX-corrected and Scrublet-annotated Seurat object lists, removes\
    Scrublet-predicted doublets, and performs sanity checks on QC/doublet filtering.

2)  Compares pre- and post-Scrublet nuclei counts per sample and generates summary\
    plots of doublet removal.

3)  Merges the per-sample Seurat objects into one dataset and prepares the RNA\
    assay/layers for Seurat v5 analysis.

4)  Normalises the merged object with `SCTransform`, regressing out mitochondrial\
    percentage, then performs PCA and preliminary UMAP visualisation before integration.

5)  Applies Harmony integration using `sample_id` as the batch variable, with\
    dimensions chosen from the PCA elbow plot.

6)  Builds the integrated neighbour graph, clusters the data at resolution 0.2, runs\
    UMAP on the Harmony embedding, and saves the integrated object.

7)  Evaluates integration quality using DimPlots split by `sample_id`, `pig_name`\
    and `sequencing_date`, cluster composition tables/heatmaps, and LISI scores comparing\
    PCA versus Harmony embeddings.

8)  Identifies cluster marker genes using `FindAllMarkers` with strict and relaxed\
    thresholds.

9)  Performs first-pass manual cell type annotation using marker genes, known\
    vascular marker panels, cluster markers, FeaturePlots/DotPlots, and ELM-assisted\
    interpretation.

10) Adds manual annotations to the Seurat metadata and generates marker-validation\
    plots using human great saphenous vein, Baker lab, and ELM-derived vascular/immune marker sets.

11) Saves the final integrated and manually annotated Seurat object to `data/integrated.qs`.

Inputs:

-   `seurat_subset_list_soupx_scrublet.qs`
-   `seurat_subset_list.qs`

Outputs:

-   `merged.qs`
-   `integrated.qs`
-   `markers_pos_strict_dims1:12_res_0.2.qs`
-   `markers_pos_relax_dims1:12_res_0.2.qs`

### 7.6 Tidy seurat object lists.

Using `05_streamlining_seurat_obj_lists.R` and\
`05_streamlining_seurat_obj_lists_array.sh` as a non-interactive SGE array job. Tidies\
preprocessed per-sample Seurat object lists after SoupX and Scrublet processing.\
The script is designed for Grid Engine array execution, where each task processes\
one compressed seurat object list `.qs` from `data/`.

For each Seurat object in the selected list, the script:

1)  Checks Scrublet doublet metadata and reports remaining doublet calls.

2)  Removes nuclei labelled as Scrublet-predicted doublets.

3)  Renames cell barcodes by prefixing them with the sample/object name to avoid\
    barcode collisions when samples are later merged.

4)  Drops selected metadata columns that are no longer needed, reducing object size.

5)  Saves the cleaned list with a `_tidied.qs` suffix.

The goal is to reduce memory usage and prepare per-sample Seurat objects for\
downstream merging/integration.

Inputs (various):

-   seurat_subset_list_soupx_scrublet.qs

Outputs (various):

-   seurat_subset_list_soupx_scrublet_tidied.qs

Use `05_b_QC.R` with the seurat_env conda environment in an RStudio server session.\
This script performs sample-level QC on all soupX-corrected, Scrublet-annotated,\
and post-filtered pig snRNA-seq Seurat objects. For each sample, it generates\
violin plots and feature scatter plots of key QC metrics after all filtering,\
and writes per-sample QC summary tables. Duplicates from topup files are automatically\
resolved by retaining the latest version for each sample. A pre/post-doublet\
filtering summary table is also generated, facilitating batch and downstream QC\
comparisons.

Inputs (various):

-  `_subset_list_soupx_scrublet_tidied.qs` 

Outputs (various):

-   post-cellranger, post-QC, post-soupX, post-scrublet filtering VlnPlot
-   post-cellranger post-QC , post-soupX, post-scrublet filtering  featureScatters
-   post-cellranger post-QC, post-soupX, post-scrublet filtering summary tables 
-   pre and post-doublet filtering table (per sample)

### 7.7 Merge all tidied seurat object lists into one global list.

Using `06_merging_into_one_big_seu_object.R` and\
`06_merging_into_one_big_seu_object.sh` in a non-interactive SGE array job. This\
step merges lists of per-sample Seurat objects into single batch-level Seurat objects.\
Each input list contains SoupX-corrected, Scrublet-filtered, barcode-renamed Seurat\
objects.

The R script is designed to run as a Grid Engine array job. Each array task uses\
`SGE_TASK_ID` to select one matching input file from `data/`, reads the Seurat\
object list, merges all objects in the list using Seurat `merge()`, and saves the\
result with a `_merged.qs` suffix.

The accompanying shell script activates the `seurat_env` conda environment and\
submits the merge script as an HPC array job.

Inputs (various):

-   seurat_subset_list_soupx_scrublet_tidied.qs

Outputs (various):

-   seurat_subset_list_soupx_scrublet_tidied_merged.qs

### 7.8 Full dataset merge, BPCells conversion, sketch integration and projection.

Use `07_merge_all_lists.R` with the seurat_env conda environment in an RStudio\
server session. This script builds the full pig vein graft snRNASeq atlas from\
previously merged batch-level Seurat objects. Superseded legacy merged objects\
are replaced with top-up versions where available, and all selected objects are\
converted to BPCells-backed on-disk count matrices to reduce memory usage.

The workflow:

1)  Identifies the final set of merged Seurat objects to include, replacing older\
    merged files with top-up-corrected versions where present.

2)  Converts each merged Seurat object to a BPCells-backed Seurat object by writing\
    the RNA count matrix to disk and recreating the object with on-disk counts.

3)  Combines all BPCells count matrices into a single master on-disk matrix\
    representing the full \~3.1 million nucleus dataset.

4)  Combines metadata from all BPCells-backed objects and creates a memory-efficient\
    master Seurat object pointing to the BPCells matrix.

5)  Normalises the full object, identifies variable features, and generates a\
    50,000-nucleus Seurat sketch using leverage-score sampling.

6)  Performs dimensionality reduction, clustering, UMAP visualisation and marker\
    detection on the 50k sketch.

7)  Applies Harmony correction to the sketch using `sequencing_date` as the batch\
    variable, then reclusters and visualises the integrated sketch.

8)  Projects the sketch-derived PCA/UMAP structure and cluster labels back onto the\
    full 3.1M nucleus dataset using `ProjectData()`.

9)  Assigns first-pass cell type annotations to projected full-dataset clusters\
    based on sketch cluster markers.

10) Performs integration diagnostics, including pre-/post-Harmony visualisation\
    and LISI analysis of local mixing by `sequencing_date`.

The main outputs are BPCells-backed count matrices, BPCells-backed Seurat objects,\
the master full-dataset Seurat object, the 50k sketch object, projected full-dataset\
labels, marker tables and diagnostic plots.
