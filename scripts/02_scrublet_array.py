#!/usr/bin/env python

#!/usr/bin/env python

"""
02_scrublet_array.py

Run per-sample QC filtering and Scrublet doublet detection on 10x Genomics
single-cell/single-nucleus RNA-seq data.

The script:
    1. Reads a Cell Ranger filtered_feature_bc_matrix.h5 file
    2. Applies basic QC filtering
    3. Calculates mitochondrial and ribosomal content
    4. Runs Scrublet doublet prediction
    5. Generates pre- and post-doublet-removal UMAPs
    6. Saves:
        - per-cell doublet predictions
        - QC summaries
        - doublet rates
        - processed AnnData objects

Usage:
    python 02_scrublet_array.py <sample_code>

Input:
    Sample metadata CSV containing:
        - Sample code
        - Final ID

Outputs:
    One output directory per sample containing:
        figures/
        tables/
        h5ad/

Notes:
    - Random seeds are fixed for reproducibility.
    - QC thresholds are currently hard-coded and may need adjustment
      depending on dataset characteristics.
    - Mitochondrial gene definitions are specific to pig annotation.
"""

import os
import sys
import warnings
import scanpy as sc
import anndata as ad
import loompy
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import time
import random
import numpy as np

warnings.simplefilter("ignore")
sc.settings.set_figure_params(dpi=120, facecolor="white")

random.seed(123)
np.random.seed(123)

# --------------------------------------------------
# USER SETTINGS
# --------------------------------------------------

#base_path = "/exports/cmvm/eddie/sbms/groups/bhf-bio-core/AnBa_KaMi_0001/cellranger9/June_2026_TopUps"
#out_base = "/exports/cmvm/eddie/sbms/groups/bhf-bio-core/AnBa_KaMi_0001/scanpy_scrublet_outputs/June_2026_TopUps"
#metadata_csv = "/exports/cmvm/eddie/sbms/groups/bhf-bio-core/AnBa_KaMi_0001/metadata/pig_vgf_snRNAseq_metadata_run_info.csv"

#base_path: /path/to/cellranger_output
#out_base: /path/to/outputs
#metadata_csv: /path/to/metadata.csv

# --------------------------------------------------
# GET SAMPLE CODE FROM COMMAND LINE
# --------------------------------------------------

if len(sys.argv) != 2:
    raise ValueError("Usage: python scrublet_array.py <sample_code>")

sample_code_arg = str(sys.argv[1])

print(f"[{time.ctime()}] Reading metadata from {metadata_csv}", flush=True)
meta = pd.read_csv(metadata_csv)

if "Sample code" not in meta.columns or "Final ID" not in meta.columns:
    raise ValueError("Metadata must contain columns 'Sample code' and 'Final ID'.")

meta["Sample code"] = meta["Sample code"].astype(str)
meta = meta[meta["Sample code"] == sample_code_arg]

if meta.empty:
    raise ValueError(f"No matching row in metadata for sample code {sample_code_arg}")

if len(meta) > 1:
    raise ValueError(f"More than one metadata row matched sample code {sample_code_arg}")

row = meta.iloc[0]

sample_code = row["Sample code"]
sample_name = row["Final ID"]

iter_start = time.perf_counter()

print(f"Processing Sample.code '{sample_code}' as sample '{sample_name}'...")

folder_name = f"cellranger9_CombinedRuns_{sample_code}"
folder_path = os.path.join(base_path, folder_name)

if not os.path.isdir(folder_path):
    raise FileNotFoundError(f"Folder not found: {folder_path}")

h5_path = os.path.join(folder_path, "filtered_feature_bc_matrix.h5")
if not os.path.exists(h5_path):
    raise FileNotFoundError(f"Filtered matrix .h5 not found: {h5_path}")

out_samp = os.path.join(out_base, sample_name)
fig_dir = os.path.join(out_samp, "figures")
tab_dir = os.path.join(out_samp, "tables")
h5ad_dir = os.path.join(out_samp, "h5ad")

os.makedirs(fig_dir, exist_ok=True)
os.makedirs(tab_dir, exist_ok=True)
os.makedirs(h5ad_dir, exist_ok=True)

sc.settings.figdir = fig_dir

print(f"Reading filtered matrix from {h5_path}")
print(f"[{time.ctime()}] Reading filtered matrix with scanpy.read_10x_h5", flush=True)

adata = sc.read_10x_h5(h5_path)
adata.var_names_make_unique()
adata.obs["sample"] = sample_name

def qc_metrics_pig(adata):
    if "n_genes_by_counts" not in adata.obs.columns:
        adata.obs["n_genes_by_counts"] = (adata.X > 0).sum(axis=1).A1

    if "total_counts" not in adata.obs.columns:
        adata.obs["total_counts"] = adata.X.sum(axis=1).A1

    # Pig mitochondrial genes are supplied manually because annotation
    # prefixes may differ from human/mouse conventions used by Scanpy
    # QC helper functions.
    pig_mt_genes = [
        "ATP6", "ATP8",
        "COX1", "COX2", "COX3",
        "CYTB",
        "ND2", "ND3", "ND4", "ND5", "ND6"
    ]
    mito_intersect = [g for g in pig_mt_genes if g in adata.var_names]

    if len(mito_intersect) == 0:
        adata.obs["pct_counts_mt"] = 0.0
    else:
        adata.obs["pct_counts_mt"] = (
            adata[:, mito_intersect].X.sum(axis=1).A1 / adata.obs["total_counts"] * 100
        )

    ribo_genes = adata.var_names.str.match(r"^RP[SL]")
    adata.obs["pct_counts_ribo"] = (
        adata[:, ribo_genes].X.sum(axis=1).A1 / adata.obs["total_counts"] * 100
    )

    return adata

adata = qc_metrics_pig(adata)

# Initial QC filtering:
# Remove low-complexity droplets, potential empty droplets,
# and extreme high-RNA-content barcodes likely representing multiplets.
#
# Thresholds were chosen for this pig snRNA-seq dataset and may
# require adjustment for other tissues or sequencing depths.

adata = adata[
    (adata.obs["n_genes_by_counts"] > 200) &
    (adata.obs["n_genes_by_counts"] < 6000) &
    (adata.obs["total_counts"] > 500) &
    (adata.obs["pct_counts_mt"] < 30)
].copy()

sc.pl.violin(
    adata,
    ["n_genes_by_counts", "total_counts", "pct_counts_mt"],
    jitter=0.4,
    multi_panel=True,
    save=f"_{sample_name}_qc_violin.png",
    show=False
)
plt.close("all")

# Generate a normalized/log-transformed representation for PCA/UMAP
# visualisation before doublet removal.
#
# Scrublet itself is run on the raw count matrix (adata).

adata_pre_scrublet = adata.copy()
sc.pp.normalize_total(adata_pre_scrublet)
sc.pp.log1p(adata_pre_scrublet)
sc.pp.highly_variable_genes(adata_pre_scrublet)
sc.tl.pca(adata_pre_scrublet)
sc.pp.neighbors(adata_pre_scrublet)
sc.tl.umap(adata_pre_scrublet, random_state=123)
sc.tl.leiden(adata_pre_scrublet, random_state=123)

print("Running Scrublet...")
sc.external.pp.scrublet(adata, random_state=123)
print("Scrublet finished.")

adata_pre_scrublet.obs[["doublet_score", "predicted_doublet"]] = \
    adata.obs[["doublet_score", "predicted_doublet"]]

doublet_df = adata.obs[["doublet_score", "predicted_doublet"]].copy()
doublet_df.index.name = "barcode"
doublet_csv_path = os.path.join(tab_dir, f"{sample_name}_scrublet_per_cell.csv")
doublet_df.to_csv(doublet_csv_path)

qc_summary = adata.obs[
    ["total_counts", "n_genes_by_counts", "pct_counts_mt",
     "doublet_score", "predicted_doublet"]
].describe()
qc_summary_path = os.path.join(tab_dir, f"{sample_name}_qc_summary.csv")
qc_summary.to_csv(qc_summary_path)

doublet_rate = adata.obs["predicted_doublet"].mean()
doublet_rate_path = os.path.join(tab_dir, f"{sample_name}_doublet_rate.txt")
with open(doublet_rate_path, "w") as f:
    f.write(f"Doublet rate: {doublet_rate:.4f}\n")

# Recalculate PCA/neighbour graph/UMAP after removing predicted doublets.
# These embeddings should not be compared directly to the pre-Scrublet
# embedding because the underlying cell population has changed.

adata_post_scrublet = adata[~adata.obs["predicted_doublet"]].copy()
sc.pp.normalize_total(adata_post_scrublet)
sc.pp.log1p(adata_post_scrublet)
sc.pp.highly_variable_genes(adata_post_scrublet)
sc.tl.pca(adata_post_scrublet)
sc.pp.neighbors(adata_post_scrublet)
sc.tl.umap(adata_post_scrublet, random_state=123)
sc.tl.leiden(adata_post_scrublet, random_state=123)

sc.pl.umap(
    adata_pre_scrublet,
    color=["leiden", "doublet_score", "predicted_doublet"],
    title=[f"{sample_name} Leiden",
           f"{sample_name} Doublet score",
           f"{sample_name} Predicted doublet"],
    wspace=0.4,
    save=f"_pre_scrublet_{sample_name}.png",
    show=False
)
plt.close("all")

sc.pl.umap(
    adata_post_scrublet,
    color=["leiden", "doublet_score", "predicted_doublet"],
    title=[f"{sample_name} Leiden",
           f"{sample_name} Doublet score",
           f"{sample_name} Predicted doublet"],
    wspace=0.4,
    save=f"_post_scrublet_{sample_name}.png",
    show=False
)
plt.close("all")

pre_path = os.path.join(h5ad_dir, f"adata_pre_scrublet_{sample_name}.h5ad")
post_path = os.path.join(h5ad_dir, f"adata_post_scrublet_{sample_name}.h5ad")

adata_pre_scrublet.write(pre_path)
adata_post_scrublet.write(post_path)

elapsed = time.perf_counter() - iter_start
print(
    f"Finished Sample.code '{sample_code}' / sample '{sample_name}' "
    f"in {elapsed:.2f} seconds ({elapsed/60:.2f} min)\n"
)
