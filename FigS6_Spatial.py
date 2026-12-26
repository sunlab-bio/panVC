"""
Overlay spatial plots of macrophage subsets (Mac_THBS1, Mac_SPP1) and
Ven.c10.VCAM1 abundance on H&E tissue images.
"""

import os
import numpy as np
import pandas as pd
import scanpy as sc
import cell2location
import matplotlib as mpl
import matplotlib.pyplot as plt
from cell2location.plt.mapping_video import plot_spatial


sel_clust = ["Mac_THBS1", "Mac_SPP1", "Ven.c10.VCAM1"]

#### Fig6a ----
# Sample 1: HCM1406B
results_folder = "~/scrna/PH/results/visium/260921/HCM/results_HCM1406B/"
plots_folder   = "~/scrna/PH/results/visium/260921/HCM/results_HCM1406B/"
run_name       = f"{results_folder}/cell2location_map"
adata_file     = f"{run_name}/sp.h5ad"

adata_vis = sc.read_h5ad(adata_file)
adata_vis.obs[adata_vis.uns["mod"]["factor_names"]] = \
    adata_vis.obsm["q05_cell_abundance_w_sf"]

coords_scaled = adata_vis.obsm["spatial"] * \
    list(adata_vis.uns["spatial"].values())[0]["scalefactors"]["tissue_hires_scalef"]
img = list(adata_vis.uns["spatial"].values())[0]["images"]["hires"]

max_col_list = [0.5, 0.8, 2.5]

with mpl.rc_context({"figure.figsize": (8, 8)}):
    fig = plot_spatial(
        adata_vis.obs[sel_clust],
        labels=sel_clust,
        coords=coords_scaled,
        show_img=True,
        img_alpha=0.8,
        style="fast",
        img=img,
        circle_diameter=5,
        colorbar_position="right",
        max_color_quantile=1.0,  
        max_col=max_col_list, 
    )
    plt.savefig(f"{plots_folder}/HCM1406B_three_celltypes_overlay.pdf")
plt.close(fig)


# Sample 2: HCM1220B
results_folder = "~/scrna/PH/results/visium/260921/HCM/results_HCM1220B/"
plots_folder   = "~/scrna/PH/results/visium/260921/HCM/results_HCM1220B/"
run_name       = f"{results_folder}/cell2location_map"
adata_file     = f"{run_name}/sp.h5ad"

adata_vis = sc.read_h5ad(adata_file)
adata_vis.obs[adata_vis.uns["mod"]["factor_names"]] = \
    adata_vis.obsm["q05_cell_abundance_w_sf"]

coords_scaled = adata_vis.obsm["spatial"] * \
    list(adata_vis.uns["spatial"].values())[0]["scalefactors"]["tissue_hires_scalef"]
img = list(adata_vis.uns["spatial"].values())[0]["images"]["hires"]

max_col_list = [0.5, 0.8, 2.5]

with mpl.rc_context({"figure.figsize": (8, 8)}):
    fig = plot_spatial(
        adata_vis.obs[sel_clust],
        labels=sel_clust,
        coords=coords_scaled,
        show_img=True,
        img_alpha=0.8,
        style="fast",
        img=img,
        circle_diameter=5,
        colorbar_position="right",
        max_color_quantile=1.0,
        max_col=max_col_list,
    )
    plt.savefig(f"{plots_folder}/HCM1220B_three_celltypes_overlay.pdf")
plt.close(fig)


# Sample 3: control_P1
results_folder = "~/scrna/PH/results/visium/260921/control/control_P1/"
plots_folder   = "~/scrna/PH/results/visium/260921/control/control_P1/"
run_name       = f"{results_folder}/cell2location_map"
adata_file     = f"{run_name}/sp.h5ad"

adata_vis = sc.read_h5ad(adata_file)
adata_vis.obs[adata_vis.uns["mod"]["factor_names"]] = \
    adata_vis.obsm["q05_cell_abundance_w_sf"]

coords_scaled = adata_vis.obsm["spatial"] * \
    list(adata_vis.uns["spatial"].values())[0]["scalefactors"]["tissue_hires_scalef"]
img = list(adata_vis.uns["spatial"].values())[0]["images"]["hires"]

max_col_list = [1, 0.8, 2.5]

with mpl.rc_context({"figure.figsize": (8, 8)}):
    fig = plot_spatial(
        adata_vis.obs[sel_clust],
        labels=sel_clust,
        coords=coords_scaled,
        show_img=True,
        img_alpha=0.8,
        style="fast",
        img=img,
        circle_diameter=5,
        colorbar_position="right",
        max_color_quantile=1.0,
        max_col=max_col_list,
    )
    plt.savefig(f"{plots_folder}/control_P1_three_celltypes_1.pdf")
plt.close(fig)


#### Fig6b / Fig6c input files ----

import os
import numpy as np
import pandas as pd
import scanpy as sc
import cell2location

base_dir     = "~/scrna/PH/results/visium/260921/HCM/"
results_base = "~/scrna/PH/results/visium/260921/HCM/"
samples = [
    "results_HCM1268A",
    "results_HCM1406B",
    "results_HCM1267D",
    "results_HCM1221A",
    "results_HCM1220B",
    "results_HCM1220C",
    "results_HCM1406C",
    "results_HCM1225D",
]


def export_cell2location(sample, base_dir, results_base):
    run_name = os.path.join(base_dir, sample, "cell2location_map")
    adata_vis = sc.read_h5ad(os.path.join(run_name, "sp.h5ad"))
    mod = cell2location.models.Cell2location.load(run_name, adata_vis)

    adata_vis = mod.export_posterior(
        adata_vis,
        sample_kwargs={"num_samples": 1000, "batch_size": mod.adata.n_obs},
    )

    df_abundance = adata_vis.obsm["q05_cell_abundance_w_sf"].copy()
    df_abundance.columns = [
        c.replace("q05cell_abundance_w_sf_", "") for c in df_abundance.columns
    ]

    df_spatial = pd.DataFrame(
        np.asarray(adata_vis.obsm["spatial"]),
        index=adata_vis.obs_names,
        columns=["imagerow", "imagecol"],
    )

    out_dir = os.path.join(results_base, sample)
    os.makedirs(out_dir, exist_ok=True)
    df_abundance.to_csv(os.path.join(out_dir, "cell2location_q05_abundance.csv"))
    df_spatial.to_csv(os.path.join(out_dir, "spatial_coords.csv"))


for sample in samples:
    export_cell2location(sample, base_dir, results_base)
