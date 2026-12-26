import os
import numpy as np
import scanpy as sc
import cell2location
import torch
torch.set_num_threads(4)

from matplotlib import rcParams
rcParams['pdf.fonttype'] = 42

from cell2location.utils.filtering import filter_genes
from cell2location.models import RegressionModel

# ============================================================
# Part 1: HCM 
# ============================================================
os.chdir('~/scrna/PH/results/visium/')

# Train reference model once, reuse for every HCM section
adata_ref = sc.read('~/scrna/PH/results/visium/HCM_trans.h5ad')
adata_ref.var_names_make_unique()
adata_ref.var['SYMBOL'] = adata_ref.var.index
adata_ref.X = adata_ref.raw.X

selected = filter_genes(adata_ref, cell_count_cutoff=5,
                        cell_percentage_cutoff2=0.03, nonz_mean_cutoff=1.12)
adata_ref = adata_ref[:, selected].copy()

RegressionModel.setup_anndata(adata=adata_ref, batch_key='sample', labels_key='cell_type')
mod_ref = RegressionModel(adata_ref)
mod_ref.train(max_epochs=250, accelerator='cpu')
print("ok1")

adata_ref = mod_ref.export_posterior(
    adata_ref, sample_kwargs={'num_samples': 1000, 'batch_size': 2500},
    export_slot='mod',
    add_to_varm=["means", "stds", "q05", "q95"],
    scale_average_detection=True,
)
if 'means_per_cluster_mu_fg' in adata_ref.varm.keys():
    inf_aver = adata_ref.varm['means_per_cluster_mu_fg'][[
        f'means_per_cluster_mu_fg_{i}' for i in adata_ref.uns['mod']['factor_names']
    ]].copy()
else:
    inf_aver = adata_ref.var[[
        f'means_per_cluster_mu_fg_{i}' for i in adata_ref.uns['mod']['factor_names']
    ]].copy()
inf_aver.columns = adata_ref.uns['mod']['factor_names']

for sample in ['HCM1406B', 'HCM1220B', 'HCM1221A']:
    results_folder = f'./results_{sample}/'
    ref_run_name   = f'{results_folder}/reference_signatures'
    run_name       = f'{results_folder}/cell2location_map'
    os.makedirs(ref_run_name, exist_ok=True)
    os.makedirs(run_name, exist_ok=True)
    mod_ref.save(ref_run_name, overwrite=True)

    adata_vis = sc.read_visium(
        path=f"~/scrna/PH/results/visium/{sample}",
        count_file='filtered_feature_bc_matrix.h5',
        library_id=sample,
        load_images=True,
        source_image_path="spatial/",
    )
    adata_vis.obs['sample'] = list(adata_vis.uns['spatial'].keys())[0]
    adata_vis.var['SYMBOL'] = adata_vis.var_names
    adata_vis.var['MT_gene'] = [g.startswith('MT-') for g in adata_vis.var['SYMBOL']]
    adata_vis.obsm['MT'] = adata_vis[:, adata_vis.var['MT_gene'].values].X.toarray()
    adata_vis = adata_vis[:, ~adata_vis.var['MT_gene'].values]

    adata_vis.var_names_make_unique()
    intersect = np.intersect1d(adata_vis.var_names, inf_aver.index)
    adata_vis = adata_vis[:, intersect].copy()
    inf_aver_s = inf_aver.loc[intersect, :].copy()

    cell2location.models.Cell2location.setup_anndata(adata=adata_vis, batch_key="sample")
    mod = cell2location.models.Cell2location(
        adata_vis, cell_state_df=inf_aver_s,
        N_cells_per_location=30,
        detection_alpha=20,
        detection_mean_per_sample=False,
    )
    mod.train(max_epochs=30000, batch_size=None, train_size=1, accelerator="cpu")
    adata_vis = mod.export_posterior(
        adata_vis,
        sample_kwargs={'num_samples': 1000, 'batch_size': mod.adata.n_obs},
    )
    mod.save(run_name, overwrite=True)
    adata_vis.write(f'{run_name}/sp.h5ad')
    print(f"ok2 {sample}")


# ============================================================
# Part 2: MI and control
# ============================================================
os.chdir('~/scrna/PH/results/visium/MI')

# Train reference model once, reuse for every MI section
adata_ref = sc.read_h5ad('~/scrna/PH/results/visium/MI_trans.h5ad')
adata_ref.X = adata_ref.raw.X

selected = filter_genes(adata_ref, cell_count_cutoff=5,
                        cell_percentage_cutoff2=0.03, nonz_mean_cutoff=1.12)
adata_ref = adata_ref[:, selected].copy()

RegressionModel.setup_anndata(adata=adata_ref, batch_key='sample', labels_key='cell_type')
mod_ref = RegressionModel(adata_ref)
mod_ref.train(max_epochs=250, accelerator='cpu')
print("ok1")

adata_ref = mod_ref.export_posterior(
    adata_ref, sample_kwargs={'num_samples': 1000, 'batch_size': 2500},
    export_slot='mod',
    add_to_varm=["means", "stds", "q05", "q95"],
    scale_average_detection=True,
)
if 'means_per_cluster_mu_fg' in adata_ref.varm.keys():
    inf_aver = adata_ref.varm['means_per_cluster_mu_fg'][[
        f'means_per_cluster_mu_fg_{i}' for i in adata_ref.uns['mod']['factor_names']
    ]].copy()
else:
    inf_aver = adata_ref.var[[
        f'means_per_cluster_mu_fg_{i}' for i in adata_ref.uns['mod']['factor_names']
    ]].copy()
inf_aver.columns = adata_ref.uns['mod']['factor_names']

for sample in ['control_P7', 'control_P17', 'control_P1', 'FZ_P18', 'FZ_P14']:
    results_folder = f'./results_{sample}/'
    ref_run_name   = f'{results_folder}/reference_signatures'
    run_name       = f'{results_folder}/cell2location_map'
    os.makedirs(ref_run_name, exist_ok=True)
    os.makedirs(run_name, exist_ok=True)
    mod_ref.save(ref_run_name, overwrite=True)

    adata_vis = sc.read_h5ad(
        f"~/scrna/PH/results/visium/{sample}.h5ad"
    )
    adata_vis.obs['sample'] = list(adata_vis.uns['spatial'].keys())[0]
    adata_vis.var['ENSEMBL'] = adata_vis.var_names
    adata_vis.var_names.name = None
    adata_vis.X = adata_vis.raw.X

    adata_vis.var_names_make_unique()
    intersect = np.intersect1d(adata_vis.var_names, inf_aver.index)
    adata_vis = adata_vis[:, intersect].copy()
    inf_aver_s = inf_aver.loc[intersect, :].copy()

    cell2location.models.Cell2location.setup_anndata(adata=adata_vis, batch_key="sample")
    mod = cell2location.models.Cell2location(
        adata_vis, cell_state_df=inf_aver_s,
        N_cells_per_location=30,
        detection_alpha=20,
        detection_mean_per_sample=False,
    )
    mod.train(max_epochs=30000, batch_size=None, train_size=1, accelerator="cpu")
    adata_vis = mod.export_posterior(
        adata_vis,
        sample_kwargs={'num_samples': 1000, 'batch_size': mod.adata.n_obs},
    )
    mod.save(run_name, overwrite=True)
    adata_vis.write(f'{run_name}/sp.h5ad')
    print(f"ok2 {sample}")
