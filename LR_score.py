import os
import pickle
import numpy as np
import matplotlib.pyplot as plt
import scanpy as sc
import stlearn as st
from matplotlib.collections import PathCollection
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize
import matplotlib as mpl

lrs = st.tl.cci.load_lrs(['connectomeDB2020_lit'], species='human')
print(f"Loaded {len(lrs)} ligand-receptor pairs")

terms = ['CXCL12_ACKR3', 'JAG1_NOTCH4']
P_THRESH = 0.05

lr_vmax = {'JAG1_NOTCH4': 3, 'CXCL12_ACKR3': 5}
FS = 30


# Part 1: HCM 
# ----------------------------------------------
base_in = "~/scrna/PH/results/visium/260921/HCM/"
base_out = '~/scrna/PH/results/visium/260921/HCM/'
samples = [
    "HCM1406B",
    "HCM1221A",
    "HCM1220B"
]
for sample in samples:
    sample_dir = os.path.join(base_out, sample)
    os.makedirs(sample_dir, exist_ok=True)
    print(f"Created/verified directory: {sample_dir}")

for sample in samples:
    path = os.path.join(base_out, sample) + "/"
    os.makedirs(path, exist_ok=True)

    adata = sc.read_h5ad(f"{base_in}/{sample}/cell2location_map/sp.h5ad")
    adata = st.convert_scanpy(adata)

    adata.var.index = adata.var["SYMBOL"].astype(str)
    adata.var.index.name = None
    adata.var_names = [name.replace('_', '-') for name in adata.var_names]

    spatial_key = list(adata.uns['spatial'].keys())[0]
    if 'is_single' in adata.uns['spatial']:
        del adata.uns['spatial']['is_single']
    if len(adata.uns['spatial']) > 1:
        adata.uns['spatial'] = {spatial_key: adata.uns['spatial'][spatial_key]}

    spot_mixtures = adata.obsm['q05_cell_abundance_w_sf']
    spot_mixtures.columns = [c.replace('q05cell_abundance_w_sf_', '') for c in spot_mixtures.columns]
    adata.obs['cell_type'] = spot_mixtures.idxmax(axis=1).astype('category')
    adata.uns['cell_type'] = spot_mixtures

    # CCI
    st.tl.cci.run(adata, lrs, min_spots=20, distance=None, n_pairs=10000, n_cpus=4)
    st.tl.cci.adj_pvals(adata, correct_axis='spot', pval_adj_cutoff=0.05, adj_method='fdr_bh')

    with open(os.path.join(path, 'lr_data.pkl'), 'wb') as f:
        pickle.dump(adata, f)

    # LR
    for best_lr in terms:
        vmax = lr_vmax.get(best_lr, None)

        with mpl.rc_context({'font.size': FS, 'axes.titlesize': FS, 'axes.labelsize': FS,
                             'xtick.labelsize': FS, 'ytick.labelsize': FS}):
            fig, axes = plt.subplots(ncols=2, figsize=(8, 4))

            st.pl.lr_result_plot(adata, use_result='lr_scores', use_lr=best_lr,
                                 show_color_bar=False, ax=axes[0], cmap='Reds')
            axes[0].set_title(f'{best_lr} lr_scores')
            coll0 = [c for c in axes[0].collections if isinstance(c, PathCollection)][-1]
            coll0.set_clim(0, vmax)
            fig.colorbar(ScalarMappable(norm=Normalize(0, vmax), cmap='Reds'),
                         ax=axes[0], fraction=0.046)

            st.pl.lr_result_plot(adata, use_result='p_vals', use_lr=best_lr,
                                 show_color_bar=False, ax=axes[1], cmap='Reds_r')
            axes[1].set_title(f'{best_lr} p_vals')
            coll1 = [c for c in axes[1].collections if isinstance(c, PathCollection)][-1]
            v1 = np.asarray(coll1.get_array(), dtype=float)

            cmap = plt.get_cmap('Reds_r').copy()
            cmap.set_bad('white')
            coll1.set_clim(0, P_THRESH)
            coll1.set_array(np.ma.masked_where(v1 > P_THRESH, v1))
            coll1.set_cmap(cmap)
            fig.colorbar(ScalarMappable(norm=Normalize(0, P_THRESH), cmap=cmap),
                         ax=axes[1], fraction=0.046)

            fig.savefig(f'{path}{best_lr}_scores_new.pdf', format='pdf',
                        bbox_inches='tight')
            plt.close(fig)


# Part 2: MI and control
# ----------------------------------------------
base_in = "~/scrna/PH/results/visium/260921/MI/"
base_out = "~/scrna/PH/results/visium/260921/MI/"
samples = [
    'control_P17',
    'control_P1',
    'results_control_P7',
    
    'results_FZ_P14',    # ICM
    'results_FZ_P18'
]

for sample in samples:
    sample_dir = os.path.join(base_out, sample)
    os.makedirs(sample_dir, exist_ok=True)
    print(f"Created/verified directory: {sample_dir}")


for sample in samples:
    path = os.path.join(base_out, sample) + "/"
    os.makedirs(path, exist_ok=True)

    adata = sc.read_h5ad(f"{base_in}/{sample}/cell2location_map/sp.h5ad")
    adata = st.convert_scanpy(adata)

    adata.var.index = adata.var["feature_name"].astype(str)
    adata.var.index.name = None
    adata.var_names = [name.replace('_', '-') for name in adata.var_names]

    spatial_key = list(adata.uns['spatial'].keys())[0]
    if 'is_single' in adata.uns['spatial']:
        del adata.uns['spatial']['is_single']
    if len(adata.uns['spatial']) > 1:
        adata.uns['spatial'] = {spatial_key: adata.uns['spatial'][spatial_key]}

    spot_mixtures = adata.obsm['q05_cell_abundance_w_sf']
    spot_mixtures.columns = [c.replace('q05cell_abundance_w_sf_', '') for c in spot_mixtures.columns]
    adata.obs['cell_type'] = spot_mixtures.idxmax(axis=1).astype('category')
    adata.uns['cell_type'] = spot_mixtures

    # CCI
    st.tl.cci.run(adata, lrs, min_spots=20, distance=None, n_pairs=10000, n_cpus=4)
    st.tl.cci.adj_pvals(adata, correct_axis='spot', pval_adj_cutoff=0.05, adj_method='fdr_bh')

    with open(os.path.join(path, 'lr_data.pkl'), 'wb') as f:
        pickle.dump(adata, f)

    # LR
    for best_lr in terms:
        vmax = lr_vmax.get(best_lr, None)

        with mpl.rc_context({'font.size': FS, 'axes.titlesize': FS, 'axes.labelsize': FS,
                             'xtick.labelsize': FS, 'ytick.labelsize': FS}):
            fig, axes = plt.subplots(ncols=2, figsize=(8, 4))

            st.pl.lr_result_plot(adata, use_result='lr_scores', use_lr=best_lr,
                                 show_color_bar=False, ax=axes[0], cmap='Reds')
            axes[0].set_title(f'{best_lr} lr_scores')
            coll0 = [c for c in axes[0].collections if isinstance(c, PathCollection)][-1]
            coll0.set_clim(0, vmax)
            fig.colorbar(ScalarMappable(norm=Normalize(0, vmax), cmap='Reds'),
                         ax=axes[0], fraction=0.046)

            st.pl.lr_result_plot(adata, use_result='p_vals', use_lr=best_lr,
                                 show_color_bar=False, ax=axes[1], cmap='Reds_r')
            axes[1].set_title(f'{best_lr} p_vals')
            coll1 = [c for c in axes[1].collections if isinstance(c, PathCollection)][-1]
            v1 = np.asarray(coll1.get_array(), dtype=float)

            cmap = plt.get_cmap('Reds_r').copy()
            cmap.set_bad('white')
            coll1.set_clim(0, P_THRESH)
            coll1.set_array(np.ma.masked_where(v1 > P_THRESH, v1))
            coll1.set_cmap(cmap)
            fig.colorbar(ScalarMappable(norm=Normalize(0, P_THRESH), cmap=cmap),
                         ax=axes[1], fraction=0.046)

            fig.savefig(f'{path}{best_lr}_scores_new.pdf', format='pdf',
                        bbox_inches='tight')
            plt.close(fig)

