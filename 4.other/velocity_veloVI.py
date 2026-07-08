import scanpy as sc
sc.set_figure_params(dpi=125)
import scvelo as scv
from anndata import AnnData
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import os
import warnings

import scvi
import torch
from velovi import VELOVI, preprocess_data

warnings.filterwarnings("ignore")

os.environ["CUDA_VISIBLE_DEVICES"] = "3"






KER_adata = sc.read_h5ad("data/scDRS/240929_celltype_reannot/KER_annotated_object_SCTassay_counts.h5ad")
KER_adata.obsm["umap"] = np.array(KER_adata.obsm["UMAP"])


def rename_barcode(x):
    parts = x.split("_")
    return f"{parts[0]}_{parts[2]}"

KER_adata.obs["new_cellname"] = KER_adata.obs_names.map(rename_barcode)
KER_adata.obs.index = [i for i in KER_adata.obs["new_cellname"]]
KER_adata.obs_names = KER_adata.obs.index

sra_runtable_df = pd.read_csv("data/singlecell/GSE173706_NatComm2023/SraRunTable.csv")
run_to_sample = dict(zip(sra_runtable_df["Run"], sra_runtable_df["Sample Name"]))






import loompy

base_path = "revision_from_251002/9.velocity_Ma_et_al/codes"
filenames = []
for d in os.listdir(base_path):
    if d.startswith("SRR") and os.path.isdir(os.path.join(base_path, d)):
        filenames.append(f"{base_path}/{d}/velocyto/{d}.loom")

loompy.combine(filenames, "revision_from_251002/9.velocity_Ma_et_al/combined.loom")
ldata = sc.read("revision_from_251002/9.velocity_Ma_et_al/combined.loom")


def convert_obsname(obsname, run_to_sample):
    run, barcode_x = obsname.split(":")
    sample = run_to_sample[run]
    barcode = barcode_x[:-1]
    return f"{sample}_{barcode}.1"

ldata.obs_names = [convert_obsname(x, run_to_sample) for x in ldata.obs_names]

shared_cells = list(set(KER_adata.obs_names) & set(ldata.obs_names))
adata = KER_adata[shared_cells].copy()
ldata = ldata[shared_cells].copy()
adata.obs_names = ldata.obs_names
adata_velo = scv.utils.merge(adata, ldata)






adata_velo.obsm['X_harmony'] = np.array(adata_velo.obsm['HARMONY'])
adata_velo.obsm['X_umap'] = np.array(adata_velo.obsm['UMAP'])

scv.pp.filter_and_normalize(adata_velo, min_shared_counts=30,
                            layers_normalize={'X', 'spliced', 'unspliced'})
sc.pp.log1p(adata_velo)
sc.tl.pca(adata_velo)
sc.pp.neighbors(adata_velo, n_pcs=30, n_neighbors=30, use_rep="X_harmony")
scv.pp.moments(adata_velo, n_pcs=None, n_neighbors=None, use_rep="X_harmony")

adata_velo = preprocess_data(adata_velo)






VELOVI.setup_anndata(adata_velo, spliced_layer="Ms", unspliced_layer="Mu")
vae = VELOVI(adata_velo)
vae.train()


def add_velovi_outputs_to_adata(adata, vae):
    latent_time = vae.get_latent_time(n_samples=25)
    velocities = vae.get_velocity(n_samples=25, velo_statistic="mean")

    t = latent_time
    scaling = 20 / t.max(0)

    adata.layers["velocity"] = velocities / scaling
    adata.layers["latent_time_velovi"] = latent_time

    adata.var["fit_alpha"] = vae.get_rates()["alpha"] / scaling
    adata.var["fit_beta"] = vae.get_rates()["beta"] / scaling
    adata.var["fit_gamma"] = vae.get_rates()["gamma"] / scaling
    adata.var["fit_t_"] = (
        torch.nn.functional.softplus(vae.module.switch_time_unconstr).detach().cpu().numpy()
    ) * scaling
    adata.layers["fit_t"] = latent_time.values * scaling.values[np.newaxis, :]
    adata.var["fit_scaling"] = 1.0

add_velovi_outputs_to_adata(adata_velo, vae)
scv.tl.velocity_graph(adata_velo)






keratinocyte_colorset_vivid2 = {
    "KER_c0_APOE":    "#87D49C",
    "KER_c1_KRT15":   "#87B6D9",
    "KER_c2_SERPINB4": "#F28787",
    "KER_c3_UBE2C":   "#87E0CC",
    "KER_c4_FLG":     "#F8EE87",
}
adata_velo.obs["Annotation3"] = adata_velo.obs["Annotation3"].astype("category")
adata_velo.obs["Annotation3"].cat.set_categories(list(keratinocyte_colorset_vivid2.keys()))
palette = [keratinocyte_colorset_vivid2[c] for c in adata_velo.obs["Annotation3"].cat.categories]

import matplotlib
matplotlib.rcParams['pdf.fonttype'] = 42
matplotlib.rcParams['ps.fonttype'] = 42

scv.pl.velocity_embedding_stream(
    adata_velo,
    basis="umap",
    color="Annotation3",
    palette=palette,
    legend_fontsize=12,
    title="",
    smooth=1.25,
    min_mass=3.,
    figsize=(5, 4),
    show=False,
    dpi=300,
    save="revision_from_251002/Supp_figs/Supp_Fig_XX_KER_scvelo_umap.svg"
)

scv.pl.proportions(adata_velo, groupby="Annotation3", figsize=(10, 4), dpi=300,
                   save="revision_from_251002/Supp_figs/Supp_Fig_XX_KER_scvelo_proportion.pdf")
