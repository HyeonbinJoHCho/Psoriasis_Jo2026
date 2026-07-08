import scdrs
import scanpy as sc
sc.set_figure_params(dpi=125)
from anndata import AnnData
from scipy import stats
import pandas as pd
import numpy as np
import seaborn as sns
import matplotlib.pyplot as plt
import os
import warnings

warnings.filterwarnings("ignore")






adata = sc.read_h5ad("codes/scDRS/240929_celltype_reannot/All_reannotated_object_RNAassay_240929.h5ad")

final_annot_df = pd.read_csv("codes/scDRS/celltype_final_annotation_241208.tsv", sep="\t")
final_annot_df = final_annot_df.rename(columns={"Row.names":"cellidx"})
final_annot_df = final_annot_df[["cellidx", "Annotation3"]]

adata.obs = adata.obs.merge(final_annot_df, on="cellidx", how="left")

adata_2 = adata
adata_2 = adata_2[~adata_2.obs["Annotation3"].isna()]






dict_gs = scdrs.util.load_gs("results/METAL/UKB_EURHGG_FinnGen_23andMe/FUMA_job481411/magma.genes.scDRS.gs",
                            src_species="human", dst_species="human", to_intersect=adata_2.var_names)

adata_2_sub = adata_2






scdrs.preprocess(adata_2_sub, n_mean_bin=20, n_var_bin=20,
                 cov=adata_2_sub.obs[["percent.mt"]],
                 adj_prop="Annotation3", copy=False)

dict_df_score = dict()
for trait in dict_gs:
    gene_list, gene_weights = dict_gs[trait]
    dict_df_score[trait] = scdrs.score_cell(
        data=adata_2_sub,
        gene_list=gene_list,
        gene_weight=gene_weights,
        ctrl_match_key="mean_var",
        n_ctrl=10000,
        weight_opt="vs",
        return_ctrl_raw_score=False,
        return_ctrl_norm_score=True,
        verbose=False,
    )

dict_df_score["PSORIAIS"].index = adata_2.obs['cellidx']
dict_df_score["PSORIAIS"].to_csv("scRNA_NatComm2023_prep5_reannotated_all_241208/PSORIASIS_scDRS_result_prep5_all_RNAassay_241208_allcell.csv")

for trait in dict_df_score:
    adata_2_sub.obs[trait] = [i for i in dict_df_score["PSORIAIS"]["norm_score"]]






sc.pp.pca(adata_2_sub, n_comps=30)
sc.pp.neighbors(adata_2_sub, n_neighbors=15, n_pcs=20, use_rep="X_pca")

adata_2_sub.obs['Major_celltype'] = adata_2_sub.obs['Annotation3'].str.split('_').str[0]

df_stats_major = scdrs.method.downstream_group_analysis(
    adata=adata_2_sub,
    df_full_score=dict_df_score["PSORIAIS"],
    group_cols=["Major_celltype"],
)["Major_celltype"]
df_stats_major.to_csv("scRNA_NatComm2023_prep5_reannotated_all_241208/PSORIASIS_group_major_celltype_statstics_prep5_all_RNAassay_241208.csv")

df_stats = scdrs.method.downstream_group_analysis(
    adata=adata_2_sub,
    df_full_score=dict_df_score["PSORIAIS"],
    group_cols=["Annotation3"],
)["Annotation3"]
df_stats.to_csv("scRNA_NatComm2023_prep5_reannotated_all_241208/PSORIASIS_group_seurat_clusters_statstics_prep5_all_RNAassay_241208.csv")

dict_df_stats = {
    "PSORIASIS": df_stats
}
dict_celltype_display_name = {
    "Eccrine_gland": "Eccrine gland",
    "Endothelial": "Endothelial cell",
    "Fibroblast": "Fibroblast",
    "Keratinocyte": "Keratinocyte",
    "Mast_cell": "Mast cell",
    "Melanocyte": "Melanocyte",
    "Nerve_cell": "Nerve cell",
    "Smooth_muscle": "Smooth muscle",
    "T_cell": "T cell",
}

fig, ax = scdrs.util.plot_group_stats(
    dict_df_stats={
        trait: df_stats.rename(index=dict_celltype_display_name)
        for trait, df_stats in dict_df_stats.items()
    },
    plot_kws={
        "vmax": 0.25,
        "cb_fraction": 0.1,
        "cb_vmax": 0.5
    }
)

