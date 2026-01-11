# %%
import scanpy as sc 
import pandas as pd
import numpy as np
import os
import anndata as ad
import scanpy.external as sce

# %%
main_path = '/gold160t/shiliang/singlecell/cellranger/output'

# %%
data_folders = []

# %%
for root, dirs, files in os.walk(main_path):
    if os.path.basename(root)=='per_sample_outs':
        


# %%
for root, dirs, files in os.walk(main_path):
    if os.path.basename(root)=='per_sample_outs':
        for subdir in dirs:
            subdir_path = os.path.join(root,subdir)
            if os.path.isdir(subdir_path):
                data_folders.append(subdir_path)

# %%
data_folders=set(data_folders)-set(['/gold160t/shiliang/singlecell/cellranger/output/fixed12/outs/per_sample_outs/Z35-A',
 '/gold160t/shiliang/singlecell/cellranger/output/fixed12/outs/per_sample_outs/Z35-B',
 '/gold160t/shiliang/singlecell/cellranger/output/fixed12/outs/per_sample_outs/Z54-A',
 '/gold160t/shiliang/singlecell/cellranger/output/fixed12/outs/per_sample_outs/Z54-F'])
data_folders=list(data_folders)
data_folders

# %%
data_folders.remove('/gold160t/shiliang/singlecell/cellranger/output/fixed9/outs/per_sample_outs/Z51-A')
len(data_folders)

# %%
data_folders.sort()
data_folders

# %%
adatas = [sc.read_10x_mtx(data_dir+'/count/sample_filtered_feature_bc_matrix', var_names="gene_symbols", cache=True) for data_dir in data_folders]

# %%
adatas

# %%
for i in range(len(data_folders)):
    adatas[i].obs['sampleID']=data_folders[i].split('/')[-1]
adatas

# %%
adatas[5].obs

# %%
adata = ad.concat(adatas,join='outer')

# %%
adata.obs_names_make_unique()

# %%
adata

# %%
adata.write('../shiliang_project/result/raw.h5ad')

# %%
sc.pp.scrublet(adata, batch_key="sampleID")

# %%
print(adata.obs['doublet_score'].min())
print(adata.obs['doublet_score'].max())


# %%
# annotate the group of mitochondrial genes as "mt"
adata.var["mt"] = adata.var_names.str.startswith("MT-")
adata.var["ribo"] = adata.var_names.str.startswith(("RPS", "RPL"))
sc.pp.calculate_qc_metrics(
    adata, qc_vars=["mt","ribo"], percent_top=None, log1p=False, inplace=True
)

# %%
sc.pl.violin(
    adata,
    ["n_genes_by_counts", "total_counts", "pct_counts_mt","pct_counts_ribo"],
    jitter=0.4,
    multi_panel=True,
    size=0
)

# %%
sc.pl.scatter(adata, "total_counts", "n_genes_by_counts", color="pct_counts_mt")

# %%
adata.write('../shiliang_project/result/0.h5ad')

# %% [markdown]
# # QC

# %% [markdown]
# before:492753 cells; after:489342 cells

# %%
adata = sc.read('../shiliang_project/result/0.h5ad')
adata

# %%
adata.obs.loc[adata.obs.pct_counts_mt < 30,]

# %%
adata = adata[adata.obs.n_genes_by_counts < 10000, :]
adata = adata[adata.obs.total_counts < 100000, :]
adata = adata[adata.obs.pct_counts_mt < 30, :].copy()
adata = adata[adata.obs.doublet_score < 0.3, :].copy()
adata

# %%
adata.write('../shiliang_project/result/1.h5ad')

# %%
# Saving count data
adata.layers["counts"] = adata.X.copy()
# Normalizing to median total counts
sc.pp.normalize_total(adata)
# Logarithmize the data
sc.pp.log1p(adata)

# %%
sc.pp.highly_variable_genes(adata,min_mean=0.0125, max_mean=3, min_disp=0.5)

# %%
adata.raw = adata
adata = adata[:, adata.var.highly_variable]

# %%
sc.pp.regress_out(adata, ["total_counts", "pct_counts_mt"])
sc.pp.scale(adata, max_value=10)

# %%
sc.tl.pca(adata, svd_solver="arpack")
sc.pp.neighbors(adata, n_neighbors=10, n_pcs=40)
sc.tl.umap(adata)
sc.pl.umap(adata, color=["sampleID"])

# %% [markdown]
# # batch remove

# %%
sce.pp.harmony_integrate(adata, 'sampleID')
sc.pp.neighbors(adata, n_neighbors=10, n_pcs=40,use_rep='X_pca_harmony')
sc.tl.umap(adata)
sc.pl.umap(adata, color=["sampleID"])

# %% [markdown]
# # major type

# %%
sc.tl.leiden(
    adata,
    resolution=0.5,
    random_state=0,
    flavor="igraph",
    n_iterations=2,
    directed=False,
)

# %%
sc.pl.umap(adata, color=["leiden"],legend_loc='on data')

# %%
sc.tl.rank_genes_groups(adata, "leiden", method="t-test")
sc.pl.rank_genes_groups(adata, n_genes=25, sharey=False)

# %%
major_marker = ['CD3D','CD3E','CD3G','CD4','CD8A',
               'TRGC2','TRDC',
               'NCAM1','KLRF1',
               'CD19','MS4A1',
               'MZB1','JCHAIN',
               'LYZ','CST3','CD68',
                'CPA3','KIT',
               'COL1A2','DCN',
               'PECAM1','PLVAP',
               'EPCAM']

# %%
sc.pl.umap(adata, color=major_marker)

# %%
cluster_names = {
    "0":"Plasma",
    "1":"Epithelial",
    "2":"Epithelial",
    "3":"Epithelial",
    "4":"Epithelial",
    "5":"Epithelial",
    "6":"Plasma",
    "7":"Epithelial",
    "8":"Epithelial",
    "9":"Stroma",
    "10":"Stroma",
    "11":"T",
    "12":"Epithelial",
    "13":"Epithelial",
    "14":"B",
    "15":"Myeloid",
    "16":"Myeloid",
    "17":"Epithelial",
    "18":"Epithelial",
    "19":"Plasma",
    "20":"Mast",
    "21":"Endothelial",
    "22":"Epithelial",
    "23":"Epithelial",
    "24":"Stroma",
    "25":"Red Blood Cell"
}
adata.obs["majorType"] = [cluster_names[i] for i in adata.obs["leiden"].tolist()]

# %%
sc.pl.umap(adata, color=["majorType"],legend_loc='on data',
          legend_fontweight='medium',legend_fontsize='small'
)

# %%
adata.write('../shiliang_project/result/2.h5ad')

# %% [markdown]
# # add level2 annotation to adata

# %%
T_adata=sc.read('../shiliang_project/result/T.h5ad')
T_adata

# %%
list(T_adata.obs['subTypeV2'].unique())

# %%
for i in T_adata.obs.index.tolist():
    adata.obs.loc[i,'subType']=T_adata.obs.loc[i,'subTypeV2']
adata.obs['subType'].unique()

# %%
B_adata=sc.read('../shiliang_project/result/b.h5ad')
B_adata

# %%
list(B_adata.obs['subType'].unique())

# %%
for i in B_adata.obs.index.tolist():
    adata.obs.loc[i,'subType']=B_adata.obs.loc[i,'subType']
adata.obs['subType'].unique()

# %%
Endo_adata=sc.read('../shiliang_project/result/endo.h5ad')
Endo_adata

# %%
list(Endo_adata.obs['subType'].unique())

# %%
for i in Endo_adata.obs.index.tolist():
    adata.obs.loc[i,'subType']=Endo_adata.obs.loc[i,'subType']
adata.obs['subType'].unique()

# %%
Epi_adata=sc.read('../shiliang_project/result/epi.h5ad')
Epi_adata

# %%
list(Epi_adata.obs['subType'].unique())

# %%
for i in Epi_adata.obs.index.tolist():
    adata.obs.loc[i,'subType']=Epi_adata.obs.loc[i,'subType']
adata.obs['subType'].unique()

# %%
mye_adata=sc.read('../shiliang_project/result/mye.h5ad')
mye_adata

# %%
list(mye_adata.obs['subTypeV2'].unique())

# %%
for i in mye_adata.obs.index.tolist():
    adata.obs.loc[i,'subType']=mye_adata.obs.loc[i,'subTypeV2']
adata.obs['subType'].unique()

# %%
stroma_adata=sc.read('../shiliang_project/result/stroma.h5ad')
stroma_adata

# %%
list(stroma_adata.obs['subType'].unique())

# %%
for i in stroma_adata.obs.index.tolist():
    adata.obs.loc[i,'subType']=stroma_adata.obs.loc[i,'subType']
adata.obs['subType'].unique()

# %%
plasma_adata=sc.read('../shiliang_project/result/plasma.h5ad')
plasma_adata

# %%
list(plasma_adata.obs['subType'].unique())

# %%
for i in plasma_adata.obs.index.tolist():
    adata.obs.loc[i,'subType']=plasma_adata.obs.loc[i,'subType']
adata.obs['subType'].unique()

# %%
adata.obs['majorType'].value_counts()

# %% [markdown]
# # add sample information

# %%
adata = sc.read('../result/2.h5ad')
adata

# %%
adata.obs

# %%
meta = pd.read_csv('../Sample Information.csv')
meta

# %%
df_merge = pd.merge(adata.obs,meta,left_on='sampleID',right_on='sample ID',how='left')
df_merge

# %%
adata.obs['gender']=df_merge['gender'].tolist()
adata.obs['cancerType']=df_merge['cancer type'].tolist()
adata.obs['organ']=df_merge['organ'].tolist()
adata.obs['primary/metastasis']=df_merge['primary/metastasis'].tolist()
adata.obs['sampleDate']=df_merge['date'].tolist()

# %%
adata.obs

# %%
adata.obs['primary/metastasis'].unique()

# %%
adata.write('../result/2.h5ad')


