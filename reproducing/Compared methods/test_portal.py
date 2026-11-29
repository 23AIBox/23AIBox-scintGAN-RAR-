import scanpy as sc
import numpy as np
from portal.utils import *
import sys
import anndata

search_cos = sys.argv[2]
log_normalise = sys.argv[1]

ds_path = sys.argv[3]
save_path = sys.argv[4]

model_path = sys.argv[5]

batch_key = 'dataset'

adatas = sc.read(ds_path)
adata_list = []

batch = np.unique(np.array(adatas.obs[batch_key]))

if adatas.raw is not None:
    adatas_raw = adatas.raw.to_adata()
    for i in batch:
        adata_list.append(adatas_raw[adatas_raw.obs[batch_key].isin([i])])
    
else:
    for i in batch:
        print('Raw IS NONE!!\n')
        adata_list.append(adatas[adatas.obs[batch_key].isin([i])])
print(adata_list)
'''
preprocess 
(if one dataset has been normalized and log transferred, only scale and PCA would be adopted in the function in portal)
_______________________________________________________
'''

if log_normalise == 'n':
    lowdim_list = preprocess_datasets(adata_list)
else:
    lowdim_list = ano_preprocess_datasets(adata_list)

if search_cos == 'y':
    integrated_data = integrate_datasets(lowdim_list, search_cos=True, model_path = model_path)
else:
    integrated_data = integrate_datasets(lowdim_list, model_path = model_path)#dataset(hvg2k)_search

adata_merge = anndata.concat(adata_list, join = 'outer')
obsm_name = 'portal_'+ 'search' if search_cos == 'y' else 'portal_'+ 'nonsearch'
adata_merge.obsm['X_portal'] = integrated_data
adata_merge.write(save_path+obsm_name+'.h5ad',compression = 'gzip')
