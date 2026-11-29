import scanpy as sc
import numpy as np
from portal.utils import *
import sys
import anndata
import pandas as pd
import time
import gc
'''
Passing argv
'''

search_cos = sys.argv[1]
ds_path = '/mnt/5468e/jjpeng/yg/samples/mouse_brain_HVGs.h5ad'
save_path = '/mnt/5468c/jjpeng/yg/batch_effect/Python/pca_portal/'


'''
Preparing data
'''
batch_key = 'region'

adata_HVGs = sc.read(ds_path)
adata_list = []

batch = np.unique(np.array(adata_HVGs.obs[batch_key]))

metadata = [] 


for i in batch:
    adata_tmp = adata_HVGs[adata_HVGs.obs[batch_key].isin([i])]
    adata_list.append(adata_tmp)
    metadata.append(adata_tmp.obs)
print(adata_list)

'''
Preprocessing
'''
begin_time = time.time()
lowdim_list = HVG2k_preprocess_datasets(adata_list)

meta = pd.concat(metadata).copy()

'''
garbage collect
'''


'''
Integrating
'''
if search_cos == 'y':
    integrated_data = integrate_datasets(lowdim_list, search_cos=True, model_path = 'portal1M_HVG2k_S')
else:
    integrated_data = integrate_datasets(lowdim_list, model_path = 'portal1M_HVG2k_NS')

adata_merge = anndata.AnnData(integrated_data)
obsm_name = 'portal_'+ 'hvg2ksearch' if search_cos == 'y' else 'portal_'+ 'hvg2knonsearch'

end_time = time.time()
time_elapsed = end_time-begin_time
print("Runtime: {:0.2f}sec".format(time_elapsed))

adata_merge.obs = meta

adata_merge.write(save_path+obsm_name+'.h5ad',compression = 'gzip')
