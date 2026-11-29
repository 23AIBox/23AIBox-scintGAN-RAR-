import pandas as pd
import numpy as np
import scanpy as sc
import anndata
import time
'''
import argparse
parser = argparse.ArgumentParser()
parser.add_argument('--sample', type=str, default='')
args = parser.parse_args()
size = args.sample
path = '/mnt/disk2/ARCHIVE/jhpeng/pjh/batch_effect/'
'''
path = '/mnt/disk2/ARCHIVE/jhpeng/pjh/Compare/multi_PBMC/Raw/'
adata = sc.read(path+'multi_PBMC.h5ad')

#adata=sc.read("/home/jhpeng/pjh/Compare/hum_immune/Raw/Immune_ALL_human_pp.h5ad")
print(adata)

t1 = time.time()

#sc.pp.scale(adata)
#sc.tl.pca(adata)

meta_data=adata.obs
#vars_use = 'Batch'
#vars_use = 'region'
#vars_use = 'Method'
vars_use = 'dataset'
#data_mat=np.array(adata.obsm['X_pca'][:,:20])
data_mat=np.array(adata.X.todense())

import harmonypy as hm
ho = hm.run_harmony(data_mat, meta_data, vars_use)

save_adata=anndata.AnnData(X=ho.Z_corr.T)
save_adata.obs=adata.obs

t2 = time.time()
time_elapsed = t2 - t1
print("Runtime: {:0.2f}sec".format(time_elapsed))

save_adata.write("/mnt/disk2/ARCHIVE/jhpeng/pjh/Compare/multi_PBMC/Harmony/mPBMC_HVG.h5ad",compression='gzip')