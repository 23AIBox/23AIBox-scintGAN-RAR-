import scanorama
import numpy as np
from anndata import AnnData
import pandas as pd
import scanpy as sc
from scipy import sparse
import time

#adata=sc.read("/home/jhpeng/pjh/R/simulation/sim_data/simdata1.h5ad")
adata=sc.read("/mnt/disk2/ARCHIVE/jhpeng/pjh/Compare/multiomics/Scanorama/MNN-based.h5ad")

#batch_key='Batch'
batch_key='dataset'
#batch_key='Method'

t1 = time.time()

#adata.X=sparse.csr_matrix(adata.X.todense())
#adata.X=sparse.csr_matrix(adata.X)

data_list=[]
batch=np.unique(adata.obs[batch_key])

for i in batch:
    data_list.append(adata[adata.obs[batch_key].isin([i])])

corrected = scanorama.correct_scanpy(data_list,return_dimred=True)

print(corrected)

adatas=corrected[0].concatenate(corrected[1:], join='outer')

sc.pp.neighbors(adatas, use_rep="X_scanorama") 
sc.tl.umap(adatas)

t2 = time.time()
time_elapsed = t2 - t1
print("Runtime: {:0.2f}sec".format(time_elapsed))

adatas.write("/mnt/disk2/ARCHIVE/jhpeng/pjh/Compare/multiomics/Scanorama/MNN-correct.h5ad")