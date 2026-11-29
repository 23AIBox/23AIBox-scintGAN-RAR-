import scanpy as sc
import bbknn
import time

#adata=sc.read("/home/jhpeng/pjh/R/simulation/sim_data/simdata1.h5ad")
adata=sc.read("/mnt/disk2/ARCHIVE/jhpeng/pjh/Compare/multiomics/BBKNN/MNN-based.h5ad")
#adata=sc.read("/home/jhpeng/pjh/Compare/PBMC/Raw/PBMC.h5ad")
print(adata)

#batch_key='Batch'
#batch_key='region'
#batch_key='Method'
batch_key='dataset'

t1 = time.time()

print(1)
bbknn.bbknn(adata,batch_key=batch_key,use_rep = 'X_scVGAN')
sc.tl.leiden(adata)
print(2)
bbknn.ridge_regression(adata, batch_key=[batch_key], confounder_key=['leiden'])
print(3)
sc.tl.pca(adata)
bbknn.bbknn(adata,batch_key=batch_key,use_rep = 'X_scVGAN')

t2 = time.time()
time_elapsed = t2 - t1
print("Runtime: {:0.2f}sec".format(time_elapsed))

sc.tl.umap(adata)

adata.write("/mnt/disk2/ARCHIVE/jhpeng/pjh/Compare/multiomics/BBKNN/MNN_correct.h5ad",compression='gzip')