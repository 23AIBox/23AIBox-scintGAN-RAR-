import numpy as np
import scipy as sp
import scanpy as sc
import pandas as pd
import matplotlib.pyplot as plt
from sklearn.cluster import KMeans
from sklearn import metrics
from scipy.cluster.vq import kmeans
from sklearn.preprocessing import LabelEncoder
from sklearn.manifold import TSNE
import time

#sc._settings.ScanpyConfig.n_jobs=2

adata=sc.read("/home/jhpeng/pjh/scVSGAN/results/results.h5ad")
print(adata)

batch_key='dataset'
cell_type_key='cell_type'

dataset=adata.obs[batch_key]
cell_type=adata.obs[cell_type_key]
batch_labels=LabelEncoder().fit_transform(dataset)
cell_labels=LabelEncoder().fit_transform(cell_type)

labels=cell_labels

sc.pp.neighbors(adata,use_rep='X_scVSGAN')
#sc.pp.neighbors(adata)
sc.tl.umap(adata)
sc.tl.louvain(adata)

l=np.array(adata.obs['louvain'])
cluster_labels=list(map(int,l))

ARI=metrics.adjusted_rand_score(labels, cluster_labels)
print("ARI:",ARI)

AMI=metrics.adjusted_mutual_info_score(labels, cluster_labels)
print("AMI:",AMI)

NMI=metrics.normalized_mutual_info_score(labels, cluster_labels)
print("NMI:",NMI)