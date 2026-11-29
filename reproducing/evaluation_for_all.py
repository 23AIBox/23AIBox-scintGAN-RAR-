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
path = '/mnt/5468e/jjpeng/yg/samples/results_new.h5ad'

adata=sc.read(path)
print(adata)
#metadata = pd.read_csv('/mnt/5468c/jjpeng/yg/batch_effect/Python/pca_portal/metadata.csv',sep = '\t')

batch_key='region'
cell_type_key='subclass'
use_rep_1 = 'X_scintGAN'

#adata.obs = metadata


cell_type=adata.obs[cell_type_key]
cell_labels=LabelEncoder().fit_transform(cell_type)
labels=cell_labels

sc.pp.neighbors(adata,use_rep=use_rep_1)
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

adata.write(path,compression = 'gzip')