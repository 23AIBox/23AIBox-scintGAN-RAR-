import numpy as np
import pandas as pd
import os
import scanpy as sc
import anndata
import random
import torch

from scipy import sparse
from sklearn.preprocessing import StandardScaler
from sklearn.preprocessing import LabelEncoder
from scipy.cluster.vq import kmeans
from scipy import spatial
from sklearn.cluster import KMeans
from scipy.stats import rankdata

def data_process(adata, batch_key='dataset'):
    # adata = single_cell_data_process(adata)
    data = np.array(adata.X.todense())
    batch_labels = np.array(adata.obs[batch_key])
    batch_labels = LabelEncoder().fit_transform(batch_labels)
    x_dim = data.shape[1]
    c_dim = len(np.unique(batch_labels))

    return data, batch_labels, x_dim, c_dim


# Preprocess raw data
def single_cell_data_process(adata_org):
    adata = anndata.AnnData(X=adata_org.X)
    adata.obs = adata_org.obs
    adata.var = adata_org.var

    sc.pp.filter_cells(adata, min_genes=200)
    sc.pp.filter_genes(adata, min_cells=3)

    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)

    sc.pp.highly_variable_genes(adata, n_top_genes=2000)
    adata = adata[:, adata.var['highly_variable']]
    print(adata)

    return adata


def get_precluster_labels(data, batch_labels, target_label):
    
    cluster_labels = np.array([0 for _ in range(data.shape[0])])
    cluster_dist = np.array([0.0 for _ in range(data.shape[0])])

    target_index = np.where(batch_labels == target_label)
    target_data = data[target_index]

    other_index = np.where(batch_labels != target_label)
    other_data = data[other_index]

    adata = anndata.AnnData(X=target_data)
    
    sc.pp.neighbors(adata)
    sc.tl.louvain(adata)

    louvain_labels = adata.obs['louvain']

    target_cluster_labels = np.asarray(louvain_labels, dtype=int)
    clusters = np.unique(target_cluster_labels)
    target_center = list()

    for i in clusters:
        index = np.where(target_cluster_labels == i)
        target_center.append(np.mean(target_data[index], axis=0))

    target_center = np.array(target_center)

    other_data_dist = spatial.distance.cdist(other_data, target_center, "euclidean")

    # target_cluster_labels=np.argmin(target_data_dist,axis=1)
    other_cluster_labels = np.argmin(other_data_dist, axis=1)

    cluster_labels[target_index] = target_cluster_labels
    cluster_labels[other_index] = other_cluster_labels

    return cluster_labels, target_center


def get_weights(data, batch_labels, center, cluster_labels):
    weights = np.array([0.0 for _ in range(data.shape[0])])
    data_dist = spatial.distance.cdist(data, center, "euclidean")
    data_dist = np.min(data_dist, axis=1)
    batch = np.unique(batch_labels)

    for i in batch:
        index = np.where(batch_labels == i)
        batch_data = data_dist[index]
        weights[index] = standardization(-batch_data)

    weights = normalization(weights)

    weights = np.array(weights)

    return weights


def standardization(x, eps=1e-10):
    x = (x - np.mean(x, axis=0)) / (np.std(x, axis=0) + eps)
    return x


def normalization(x):
    x = (x - np.min(x, axis=0)) / (np.max(x, axis=0) - np.min(x, axis=0))
    return x


def softmax(x):
    x = x - np.max(x, axis=-1, keepdims=True)
    x_exp = np.exp(x)
    return x_exp / np.sum(x_exp, axis=-1, keepdims=True)


def KL_divergence_numpy(a, b):
    b = np.tile(b, (a.shape[0], 1)).reshape((a.shape[0], b.shape[0], b.shape[1]))
    b = b.transpose((1, 0, 2))
    KL = np.mean(a * np.log(a / (b + 1e-5)), axis=2)
    return KL.T

def set_rand_seed(seed):
    torch.manual_seed(seed)
    torch.cuda.manual_seed_all(seed)
    np.random.seed(seed)
    random.seed(seed)
