import numpy as np
import scipy as sp
import scanpy as sc
import pandas as pd
import matplotlib.pyplot as plt
import argparse
parser = argparse.ArgumentParser()
parser.add_argument('--data_path', type=str, default='./results/results.h5ad')
args = parser.parse_args()
path = args.data_path

adata = sc.read(path)

print(adata)

#sc.pp.scale(adata)
#sc.tl.pca(adata)

# model name
model_name='scintGAN'

batch_key='dataset'
cell_type_key='cell_type'

sc.pp.neighbors(adata,use_rep='X_scintGAN')
sc.tl.umap(adata)

sc.pl.umap(adata, color=[batch_key],title=model_name+' (Batch)',save='dataset.jpg')
sc.pl.umap(adata, color=[cell_type_key],title=model_name+' (Cell Type)',save='celltype.jpg')
