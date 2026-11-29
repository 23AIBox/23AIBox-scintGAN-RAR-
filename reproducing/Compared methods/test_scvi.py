import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np
import pandas as pd
import time

import scanpy as sc
import scvi
import torch
import os
import anndata

torch.cuda.set_device(1)

path="/home/jhpeng/pjh/Compare/hum_immune/Raw/Immune_ALL_human_pp.h5ad"
#path="/home/jhpeng/pjh/R/simulation/sim_data/simdata1.h5ad"
adata=sc.read(path)

print(adata)

t1 = time.time()

scvi.model.SCVI.setup_anndata(adata, batch_key="dataset")
#scvi.model.SCVI.setup_anndata(adata, batch_key="Method")
#scvi.model.SCVI.setup_anndata(adata, batch_key="Batch")

vae = scvi.model.SCVI(adata, n_layers=2, n_latent=30)

vae.train()

adata.obsm["X_scVI"] = vae.get_latent_representation()

t2 = time.time()
time_elapsed = t2 - t1
print("Runtime: {:0.2f}sec".format(time_elapsed))

adata.write("/home/jhpeng/pjh/Compare/hum_immune/scvi/hum_immune_scvi.h5ad", compression='gzip')

torch.cuda.empty_cache()