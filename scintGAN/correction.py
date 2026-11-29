import numpy as np
import torch
import os
import h5py
import torch.nn as nn
from torch.utils import data
from torch.autograd import Variable
import time
import scanpy as sc
import anndata
from sklearn.preprocessing import LabelEncoder, StandardScaler
from scVSGAN import scVSGAN
from hyper_parameters import parse_args

import utils

utils.set_rand_seed(1234)

args=parse_args()

# Read file.
data_path = os.path.join(args.data_path,args.file_name)
adata = sc.read(data_path)

start_time = time.time()

# hidden_dim is the dimension of the latent variable.
model = scVSGAN(adata, hidden_dim=30, batch_key='dataset')

# Correction.
z1, z2 = model.get_corrected_data()

end_time = time.time()
print("Runtime: {:0.2f}sec".format(end_time - start_time))

print(z1.shape)
print(z2.shape)

adata.obsm['X_scVGAN'] = z1
adata.obsm['X_scintGAN'] = z2

# Save file.
print("Saving results!")
adata.write(os.path.join(args.save_data_path,args.save_file_name), compression='gzip')
print("Finish!")
