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
from utils import single_cell_data_process
import anndata



utils.set_rand_seed(1234)

args=parse_args()
file_name = args.file_name
pp = args.pp
batch_key = args.batch_key

print(file_name)
if len(file_name) > 1:
    #Read files
    adata_list = []
    for i in file_name:
        adata_list.append(sc.read(os.path.join(args.data_path, i)))
    adata = anndata.concat(adata_list, join='outer')# the adata_list is a list of multiple data sets
    #batch_obs
    batch_obs = []
    for i in range(len(adata_list)):
        len_tmp = adata_list[i].n_obs
        name = 'dataset'+str(i)
        batch_obs = batch_obs+len_tmp*[name]
    batch_obs = np.array(batch_obs)
    adata.obs[batch_key] = batch_obs
else:
    # Read file.
    adata = sc.read(os.path.join(args.data_path,file_name[-1]))

#preprocess
if pp >= 1:
    adata = single_cell_data_process(adata)


print(adata)

start_time = time.time()

# hidden_dim is the dimension of the latent variable.
model = scVSGAN(adata, hidden_dim=args.hidden_dim, batch_key=args.batch_key)

# Train scVSGAN.
model.train()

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
