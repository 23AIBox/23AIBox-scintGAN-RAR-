import pandas as pd
import scipy as sp
import scanpy as sc
import numpy as np
import os
import argparse
parser = argparse.ArgumentParser()
parser.add_argument('--sample', type=str, default='')
args = parser.parse_args()
size = args.sample

path='/mnt/5468c/jjpeng/yg/batch_effect/samples/'

adata=sc.read(path+'brain'+size+'.h5ad')
print(adata)

type_ = str(type(adata.X)).split("'")[-2].split('.')[-1]
if type_ != 'csr_matrix' and type_ != 'csc_matrix':
    data = adata.X
else:
    data = adata.X.todense()

batch_info=adata.obs
print(data.shape)

data = pd.DataFrame(data)
batch_info=pd.DataFrame(batch_info)
batch_info['barcodes']=np.array(adata.obs_names)

data.columns = np.array(adata.var_names)

data.to_csv(path+'data'+size+'.csv', sep = "\t", index = False)
batch_info.to_csv(path+'meta_data'+size+'.csv', sep = "\t", index = False)