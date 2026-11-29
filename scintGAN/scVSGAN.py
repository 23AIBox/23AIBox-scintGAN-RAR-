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

from utils import data_process, get_weights, single_cell_data_process, get_precluster_labels
from scVGAN import scVGAN
from scStarGAN import scStarGAN
from hyper_parameters import parse_args


class scVSGAN:
    def __init__(self, adata, hidden_dim=30, batch_key='dataset'):
        self.adata = adata
        self.hidden_dim = hidden_dim
        self.batch_key = batch_key

        self.scVGAN_model = None
        self.scStarGAN_model = None
        
        self.args=parse_args()
        
        self.batch_size = self.args.batch_size
        self.target_label = self.args.target_label
        
        self.scVGAN_G_lr = self.args.scVGAN_G_lr
        self.scVGAN_D_lr = self.args.scVGAN_D_lr
        self.scVGAN_max_epochs = self.args.scVGAN_max_epochs
        self.scVGAN_max_iterations = self.args.scVGAN_max_iterations
    
        self.scStarGAN_G_lr = self.args.scStarGAN_G_lr
        self.scStarGAN_D_lr = self.args.scStarGAN_D_lr
        self.scStarGAN_C_lr = self.args.scStarGAN_C_lr
        self.scStarGAN_max_epochs = self.args.scStarGAN_max_epochs
        self.scStarGAN_max_iterations = self.args.scStarGAN_max_iterations
        
        self.data, self.batch_labels, self.x_dim, self.b_dim = data_process(adata, batch_key)      

    def build_scVGAN(self):
        self.scVGAN_model = scVGAN(x_dim=self.x_dim, b_dim=self.b_dim, h_dim=self.hidden_dim)

    def build_scStarGAN(self, k):
        self.scStarGAN_model = scStarGAN(x_dim=self.hidden_dim, b_dim=self.b_dim, k_cluster=k)

    def train_scVGAN(self):
        x = np.array(self.data)
        y = np.array(self.batch_labels)

        self.build_scVGAN()

        print("Training scVGAN!")
        self.scVGAN_model.train(x, y, self.batch_size,
                                G_lr=self.scVGAN_G_lr, 
                                D_lr=self.scVGAN_D_lr,
                                epochs=self.scVGAN_max_epochs, 
                                max_iterations=self.scVGAN_max_iterations)

    def train_scStarGAN(self, embedding_z):
        x = StandardScaler().fit_transform(embedding_z)
        y = self.batch_labels
        
        print("Pre-clustering!")
        pre_labels, center = get_precluster_labels(x, y, target_label=self.target_label)

        k = len(np.unique(pre_labels))

        print("Geting weights!")
        weights = get_weights(x, y, center, pre_labels)

        self.build_scStarGAN(k)
        
        print("Training scStarGAN!")
        self.scStarGAN_model.train(x, y, pre_labels, weights, self.batch_size,
                                   G_lr=self.scStarGAN_G_lr,
                                   D_lr=self.scStarGAN_D_lr, 
                                   C_lr=self.scStarGAN_C_lr, 
                                   epochs=self.scStarGAN_max_epochs, 
                                   max_iterations=self.scStarGAN_max_iterations)

    def get_scVGAN_results(self, x):
        if (self.scVGAN_model is None):
            self.build_scVGAN()

        embedding_z = self.scVGAN_model.get_corrected_data(x, self.batch_size)
        return embedding_z

    def get_scStarGAN_results(self, embedding_z):
        if (self.scStarGAN_model is None):
            # No cell type identification model is required for correction, so k can be any positive integer.
            self.build_scStarGAN(k=1)

        corrected_z = self.scStarGAN_model.get_corrected_data(embedding_z, self.batch_size, target_label=self.target_label)
        return corrected_z

    def train(self):
        print("Start training!")
        self.train_scVGAN()

        embedding_z = self.get_scVGAN_results(self.data)

        self.train_scStarGAN(embedding_z)
        print("Finish!")

    def get_corrected_data(self):
        x = self.data
        
        print("Correcting!")
        embedding_z = self.get_scVGAN_results(x)

        std_embedding_z = StandardScaler().fit_transform(embedding_z)

        corrected_z = self.get_scStarGAN_results(std_embedding_z)
        print("Finish!")

        return embedding_z, corrected_z
    
    def get_reconstructed_data(self, embedding_z):
        if (self.scVGAN_model is None):
            self.build_scVGAN()
        
        print("Reconstructing!")
        x_rec = self.scVGAN_model.get_reconstructed_data(embedding_z, self.batch_size, target_label=self.target_label)
        print("Finish!")

        return x_rec
