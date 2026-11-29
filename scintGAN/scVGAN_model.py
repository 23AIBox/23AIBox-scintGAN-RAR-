import numpy as np
import torch
import torch.nn as nn
from torch.utils import data
from torch.autograd import Variable

device = torch.device('cuda:3' if torch.cuda.is_available() else 'cpu')


class Variational_Autoencoder(torch.nn.Module):
    def __init__(self, x_dim, b_dim, h_dim):
        super(Variational_Autoencoder, self).__init__()

        self.encoder = nn.Sequential(
            nn.Linear(x_dim, 256, bias=True),
            nn.BatchNorm1d(256),
            nn.ReLU(),
            nn.Dropout(0.1),
            nn.Linear(256, 128, bias=True),
            nn.BatchNorm1d(128),
            nn.ReLU(),
            nn.Dropout(0.1)
        )

        self.mean = nn.Linear(128, h_dim, bias=True)
        self.log_var = nn.Linear(128, h_dim, bias=True)

        self.decoder = nn.Sequential(
            nn.Linear(h_dim+b_dim, 128, bias=True),
            nn.BatchNorm1d(128),
            nn.ReLU(),
            nn.Dropout(0.1),
            nn.Linear(128, 256, bias=True),
            nn.BatchNorm1d(256),
            nn.ReLU(),
            nn.Dropout(0.1)
        )
        
        self.pi_decoder=nn.Linear(256, x_dim, bias=True)
        self.disp_decoder=nn.Linear(256, x_dim, bias=True)
        self.mean_decoder=nn.Linear(256, x_dim, bias=True)

    def forward(self, x, y):      
        z, mu, log_var = self.get_latent_representation(x)
        
        x_recon, px_pi, px_disp, px_mu= self.reconstruction(z, y)

        return x_recon, z, mu, log_var, px_pi, px_disp, px_mu
    
    def get_latent_representation(self, x):
        h = self.encoder(x)
        mu = self.mean(h)
        log_var = self.log_var(h)
        eps = torch.randn(mu.size()).to(device)
        z = mu + eps * torch.exp(log_var / 2)
        return z, mu, log_var
    
    def reconstruction(self, z, y):
        z_cat=torch.cat([z,y],dim=1)
        
        px = self.decoder(z_cat)
        
        px_pi=self.pi_decoder(px)
        
        px_disp=self.disp_decoder(px)
        px_disp=torch.exp(px_disp)
        
        px_mu2=self.mean_decoder(px)
        px_mu=torch.exp(px_mu2)

        x_recon=torch.nn.functional.relu(px_mu2)
        
        return x_recon, px_pi, px_disp, px_mu

class Discriminator(nn.Module):
    def __init__(self, x_dim, b_dim):
        super(Discriminator, self).__init__()
        self.main = nn.Sequential(
            nn.Linear(x_dim, 256, bias=True),
            #nn.BatchNorm1d(256),
            nn.ReLU(),
            nn.Dropout(0.2),
            nn.Linear(256, 128, bias=True),
            #nn.BatchNorm1d(128),
            nn.ReLU(),
            nn.Dropout(0.2)
        )
        self.src=nn.Linear(128, 1, bias=True)
        self.cls=nn.Linear(128, b_dim, bias=True)

    def forward(self, x):
        h = self.main(x)
        out_src=self.src(h)
        out_cls=self.cls(h)
        return out_src,out_cls
