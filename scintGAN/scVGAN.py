import numpy as np
import torch
import os
import h5py
import scanpy as sc
import anndata
import torch.nn as nn
from torch.utils import data
from torch.autograd import Variable
import torch.nn.functional as F

from scVGAN_model import Variational_Autoencoder, Discriminator
from hyper_parameters import parse_args



class scVGAN:
    def __init__(self, x_dim, h_dim, b_dim):
        self.x_dim = x_dim
        self.h_dim = h_dim
        self.b_dim = b_dim
        
        self.args=parse_args()
        self.logs_path = self.args.scVGAN_logs_path
        self.G_path = self.args.scVGAN_G_path
        self.D_path = self.args.scVGAN_D_path
        self.G_weight_decay = self.args.scVGAN_G_weight_decay
        self.D_weight_decay = self.args.scVGAN_D_weight_decay
        
        self.device = torch.device('cuda:3' if torch.cuda.is_available() else 'cpu')

        self.build_model()

    def build_model(self):
        self.G = Variational_Autoencoder(x_dim=self.x_dim, h_dim=self.h_dim, b_dim=self.b_dim).to(self.device)
        self.D = Discriminator(x_dim=self.x_dim, b_dim=self.b_dim).to(self.device)

    def save_model(self):
        if not os.path.exists(self.G_path):
            os.makedirs(self.G_path)
        if not os.path.exists(self.D_path):
            os.makedirs(self.D_path)
            
        save_G_path = os.path.join(self.G_path, "G.ckpt")
        save_D_path = os.path.join(self.D_path, "D.ckpt")
        torch.save(self.G.state_dict(), save_G_path)
        torch.save(self.D.state_dict(), save_D_path)

    def load_model(self):
        load_G_path = os.path.join(self.G_path, "G.ckpt")
        self.G.load_state_dict(torch.load(load_G_path, map_location=lambda storage, loc: storage))

    def get_corrected_data(self, x, batch_size):
        x_cor = torch.from_numpy(x).float()

        self.load_model()

        dataset = data.DataLoader(x_cor, batch_size=batch_size, shuffle=False)

        self.G.eval()

        corrected_data = []
        for i, x_real in enumerate(dataset):
            x_real = x_real.to(self.device)

            z = self.G.get_latent_representation(x_real)[0]
            corrected_data.append(z.cpu().detach().numpy())

        corrected_data = np.concatenate(corrected_data, axis=0)
        corrected_data = np.array(corrected_data)

        return corrected_data

    def get_reconstructed_data(self, z, batch_size, target_label):
        z_cor = torch.from_numpy(z).float()

        self.load_model()

        dataset = data.DataLoader(z_cor, batch_size=batch_size, shuffle=False)

        self.G.eval()

        corrected_data = []
        for i, z_real in enumerate(dataset):
            y_trg = torch.tensor(target_label)
            y_trg = y_trg.repeat(z_real.size(0)).long()
            y_trg = self.label2onehot(y_trg, self.b_dim)

            z_real = z_real.to(self.device)
            y_trg = y_trg.to(self.device)

            x_rec = self.G.reconstruction(z_real, y_trg)[0]
            corrected_data.append(x_rec.cpu().detach().numpy())

        corrected_data = np.concatenate(corrected_data, axis=0)
        corrected_data = np.array(corrected_data)

        return corrected_data

    def train(self, x, y, batch_size,
              G_lr, D_lr, epochs, max_iterations):
        index = np.arange(x.shape[0])
        np.random.shuffle(index)

        x_train = torch.from_numpy(x[index]).float()
        y_train = torch.from_numpy(y[index]).long()
        
        self.g_optimizer = torch.optim.Adam(self.G.parameters(), lr=G_lr, 
                                            weight_decay=self.G_weight_decay)
        self.d_optimizer = torch.optim.Adam(self.D.parameters(), lr=D_lr, 
                                            weight_decay=self.G_weight_decay)

        dataset = data.DataLoader(data.TensorDataset(x_train, y_train), batch_size=batch_size, shuffle=True)

        D_loss = []
        G_loss = []
        d_loss_logs = []
        g_loss_logs = []

        self.G.train()
        self.D.train()

        train_epochs = min(epochs, int(np.ceil(max_iterations / len(dataset))))

        ite = 0

        for i in range(train_epochs):
            for j, (x_real, y_org) in enumerate(dataset):
                y_org = self.label2onehot(y_org, self.b_dim)

                x_real = x_real.to(self.device)
                y_org = y_org.to(self.device)

                # train the discriminator
                d_loss, d_loss_list = self.discriminator_loss(x_real, y_org)
                self.g_optimizer.zero_grad()
                self.d_optimizer.zero_grad()

                d_loss.backward()

                self.d_optimizer.step()

                # train the variational_autoencoder and generator
                g_loss, g_loss_list = self.generator_loss(x_real, y_org)
                self.g_optimizer.zero_grad()
                self.d_optimizer.zero_grad()

                g_loss.backward()

                self.g_optimizer.step()

                if ((ite + 1) % 10 == 0):
                    D_loss.append(d_loss.item())
                    G_loss.append(g_loss.item())

                    d_loss_logs.append(d_loss_list)
                    g_loss_logs.append(g_loss_list)

                    self.show_training_logs(ite, d_loss, g_loss)

                ite += 1

        self.save_model()

        G_loss = np.array(G_loss)
        D_loss = np.array(D_loss)
        d_loss_logs = np.array(d_loss_logs)
        g_loss_logs = np.array(g_loss_logs)

        self.save_training_logs(G_loss, D_loss, d_loss_logs, g_loss_logs)

    def discriminator_loss(self, x_real, y_org):
        out_src_t, out_cls_t = self.D(x_real)
        d_loss_real = -torch.mean(out_src_t)
        d_loss_cls = self.cross_entropy(out_cls_t, y_org)

        x_fake = self.G(x_real, y_org)[0]

        out_src_f, _ = self.D(x_fake.detach())
        d_loss_fake = torch.mean(out_src_f)

        alpha = torch.rand(x_real.size(0), 1).to(self.device)
        x_hat = (alpha * x_real.data + (1 - alpha) * x_fake.data).requires_grad_(True)
        out_src_hat, _ = self.D(x_hat)
        d_loss_gp = self.gradient_penalty(out_src_hat, x_hat)

        d_loss = d_loss_real + d_loss_fake + 10 * d_loss_gp + d_loss_cls

        d_loss_list = []
        d_loss_list.append(d_loss_real.item())
        d_loss_list.append(d_loss_fake.item())
        d_loss_list.append(d_loss_gp.item())

        return d_loss, d_loss_list

    def generator_loss(self, x_real, y_org):
        x_fake, z, mu, log_var, px_pi, px_disp, px_mu = self.G(x_real, y_org)
        out_src_f, out_cls_f = self.D(x_fake)
        g_loss_fake = -torch.mean(out_src_f)
        g_loss_cls = self.cross_entropy(out_cls_f, y_org)

        vae_loss = self.VAE_LOSS(x_real, mu, log_var, px_pi, px_disp, px_mu)

        #g_loss = g_loss_fake + 10*vae_loss + g_loss_cls
        g_loss = g_loss_fake + 5*vae_loss + g_loss_cls

        g_loss_list = []
        g_loss_list.append(g_loss_fake.item())
        g_loss_list.append(vae_loss.item())

        return g_loss, g_loss_list

    def VAE_LOSS(self, x, mu, log_var, px_pi, px_disp, px_mu, alpha=0.005):
        kl_loss = 0.5 * torch.sum(torch.square(mu) + torch.exp(log_var) - 1.0 - log_var, dim=1)

        zinb_loss = torch.sum(-self.log_zinb_loss(x, px_mu, px_disp, px_pi), dim=1)

        Lq = alpha * kl_loss
        Lp = zinb_loss

        vae_loss = torch.mean(Lp + Lq)
        return vae_loss

    def log_zinb_loss(self, x, mu, theta, pi, eps=1e-10):
        t1 = torch.lgamma(x + theta + eps) - torch.lgamma(theta + eps) - torch.lgamma(x + 1)
        t2 = theta * (torch.log(theta + eps) - torch.log(theta + mu + eps)) + x * (
                torch.log(mu + eps) - torch.log(theta + mu + eps))

        log_nb_loss = -F.softplus(-pi) - pi + t1 + t2

        log_zero_loss = -F.softplus(-pi) + F.softplus(
            -pi + theta * (torch.log(theta + eps) - torch.log(theta + mu + eps)))

        non_zero_case = torch.mul((x > eps).type(torch.float32), log_nb_loss)
        zero_case = torch.mul((x < eps).type(torch.float32), log_zero_loss)

        zinb_loss = non_zero_case + zero_case

        return zinb_loss

    def gradient_penalty(self, y, x):
        weight = torch.ones(y.size()).to(self.device)
        dydx = torch.autograd.grad(outputs=y,
                                   inputs=x,
                                   grad_outputs=weight,
                                   retain_graph=True,
                                   create_graph=True,
                                   only_inputs=True)[0]

        dydx = dydx.view(dydx.size(0), -1)
        dydx_l2norm = torch.sqrt(torch.sum(dydx ** 2, dim=1))
        return torch.mean((dydx_l2norm - 1) ** 2)

    def cross_entropy(self, predict, truth):
        batch_size, feature_dim = truth.size()
        cross_entropy = -truth * torch.log_softmax(predict + 1e-12, dim=1)
        loss = torch.sum(cross_entropy) / batch_size
        return loss

    def label2onehot(self, labels, dim):
        batch_size = labels.size(0)
        out = torch.zeros(batch_size, dim)
        out[np.arange(batch_size), labels.long()] = 1
        return out

    def show_training_logs(self, iteration, d_loss, g_loss):
        print("Training scVGAN! {0:d} iterations, D loss:{1:.6f}, G loss:{2:.6f}".format(iteration + 1, d_loss.item(), g_loss.item()))

    def save_training_logs(self, G_loss, D_loss, d_loss_list, g_loss_list):
        d_loss_list = d_loss_list.T
        g_loss_list = g_loss_list.T
        
        if not os.path.exists(self.logs_path):
            os.makedirs(self.logs_path)
        
        save_path=os.path.join(self.logs_path, "logs.h5")

        with h5py.File(save_path, 'w') as f:
            f['g_loss'] = G_loss
            f['d_loss'] = D_loss

            f['d_loss_real'] = np.array(d_loss_list[0])
            f['d_loss_fake'] = np.array(d_loss_list[1])
            f['d_loss_gp'] = np.array(d_loss_list[2])

            f['g_loss_fake'] = np.array(g_loss_list[0])
            f['vae_loss'] = np.array(g_loss_list[1])
