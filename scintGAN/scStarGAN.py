import numpy as np
import torch
import os
import h5py
import torch.nn as nn
from torch.utils import data
from torch.autograd import Variable

from scStarGAN_model import Generator, Discriminator, Cell_Classifier
from hyper_parameters import parse_args



class scStarGAN:
    def __init__(self, x_dim, b_dim, k_cluster):
        self.x_dim = x_dim
        self.b_dim = b_dim
        self.k_cluster = k_cluster
        
        self.args=parse_args()
        self.logs_path = self.args.scStarGAN_logs_path
        self.G_path = self.args.scStarGAN_G_path
        self.D_path = self.args.scStarGAN_D_path
        self.C_path = self.args.scStarGAN_C_path
        self.G_weight_decay = self.args.scStarGAN_G_weight_decay
        self.D_weight_decay = self.args.scStarGAN_D_weight_decay
        self.C_weight_decay = self.args.scStarGAN_C_weight_decay

        self.device = torch.device('cuda:3' if torch.cuda.is_available() else 'cpu')
        
        self.build_model()

    def build_model(self):
        self.G = Generator(x_dim=self.x_dim, b_dim=self.b_dim).to(self.device)
        self.D = Discriminator(x_dim=self.x_dim, b_dim=self.b_dim).to(self.device)
        self.C = Cell_Classifier(x_dim=self.x_dim, c_dim=self.k_cluster).to(self.device)

    def save_model(self):
        if not os.path.exists(self.G_path):
            os.makedirs(self.G_path)
        if not os.path.exists(self.D_path):
            os.makedirs(self.D_path)
        if not os.path.exists(self.C_path):
            os.makedirs(self.C_path)
        
        save_G_path = os.path.join(self.G_path, "G.ckpt")
        save_D_path = os.path.join(self.D_path, "D.ckpt")
        save_C_path = os.path.join(self.C_path, "C.ckpt")
        torch.save(self.G.state_dict(), save_G_path)
        torch.save(self.D.state_dict(), save_D_path)
        torch.save(self.C.state_dict(), save_C_path)

    def load_model(self):
        load_G_path = os.path.join(self.G_path, "G.ckpt")
        self.G.load_state_dict(torch.load(load_G_path, map_location=lambda storage, loc: storage))

    def get_corrected_data(self, x_org,  batch_size, target_label=0):
        x = torch.from_numpy(x_org).float()

        self.load_model()

        dataset = data.DataLoader(x, batch_size=batch_size, shuffle=False)

        self.G.eval()

        corrected_data = []
        for i, x_real in enumerate(dataset):
            b_trg = torch.tensor(target_label)
            b_trg = b_trg.repeat(x_real.size(0)).long()
            b_trg = self.label2onehot(b_trg, self.b_dim)

            x_real = x_real.to(self.device)
            b_trg = b_trg.to(self.device)

            x_fake = self.G(x_real, b_trg)
            corrected_data.append(x_fake.cpu().detach().numpy())

        corrected_data = np.concatenate(corrected_data, axis=0)
        corrected_data = np.array(corrected_data)

        return corrected_data

    def train(self, x_org, batch_labels, cell_labels, sample_weights, batch_size,
              G_lr, D_lr, C_lr, epochs, max_iterations):
        index = np.arange(x_org.shape[0])
        np.random.shuffle(index)

        x = torch.from_numpy(x_org[index]).float()
        y = torch.from_numpy(batch_labels[index]).long()
        z = torch.from_numpy(cell_labels[index]).long()
        w = torch.from_numpy(sample_weights[index]).float()

        self.g_optimizer = torch.optim.Adam(self.G.parameters(), lr=G_lr,
                                            weight_decay=self.G_weight_decay)
        self.d_optimizer = torch.optim.Adam(self.D.parameters(), lr=D_lr,
                                            weight_decay=self.D_weight_decay)
        self.c_optimizer = torch.optim.Adam(self.C.parameters(), lr=C_lr, 
                                            weight_decay=self.C_weight_decay)

        dataset = data.DataLoader(data.TensorDataset(x, y, z, w), batch_size=batch_size, shuffle=True)

        D_loss = []
        G_loss = []
        d_loss_logs = []
        g_loss_logs = []

        self.G.train()
        self.D.train()
        self.C.train()

        train_epochs = min(epochs, int(np.ceil(max_iterations / len(dataset))))

        ite = 0

        for i in range(train_epochs):
            for j, (x_real, label_org, c, weight) in enumerate(dataset):
                random_index = np.arange(label_org.size(0))
                np.random.shuffle(random_index)

                label_trg = label_org[random_index]

                b_org = self.label2onehot(label_org, self.b_dim)
                b_trg = self.label2onehot(label_trg, self.b_dim)
                c = self.label2onehot(c, self.k_cluster)

                x_real = x_real.to(self.device)
                b_org = b_org.to(self.device)
                b_trg = b_trg.to(self.device)
                c = c.to(self.device)
                weight = weight.to(self.device)

                # train the discriminator
                d_loss, d_loss_list = self.discriminator_loss(x_real, b_org, b_trg, c, weight)
                self.g_optimizer.zero_grad()
                self.d_optimizer.zero_grad()
                self.c_optimizer.zero_grad()

                d_loss.backward()

                self.d_optimizer.step()
                self.c_optimizer.step()

                # train the generator
                g_loss, g_loss_list = self.generator_loss(x_real, b_org, b_trg, c, weight)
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

                # if ((ite + 1) % 2000 == 0):
                #    self.save_model(ite)

                ite += 1

        self.save_model()

        G_loss = np.array(G_loss)
        D_loss = np.array(D_loss)
        d_loss_logs = np.array(d_loss_logs)
        g_loss_logs = np.array(g_loss_logs)

        self.save_training_logs(G_loss, D_loss, d_loss_logs, g_loss_logs)

    def discriminator_loss(self, x_real, b_org, b_trg, c, weight):
        d_src_t, d_cls_t = self.D(x_real)
        d_loss_real = -torch.mean(weight * d_src_t)
        d_loss_dcls = self.cross_entropy(d_cls_t, b_org, weight)

        x_fake = self.G(x_real, b_trg)
        d_src_f, d_cls_f = self.D(x_fake.detach())
        d_loss_fake = torch.mean(weight * d_src_f)

        c_cls_t = self.C(x_real)

        g_loss_ccls = self.cross_entropy(c_cls_t, c, weight)

        alpha = torch.rand(x_real.size(0), 1).to(self.device)
        x_hat = (alpha * x_real.data + (1 - alpha) * x_fake.data).requires_grad_(True)
        out_src_hat, _ = self.D(x_hat)
        d_loss_gp = self.gradient_penalty(out_src_hat, x_hat, weight)

        d_loss = d_loss_real + d_loss_fake + d_loss_dcls + 10 * d_loss_gp + 0.5 * g_loss_ccls

        d_loss_list = []
        d_loss_list.append(d_loss_real.item())
        d_loss_list.append(d_loss_fake.item())
        d_loss_list.append(d_loss_dcls.item())
        d_loss_list.append(d_loss_gp.item())
        d_loss_list.append(g_loss_ccls.item())

        return d_loss, d_loss_list

    def generator_loss(self, x_real, b_org, b_trg, c, weight):
        x_fake = self.G(x_real, b_trg)
        d_src_f, d_cls_f = self.D(x_fake)
        g_loss_fake = -torch.mean(weight * d_src_f)
        g_loss_dcls = self.cross_entropy(d_cls_f, b_trg, weight)

        c_cls_f = self.C(x_fake)

        g_loss_ccls = self.cross_entropy(c_cls_f, c, weight)

        x_rec = self.G(x_fake, b_org)
        g_loss_rec = torch.mean(weight * torch.mean(torch.abs(x_real - x_rec), dim=1))

        g_loss = g_loss_fake + g_loss_dcls + 10 * g_loss_rec + 0.5 * g_loss_ccls

        g_loss_list = []
        g_loss_list.append(g_loss_fake.item())
        g_loss_list.append(g_loss_dcls.item())
        g_loss_list.append(g_loss_rec.item())
        g_loss_list.append(g_loss_ccls.item())

        return g_loss, g_loss_list

    def gradient_penalty(self, y, x, train_weight):
        weight = torch.ones(y.size()).to(self.device)
        dydx = torch.autograd.grad(outputs=y,
                                   inputs=x,
                                   grad_outputs=weight,
                                   retain_graph=True,
                                   create_graph=True,
                                   only_inputs=True)[0]

        dydx = dydx.view(dydx.size(0), -1)
        dydx_l2norm = torch.sqrt(torch.sum(dydx ** 2, dim=1))
        return torch.mean(train_weight * ((dydx_l2norm - 1) ** 2))

    def cross_entropy(self, predict, truth, weight=None):
        batch_size, feature_dim = truth.size()
        cross_entropy = -truth * torch.log_softmax(predict + 1e-12, dim=1)
        if (weight != None):
            loss = torch.sum(weight * torch.sum(cross_entropy, dim=1)) / batch_size
        else:
            loss = torch.sum(cross_entropy) / batch_size
        return loss

    def label2onehot(self, labels, dim):
        batch_size = labels.size(0)
        out = torch.zeros(batch_size, dim)
        out[np.arange(batch_size), labels.long()] = 1
        return out

    def show_training_logs(self, iteration, d_loss, g_loss):
        print("Training scStarGAN! {0:d} iterations, D loss:{1:.6f}, G loss:{2:.6f}".format(iteration + 1, d_loss.item(), g_loss.item()))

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
            f['d_loss_cls'] = np.array(d_loss_list[2])
            f['d_loss_gp'] = np.array(d_loss_list[3])

            f['dist_loss_t'] = np.array(d_loss_list[4])

            f['g_loss_fake'] = np.array(g_loss_list[0])
            f['g_loss_cls'] = np.array(g_loss_list[1])
            f['g_loss_rec'] = np.array(g_loss_list[2])
            f['g_loss_dist'] = np.array(g_loss_list[3])
