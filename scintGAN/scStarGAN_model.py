import numpy as np
import torch
import torch.nn as nn
from torch.utils import data
from torch.autograd import Variable


class Generator(torch.nn.Module):
    def __init__(self, x_dim, b_dim):
        super(Generator, self).__init__()

        self.main = nn.Sequential(
            nn.Linear(x_dim + b_dim, 64, bias=True),
            nn.BatchNorm1d(64),
            nn.LeakyReLU(0.2),
            #nn.Dropout(0.3),
            nn.Linear(64, 128, bias=True),
            nn.BatchNorm1d(128),
            nn.LeakyReLU(0.2),
            #nn.Dropout(0.3),
            nn.Linear(128, 128, bias=True),
            nn.BatchNorm1d(128),
            nn.LeakyReLU(0.2),
            #nn.Dropout(0.3),
            nn.Linear(128, 64, bias=True),
            nn.BatchNorm1d(64),
            nn.LeakyReLU(0.2),
            #nn.Dropout(0.3),
            nn.Linear(64, x_dim, bias=True)
            #nn.BatchNorm1d(x_dim),
            #nn.LeakyReLU(0.2)
        )

    def forward(self, x, b):
        b = b.float()
        x = torch.cat([x, b], dim=1)
        outputs = self.main(x)
        return outputs


class Discriminator(nn.Module):
    def __init__(self, x_dim, b_dim):
        super(Discriminator, self).__init__()
        self.main = nn.Sequential(
            nn.Linear(x_dim, 256, bias=True),
            #nn.BatchNorm1d(256),
            nn.LeakyReLU(0.2),
            nn.Dropout(0.3),
            nn.Linear(256, 128, bias=True),
            #nn.BatchNorm1d(128),
            nn.LeakyReLU(0.2),
            nn.Dropout(0.3),
            nn.Linear(128, 64, bias=True),
            #nn.BatchNorm1d(64),
            nn.LeakyReLU(0.2),
            nn.Dropout(0.3)
        )

        self.fc1 = nn.Linear(64, 1, bias=True)
        self.fc2 = nn.Linear(64, b_dim, bias=True)

    def forward(self, x):
        h = self.main(x)
        out_src = self.fc1(h)
        out_cls = self.fc2(h)
        return out_src, out_cls


class Cell_Classifier(nn.Module):
    def __init__(self, x_dim, c_dim):
        super(Cell_Classifier, self).__init__()
        self.main = nn.Sequential(
            nn.Linear(x_dim, 256, bias=True),
            #nn.BatchNorm1d(256),
            nn.LeakyReLU(0.2),
            nn.Dropout(0.3),
            nn.Linear(256, 128, bias=True),
            #nn.BatchNorm1d(128),
            nn.LeakyReLU(0.2),
            nn.Dropout(0.3),
            nn.Linear(128, 64, bias=True),
            #nn.BatchNorm1d(64),
            nn.LeakyReLU(0.2),
            nn.Dropout(0.3)
        )

        self.fc = nn.Linear(64, c_dim, bias=True)

    def forward(self, x):
        h = self.main(x)
        out_dist = self.fc(h)
        return out_dist
