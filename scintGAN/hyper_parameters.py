import argparse

def parse_args():
'''
Training config
--------------------

hidden_dim: 
    Dimensions of latent variables.
batch_size: 
    The batch size during training and integration (set as 128 by default).
target_label: 
    The target batch label in stage two (set as 0 by default).


Hyper-parameters of stage one:
----------------------------------
scVGAN_G_lr: 
    The learning rate of generator in stage one (set as 0.001 by default).
scVGAN_D_lr: 
    The learning rate of discriminator in stage one (set as 0.001 by default).
scVGAN_G_weight_decay:
    The weight decay of generator in stage one (set as 0.01 by default).
scVGAN_D_weight_decay: 
    The weight decay of discriminator in stage one (set as 0.01 by default).
scVGAN_max_epochs: 
    The maximum epochs of training in stage one (set as 160 by default).
scVGAN_max_iterations: 
    The maximum iterations of training in stage one (set as 20000 by default).
scVGAN_logs_path: 
    The save path of logs in stage one.
scVGAN_G_path: 
    The save path of generator weights in stage one.
scVGAN_D_path: 
    The save path of discriminator weights in stage one.


Hyper-parameters of stage two:
----------------------------------
scStarGAN_G_lr: 
    The learning rate of generator in stage two (set as 0.0002 by default).
scStarGAN_D_lr: 
    The learning rate of discriminator in sstage two (set as 0.0002 by default).
scStarGAN_C_lr: 
    The learning rate of cell type identification model in stage two (set as 0.0002 by default).
scStarGAN_G_weight_decay: 
    The weight decay of generator in stage two (set as 0.01 by default).
scStarGAN_D_weight_decay: 
    The weight decay of discriminator in stage two (set as 0.01 by default).
scStarGAN_C_weight_decay: 
    The weight decay of cell type identification model in stage two (set as 0.01 by default).
scStarGAN_max_epochs: 
    The maximum epochs of training in stage two (set as 200 by default).
scStarGAN_max_iterations: 
    The maximum iterations of training in stage two (set as 16000 by default).
scStarGAN_logs_path: 
    The save path of logs in stage two.
scStarGAN_G_path: 
    The save path of generator weights in stage two.
scStarGAN_D_path: 
    The save path of discriminator weights in stage two.
scStarGAN_C_path: 
    The save path of cell type identification model weights in stage two.
    

Note:
-------------
All of arguments above related to the training of scintGAN can be customized, but the more recommended approach is to use default values we set.
'''
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--hidden_dim",
        type=int,
        default=30,
        help="Dimensions of latent variables."
    )
    parser.add_argument(
        "--batch_key",
        type=str,
        default="dataset",
        help="The batch key in adata.obs."
    )
    parser.add_argument(
        "--batch_size",
        type=int,
        default=128,
        help="The batch size during training and correcting."
    )
    parser.add_argument(
        "--target_label",
        type=int,
        default=0,
        help="The target batch label."
    )
    parser.add_argument(
        "--scVGAN_G_lr",
        type=float,
        default=1e-3,
        help="The learning rate of generator in scVGAN."
    )
    parser.add_argument(
        "--scVGAN_D_lr",
        type=float,
        default=1e-3,
        help="The learning rate of discriminator in scVGAN."
    )
    parser.add_argument(
        "--scVGAN_G_weight_decay",
        type=float,
        default=0.01,
        help="The weight decay of generator in scVGAN."
    )
    parser.add_argument(
        "--scVGAN_D_weight_decay",
        type=float,
        default=0.01,
        help="The weight decay of discriminator in scVGAN."
    )
    parser.add_argument(
        "--scVGAN_max_epochs",
        type=int,
        default=160,
        help="The maximum epochs of training in scVGAN."
    )
    parser.add_argument(
        "--scVGAN_max_iterations",
        type=int,
        default=20000,#
        help="The maximum iterations of training in scVGAN."
    )
    parser.add_argument(
        "--scStarGAN_G_lr",
        type=float,
        default=2e-4,
        help="The learning rate of generator in scStarGAN."
    )
    parser.add_argument(
        "--scStarGAN_D_lr",
        type=float,
        default=2e-4,
        help="The learning rate of discriminator in scStarGAN."
    )
    parser.add_argument(
        "--scStarGAN_C_lr",
        type=float,
        default=2e-4,
        help="The learning rate of cell type identification model in scStarGAN."
    )
    parser.add_argument(
        "--scStarGAN_G_weight_decay",
        type=float,
        default=0.01,
        help="The weight decay of generator in scStarGAN."
    )
    parser.add_argument(
        "--scStarGAN_D_weight_decay",
        type=float,
        default=0.01,
        help="The weight decay of discriminator in scStarGAN."
    )
    parser.add_argument(
        "--scStarGAN_C_weight_decay",
        type=float,
        default=0.01,
        help="The weight decay of cell type identification model in scStarGAN."
    )
    parser.add_argument(
        "--scStarGAN_max_epochs",
        type=int,
        default=200,
        help="The maximum epochs of training in scStarGAN."
    )
    parser.add_argument(
        "--scStarGAN_max_iterations",
        type=int,
        default=16000,
        help="The maximum iterations of training in scStarGAN."
    )
    parser.add_argument(
        "--scVGAN_logs_path",
        type=str,
        default="./logs/scVGAN_logs",
        help="The save path of logs in scVGAN."
    )
    parser.add_argument(
        "--scVGAN_G_path",
        type=str,
        default="./weights/scVGAN_weights/G",
        help="The save path of generator weights in scVGAN."
    )
    parser.add_argument(
        "--scVGAN_D_path",
        type=str,
        default="./weights/scVGAN_weights/D",
        help="The save path of discriminator weights in scVGAN."
    )
    parser.add_argument(
        "--scStarGAN_logs_path",
        type=str,
        default="./logs/scStarGAN_logs",
        help="The save path of logs in scStarGAN."
    )
    parser.add_argument(
        "--scStarGAN_G_path",
        type=str,
        default="./weights/scStarGAN_weights/G",
        help="The save path of generator weights in scStarGAN."
    )
    parser.add_argument(
        "--scStarGAN_D_path",
        type=str,
        default="./weights/scStarGAN_weights/D",
        help="The save path of discriminator weights in scStarGAN."
    )
    parser.add_argument(
        "--scStarGAN_C_path",
        type=str,
        default="./weights/scStarGAN_weights/C",
        help="The save path of cell type identification model weights in scStarGAN."
    )
    parser.add_argument(
        "--data_path",
        type=str,
        default="/mnt/disk2/ARCHIVE/jhpeng/pjh/Compare/PBMC/Raw/",
        help="The path of single cell data."
    )
    parser.add_argument(
        "--file_name",
        nargs = "+",
        default="data.h5ad",
        help="The file name of single cell data."
    )
    parser.add_argument(
        "--save_data_path",
        type=str,
        default="/mnt/disk2/ARCHIVE/jhpeng/pjh/Compare/PBMC/Raw/",
        help="The path of save data."
    )
    parser.add_argument(
        "--save_file_name",
        type=str,
        default="results.h5ad",
        help="The file name of save data."
    )
    parser.add_argument(
        "--pp",
        type=int,
        default=0,
        help="The choice of whether to perform the preprocessing step."
    )
    return parser.parse_args()