#!/bin/bash
#SBATCH --job-name=cmh_gpu
#SBATCH --output=cmh_gpu.out
#SBATCH --error=cmh_gpu.err
#SBATCH --nodes=1
#SBATCH --partition=gpu
#SBATCH --gpus=1
#SBATCH --cpus-per-task=50
#SBATCH --time=10-00:00:00
#SBATCH --qos=batch-long
module purge

eval "$(conda shell.bash hook)"
conda activate dgl_env

python3 GSOI_gpu.py 500 10000 500 30 0 1e9 0.005816

