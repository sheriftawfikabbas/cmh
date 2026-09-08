#!/bin/bash
#SBATCH --job-name=cmh
#SBATCH --output=cmh.out
#SBATCH --error=cmh.err
#SBATCH --nodes=1
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=128
#SBATCH --time=10-00:00:00
#SBATCH --qos=batch-long
module purge

eval "$(conda shell.bash hook)"
conda activate dgl_env

python3 GSOI.py 100 10000 100 800 0 0 0.005816

