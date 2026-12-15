#!/bin/bash

# Times full outer iterations of the single-GPU-node pipeline -- see
# scripts/gpu/time_outer_iteration_gpu.jl. Submit from the checkout on branch
# features/gpu-acceleration:
#   sbatch cluster_scripts/run_time_outer_iteration_gpu.sh
#   sbatch --export=ALL,E2E_N_PASSES=5,E2E_N_TRAIN=5 cluster_scripts/run_time_outer_iteration_gpu.sh

#SBATCH --job-name=time_outer_iteration_gpu
#SBATCH --output=logs/log-%j-%x.out
#SBATCH --partition=xeon-g6-volta
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=40
#SBATCH --gres=gpu:volta:1
# d-14-2-1 has a faulty V100 (GPU index 0, bus 86:00.0: intermittent NaN/Inf/1e306 values) -- avoid it
#SBATCH --exclude=d-14-2-1

#initialize module command
source /etc/profile

#load anaconda
module load anaconda/Python-ML-2025a
module load julia/1.11.3

export JULIA_CONDAPKG_BACKEND="Null"
PROJECT_DIR="${SLURM_SUBMIT_DIR}"

julia --project=${PROJECT_DIR} --threads=${SLURM_CPUS_PER_TASK} -e 'import Pkg; Pkg.instantiate(); Pkg.precompile(io=devnull)'

julia --project=${PROJECT_DIR} --threads=${SLURM_CPUS_PER_TASK} scripts/gpu/time_outer_iteration_gpu.jl
