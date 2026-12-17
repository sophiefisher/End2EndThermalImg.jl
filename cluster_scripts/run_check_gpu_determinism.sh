#!/bin/bash

# GPU determinism check (scripts/gpu/check_gpu_determinism.jl) in three fresh processes: the usual
# 20 threads, 1 thread, and CUDA's memory pool off -- to rule out a software setting when results
# don't reproduce. (The irreproducible gradients this was written for came from a faulty GPU, node
# d-14-2-1's GPU 0, not from any setting; cluster_scripts/run_check_gpu_node.sh tests a node.) e.g.
#   sbatch cluster_scripts/run_check_gpu_determinism.sh

#SBATCH --job-name=check_gpu_determinism
#SBATCH --output=logs/log-%j-%x.out
#SBATCH --partition=xeon-g6-volta
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
# half a node (20 of 40 cores, 1 of 2 V100s) so two GPU jobs can share a node
#SBATCH --cpus-per-task=20
#SBATCH --gres=gpu:volta:1
# d-14-2-1 has a faulty V100 (GPU index 0, bus 86:00.0: intermittent NaN/Inf/1e306 values) -- avoid it
#SBATCH --exclude=d-14-2-1

source /etc/profile
module load anaconda/Python-ML-2025a
module load julia/1.11.3

export JULIA_CONDAPKG_BACKEND="Null"
PROJECT_DIR="${SLURM_SUBMIT_DIR}"
echo "host = $(hostname)"
nvidia-smi --query-gpu=name,memory.used,memory.total,ecc.errors.uncorrected.volatile.total --format=csv

julia --project=${PROJECT_DIR} --threads=${SLURM_CPUS_PER_TASK} -e 'import Pkg; Pkg.instantiate(); Pkg.precompile(io=devnull)'

E2E_LABEL="threads=${SLURM_CPUS_PER_TASK}" julia --project=${PROJECT_DIR} --threads=${SLURM_CPUS_PER_TASK} scripts/gpu/check_gpu_determinism.jl
E2E_LABEL="threads=1" julia --project=${PROJECT_DIR} --threads=1 scripts/gpu/check_gpu_determinism.jl
E2E_LABEL="pool=none" JULIA_CUDA_MEMORY_POOL=none julia --project=${PROJECT_DIR} --threads=${SLURM_CPUS_PER_TASK} scripts/gpu/check_gpu_determinism.jl
