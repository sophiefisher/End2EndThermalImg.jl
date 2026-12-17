#!/bin/bash

# Tests the GPU PSF model's pieces separately at production size (kernel storage, FFTs, kernel
# multiply, full forward pass) -- see scripts/gpu/check_gpu_components.jl, e.g.
#   sbatch cluster_scripts/run_check_gpu_components.sh

#SBATCH --job-name=check_gpu_components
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
echo "host = $(hostname)   CUDA_VISIBLE_DEVICES = ${CUDA_VISIBLE_DEVICES}"
nvidia-smi -q -d ECC | grep -E "GPU 0000|Current|Pending|Volatile|Aggregate|Total|DRAM" | head -40

julia --project=${PROJECT_DIR} --threads=${SLURM_CPUS_PER_TASK} -e 'import Pkg; Pkg.instantiate(); Pkg.precompile(io=devnull)'

julia --project=${PROJECT_DIR} --threads=${SLURM_CPUS_PER_TASK} scripts/gpu/check_gpu_components.jl
