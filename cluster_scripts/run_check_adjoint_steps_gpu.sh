#!/bin/bash

# Steps through the GPU adjoint comparing every intermediate with the CPU, for the achromatic model
# (1 depth) and the end-to-end training model (all depths, zchunk 9), each in a fresh process -- see
# scripts/gpu/check_adjoint_steps_gpu.jl, e.g.
#   sbatch cluster_scripts/run_check_adjoint_steps_gpu.sh

#SBATCH --job-name=check_adjoint_steps_gpu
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

julia --project=${PROJECT_DIR} --threads=${SLURM_CPUS_PER_TASK} -e 'import Pkg; Pkg.instantiate(); Pkg.precompile(io=devnull)'

E2E_MODEL=achromatic julia --project=${PROJECT_DIR} --threads=${SLURM_CPUS_PER_TASK} scripts/gpu/check_adjoint_steps_gpu.jl
E2E_MODEL=training julia --project=${PROJECT_DIR} --threads=${SLURM_CPUS_PER_TASK} scripts/gpu/check_adjoint_steps_gpu.jl
