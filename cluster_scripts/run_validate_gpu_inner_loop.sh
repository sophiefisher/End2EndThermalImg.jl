#!/bin/bash

# Validates/times the single-GPU inner loop (src/gpu.jl) against the CPU code on one GPU node --
# see scripts/gpu/validate_gpu_inner_loop.jl. Submit from the repository checkout that should be
# used (e.g. a separate clone on branch features/gpu-acceleration):
#   sbatch cluster_scripts/run_validate_gpu_inner_loop.sh
#   sbatch --export=ALL,E2E_GEOMS=uniform cluster_scripts/run_validate_gpu_inner_loop.sh

#SBATCH --job-name=validate_gpu_inner_loop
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
# the checkout this job was submitted from (not hardcoded to ~/End2EndThermalImg.jl, so a separate
# clone on another branch uses its own code and Project/Manifest)
PROJECT_DIR="${SLURM_SUBMIT_DIR}"

julia --project=${PROJECT_DIR} --threads=${SLURM_CPUS_PER_TASK} -e 'import Pkg; Pkg.instantiate(); Pkg.precompile(io=devnull)'

julia --project=${PROJECT_DIR} --threads=${SLURM_CPUS_PER_TASK} scripts/gpu/validate_gpu_inner_loop.jl
