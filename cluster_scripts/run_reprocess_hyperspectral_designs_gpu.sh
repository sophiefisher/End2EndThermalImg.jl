#!/bin/bash
# Rebuilds the newer outputs of finished hyperspectral designs into <run_folder>/reprocessed/ --
# see scripts/gpu/reprocess_hyperspectral_designs_gpu.jl, e.g.
#   sbatch --export=ALL,E2E_RUN_FOLDERS=inversedesign/a cluster_scripts/run_reprocess_hyperspectral_designs_gpu.sh
# (one folder per job: sbatch --export splits on commas)

#SBATCH --job-name=reprocess_hyperspectral_designs_gpu
#SBATCH --output=logs/log-%j-%x.out
#SBATCH --partition=xeon-g6-volta
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=20
#SBATCH --gres=gpu:volta:1
#SBATCH --exclude=d-14-2-1

source /etc/profile
module load anaconda/Python-ML-2025a
module load julia/1.11.3

export JULIA_CONDAPKG_BACKEND="Null"
PROJECT_DIR="${SLURM_SUBMIT_DIR}"

julia --project=${PROJECT_DIR} --threads=${SLURM_CPUS_PER_TASK} -e 'import Pkg; Pkg.instantiate(); Pkg.precompile(io=devnull)'
julia --project=${PROJECT_DIR} --threads=${SLURM_CPUS_PER_TASK} scripts/gpu/reprocess_hyperspectral_designs_gpu.jl
