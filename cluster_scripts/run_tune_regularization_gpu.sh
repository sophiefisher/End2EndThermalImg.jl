#!/bin/bash

# Single-GPU α/β pre-optimization on its own -- see scripts/gpu/tune_regularization_gpu.jl, e.g.
#   sbatch --export=ALL,E2E_PARAMS=scripts/params/production_10-30cm.jl cluster_scripts/run_tune_regularization_gpu.sh
#   sbatch --export=ALL,E2E_SOURCE_RUN_FOLDER=optdata/opt_<datetime> cluster_scripts/run_tune_regularization_gpu.sh

#SBATCH --job-name=tune_regularization_gpu
#SBATCH --output=logs/log-%j-%x.out
#SBATCH --partition=xeon-g6-volta
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
# half a node (20 of 40 cores, 1 of 2 V100s) so two GPU jobs can share a node
#SBATCH --cpus-per-task=20
#SBATCH --gres=gpu:volta:1

source /etc/profile
module load anaconda/Python-ML-2025a
module load julia/1.11.3

export JULIA_CONDAPKG_BACKEND="Null"
PROJECT_DIR="${SLURM_SUBMIT_DIR}"

julia --project=${PROJECT_DIR} --threads=${SLURM_CPUS_PER_TASK} -e 'import Pkg; Pkg.instantiate(); Pkg.precompile(io=devnull)'

julia --project=${PROJECT_DIR} --threads=${SLURM_CPUS_PER_TASK} scripts/gpu/tune_regularization_gpu.jl

# copy the job log into the convergence_studies/alpha_beta_tune_<datetime>/ folder
LOG_FILE="logs/log-${SLURM_JOB_ID}-${SLURM_JOB_NAME}.out"
RUN_FOLDER=$(grep -m 1 "^run_folder" "$LOG_FILE" | sed 's/^run_folder[[:space:]]*=[[:space:]]*//')
if [ -n "$RUN_FOLDER" ] && [ -d "$RUN_FOLDER" ]; then
    cp "$LOG_FILE" "$RUN_FOLDER/log.out"
fi
