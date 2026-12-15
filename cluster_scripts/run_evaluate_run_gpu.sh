#!/bin/bash

# Single-GPU evaluation of an end-to-end run against the baseline lenses -- see
# scripts/gpu/evaluate_run_gpu.jl, e.g.
#   sbatch --export=ALL,E2E_RUN_FOLDER=optdata/opt_<datetime> cluster_scripts/run_evaluate_run_gpu.sh
#   sbatch --export=ALL,E2E_RUN_FOLDER=optdata/opt_<datetime>,E2E_PARAMS=scripts/params/production_10-30cm.jl cluster_scripts/run_evaluate_run_gpu.sh

#SBATCH --job-name=evaluate_run_gpu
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
E2E_RUN_FOLDER="${E2E_RUN_FOLDER:?E2E_RUN_FOLDER must be set, e.g. E2E_RUN_FOLDER=optdata/opt_<datetime>}"

julia --project=${PROJECT_DIR} --threads=${SLURM_CPUS_PER_TASK} -e 'import Pkg; Pkg.instantiate(); Pkg.precompile(io=devnull)'

julia --project=${PROJECT_DIR} --threads=${SLURM_CPUS_PER_TASK} scripts/gpu/evaluate_run_gpu.jl

# copy the job log into the evaluation folder it wrote
LOG_FILE="logs/log-${SLURM_JOB_ID}-${SLURM_JOB_NAME}.out"
EVAL_DIR=$(grep -m 1 "^evaluation_folder" "$LOG_FILE" | sed 's/^evaluation_folder[[:space:]]*=[[:space:]]*//')
if [ -n "$EVAL_DIR" ] && [ -d "$EVAL_DIR" ]; then
    cp "$LOG_FILE" "$EVAL_DIR/log.out"
fi
