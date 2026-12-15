#!/bin/bash

# Single-GPU-node checkpoint report -- see scripts/gpu/checkpoint_report_gpu.jl. Works for CPU or
# GPU run folders:
#   E2E_RUN_FOLDER=optdata/opt_<datetime> sbatch cluster_scripts/run_checkpoint_report_gpu.sh

#SBATCH --job-name=checkpoint_report_gpu
#SBATCH --output=logs/log-%j-%x.out
#SBATCH --partition=xeon-g6-volta
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
# half a node (20 of 40 cores, 1 of 2 V100s) so two GPU jobs can share a node -- the CPU side is
# essentially single-threaded (measured ~1.1 cores busy during production job 6409050)
#SBATCH --cpus-per-task=20
#SBATCH --gres=gpu:volta:1
# d-14-2-1 has a faulty V100 (GPU index 0, bus 86:00.0: intermittent NaN/Inf/1e306 values) -- avoid it
#SBATCH --exclude=d-14-2-1

source /etc/profile
module load anaconda/Python-ML-2025a
module load julia/1.11.3

export JULIA_CONDAPKG_BACKEND="Null"
PROJECT_DIR="${SLURM_SUBMIT_DIR}"
E2E_RUN_FOLDER="${E2E_RUN_FOLDER:?E2E_RUN_FOLDER must be set, e.g. E2E_RUN_FOLDER=optdata/opt_<datetime> sbatch cluster_scripts/run_checkpoint_report_gpu.sh}"

julia --project=${PROJECT_DIR} --threads=${SLURM_CPUS_PER_TASK} -e 'import Pkg; Pkg.instantiate(); Pkg.precompile(io=devnull)'

julia --project=${PROJECT_DIR} --threads=${SLURM_CPUS_PER_TASK} scripts/gpu/checkpoint_report_gpu.jl

# own file name, so the run's training log (log.out) isn't overwritten
LOG_FILE="logs/log-${SLURM_JOB_ID}-${SLURM_JOB_NAME}.out"
if [ -d "$E2E_RUN_FOLDER" ]; then
    cp "$LOG_FILE" "$E2E_RUN_FOLDER/log_checkpoint_report_gpu.out"
fi
