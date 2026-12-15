#!/bin/bash

# Single-GPU α/β tuning of baseline lenses into the baseline library -- see
# scripts/gpu/tune_baseline_gpu.jl, e.g.
#   sbatch --export=ALL,E2E_PARAMS=scripts/params/production_10-30cm.jl,E2E_LENS=monochromatic cluster_scripts/run_tune_baseline_gpu.sh
#   sbatch --export=ALL,E2E_PARAMS=scripts/params/production_10-30cm.jl,E2E_LENS=uniform+monochromatic cluster_scripts/run_tune_baseline_gpu.sh

#SBATCH --job-name=tune_baseline_gpu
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

julia --project=${PROJECT_DIR} --threads=${SLURM_CPUS_PER_TASK} -e 'import Pkg; Pkg.instantiate(); Pkg.precompile(io=devnull)'

julia --project=${PROJECT_DIR} --threads=${SLURM_CPUS_PER_TASK} scripts/gpu/tune_baseline_gpu.jl

# copy the job log into each tuning folder this job created (cached ones keep their own)
LOG_FILE="logs/log-${SLURM_JOB_ID}-${SLURM_JOB_NAME}.out"
grep "^new_tuning_folder" "$LOG_FILE" | sed 's/^new_tuning_folder[[:space:]]*=[[:space:]]*//' | while read -r TDIR; do
    if [ -d "$TDIR" ]; then
        cp "$LOG_FILE" "$TDIR/log.out"
    fi
done
