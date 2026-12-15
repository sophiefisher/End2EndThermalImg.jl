#!/bin/bash

# Single-GPU-node end-to-end optimization -- see scripts/gpu/endtoend_opt_gpu.jl. Submit from the
# checkout whose code should run (its own Project/Manifest), e.g.
#   sbatch --export=ALL,E2E_PARAMS=scripts/params/production_1-2m.jl cluster_scripts/run_endtoend_opt_gpu.sh

#SBATCH --job-name=endtoend_opt_gpu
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

# precompile once first -- see run_endtoend_opt.sh
julia --project=${PROJECT_DIR} --threads=${SLURM_CPUS_PER_TASK} -e 'import Pkg; Pkg.instantiate(); Pkg.precompile(io=devnull)'

julia --project=${PROJECT_DIR} --threads=${SLURM_CPUS_PER_TASK} scripts/gpu/endtoend_opt_gpu.jl

# copy the complete log into the run folder -- see run_endtoend_opt.sh
LOG_FILE="logs/log-${SLURM_JOB_ID}-${SLURM_JOB_NAME}.out"
RUN_FOLDER=$(grep -m 1 "^run_folder" "$LOG_FILE" | sed 's/^run_folder[[:space:]]*=[[:space:]]*//')
if [ -n "$RUN_FOLDER" ] && [ -d "$RUN_FOLDER" ]; then
    cp "$LOG_FILE" "$RUN_FOLDER/log.out"
fi
