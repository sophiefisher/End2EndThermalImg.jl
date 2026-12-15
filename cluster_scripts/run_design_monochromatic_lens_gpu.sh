#!/bin/bash

# Single-GPU monochromatic lens design -- see scripts/gpu/design_monochromatic_lens_gpu.jl, e.g.
#   sbatch --export=ALL,E2E_PARAMS=scripts/params/production_10-30cm.jl cluster_scripts/run_design_monochromatic_lens_gpu.sh

#SBATCH --job-name=design_monochromatic_lens_gpu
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

julia --project=${PROJECT_DIR} --threads=${SLURM_CPUS_PER_TASK} scripts/gpu/design_monochromatic_lens_gpu.jl

# copy the job log into the design's run folder
LOG_FILE="logs/log-${SLURM_JOB_ID}-${SLURM_JOB_NAME}.out"
RUN_FOLDER=$(grep -m 1 "^run_folder" "$LOG_FILE" | sed 's/^run_folder[[:space:]]*=[[:space:]]*//')
if [ -n "$RUN_FOLDER" ] && [ -d "$RUN_FOLDER" ]; then
    cp "$LOG_FILE" "$RUN_FOLDER/log.out"
fi
