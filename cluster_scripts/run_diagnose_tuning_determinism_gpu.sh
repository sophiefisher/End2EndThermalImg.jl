#!/bin/bash

# Where does the α/β tuning's run-to-run variation start? scripts/gpu/diagnose_tuning_determinism.jl
# in three fresh processes on this one GPU -- A: the usual threads, with in-process repeats; B: the
# same settings again; C: 1 thread -- then scripts/gpu/compare_determinism_runs.jl compares B and C
# with A, stage by stage. Outputs in determinism_diagnostics/<job id>/. e.g.
#   sbatch --export=ALL,E2E_PARAMS=scripts/params/production_10-30cm.jl cluster_scripts/run_diagnose_tuning_determinism_gpu.sh

#SBATCH --job-name=diagnose_tuning_determinism_gpu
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
export E2E_OUT="determinism_diagnostics/${SLURM_JOB_ID}"
echo "host = $(hostname)"
nvidia-smi --query-gpu=name,uuid,driver_version --format=csv

julia --project=${PROJECT_DIR} --threads=${SLURM_CPUS_PER_TASK} -e 'import Pkg; Pkg.instantiate(); Pkg.precompile(io=devnull)'

E2E_LABEL="A_threads${SLURM_CPUS_PER_TASK}" E2E_REPEAT=1 julia --project=${PROJECT_DIR} --threads=${SLURM_CPUS_PER_TASK} scripts/gpu/diagnose_tuning_determinism.jl
E2E_LABEL="B_threads${SLURM_CPUS_PER_TASK}" julia --project=${PROJECT_DIR} --threads=${SLURM_CPUS_PER_TASK} scripts/gpu/diagnose_tuning_determinism.jl
E2E_LABEL="C_threads1" julia --project=${PROJECT_DIR} --threads=1 scripts/gpu/diagnose_tuning_determinism.jl

echo "=== comparison ==="
julia --project=${PROJECT_DIR} scripts/gpu/compare_determinism_runs.jl "${E2E_OUT}"
