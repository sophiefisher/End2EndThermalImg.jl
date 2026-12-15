#!/bin/bash

# Checks whether the threaded CPU PSF / outer-gradient code is deterministic, against the GPU PSFs as
# a thread-free reference -- see scripts/gpu/test_cpu_threading_determinism.jl. Runs the script in
# E2E_N_PROCESSES (default 3) fresh Julia processes, since a race may only show up on some runs (e.g.
# during the first, compiling call).
#   sbatch cluster_scripts/run_test_cpu_threading_determinism.sh

#SBATCH --job-name=test_cpu_threading_determinism
#SBATCH --output=logs/log-%j-%x.out
#SBATCH --partition=xeon-g6-volta
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=40
#SBATCH --gres=gpu:volta:1
# d-14-2-1 has a faulty V100 (GPU index 0, bus 86:00.0: intermittent NaN/Inf/1e306 values) -- avoid it
#SBATCH --exclude=d-14-2-1

source /etc/profile
module load anaconda/Python-ML-2025a
module load julia/1.11.3

export JULIA_CONDAPKG_BACKEND="Null"
PROJECT_DIR="${SLURM_SUBMIT_DIR}"

julia --project=${PROJECT_DIR} --threads=${SLURM_CPUS_PER_TASK} -e 'import Pkg; Pkg.instantiate(); Pkg.precompile(io=devnull)'

for i in $(seq 1 ${E2E_N_PROCESSES:-3}); do
    echo "################ fresh process $i ################"
    julia --project=${PROJECT_DIR} --threads=${SLURM_CPUS_PER_TASK} scripts/gpu/test_cpu_threading_determinism.jl
done
