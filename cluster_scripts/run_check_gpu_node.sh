#!/bin/bash

# Runs the GPU determinism check (scripts/gpu/check_gpu_determinism.jl) on EACH of a node's two GPUs
# separately, to test whether a node has a faulty GPU. Pick the node on the command line, e.g.
#   sbatch --nodelist=d-14-2-1 cluster_scripts/run_check_gpu_node.sh

#SBATCH --job-name=check_gpu_node
#SBATCH --output=logs/log-%j-%x.out
#SBATCH --partition=xeon-g6-volta
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
# the whole node: both V100s
#SBATCH --cpus-per-task=40
#SBATCH --gres=gpu:volta:2
#SBATCH --exclusive

source /etc/profile
module load anaconda/Python-ML-2025a
module load julia/1.11.3

export JULIA_CONDAPKG_BACKEND="Null"
PROJECT_DIR="${SLURM_SUBMIT_DIR}"
echo "host = $(hostname)   CUDA_VISIBLE_DEVICES (allocated) = ${CUDA_VISIBLE_DEVICES}"
nvidia-smi --query-gpu=index,uuid,pci.bus_id,ecc.mode.current --format=csv

julia --project=${PROJECT_DIR} --threads=20 -e 'import Pkg; Pkg.instantiate(); Pkg.precompile(io=devnull)'

for i in 0 1; do
    echo "=== GPU index $i: $(nvidia-smi --query-gpu=uuid,pci.bus_id --format=csv,noheader -i $i) ==="
    CUDA_VISIBLE_DEVICES=$i E2E_LABEL="$(hostname) GPU $i" julia --project=${PROJECT_DIR} --threads=20 scripts/gpu/check_gpu_determinism.jl
done
