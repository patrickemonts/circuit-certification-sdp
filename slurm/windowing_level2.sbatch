#!/bin/bash
# Level 2 (range 1) at N = 10, 4 Trotter steps: cut at t and light cone
# (margin 1), one task per noise model. The full program is left out (at N = 6
# it already took 5 min; add "full" to --modes if wanted, and more time).
#
#   sbatch slurm/windowing_level2.sbatch
#
#SBATCH --job-name=win-l2
#SBATCH --partition=cpu-medium
#SBATCH --time=1-00:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --array=0-1
#SBATCH --output=slurm/logs/%x_%A_%a.out

NOISES=(none depolarizing)
NOISE=${NOISES[$SLURM_ARRAY_TASK_ID]}
N=10

source slurm/env.sh
echo "host $(hostname), N = $N, noise $NOISE, $SLURM_CPUS_PER_TASK cpus, $(date)"
julia --project=. scripts/windowing.jl --N "$N" --steps 4 --configs 2:1 \
    --noise "$NOISE" --p 0.02 --modes cut,lc --margins 1 \
    --out "results/windowing_N${N}_alice_level2_${NOISE}.csv"
echo "done $(date)"
