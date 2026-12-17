#!/bin/bash
# Level 1 (range 5): full program, cut at t and light cone (margin 1) for
# N = 10, 12, 16, 20, 24, 4 Trotter steps, with and without depolarizing noise.
# Question: do the light-cone cost and bands become independent of N?
#
#   cd RUNDIR && sbatch windowing_level1.sbatch        (RUNDIR from slurm/new_run.sh; data and logs land there)
#
#SBATCH --job-name=win-l1
#SBATCH --partition=cpu-short
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --array=0-4
#SBATCH --output=%x_%A_%a.out

NS=(10 12 16 20 24)
N=${NS[$SLURM_ARRAY_TASK_ID]}

source "${CIRCUITSDP_DIR:?export CIRCUITSDP_DIR (the code checkout) before sbatch}/slurm/env.sh"
echo "host $(hostname), N = $N, $SLURM_CPUS_PER_TASK cpus, $(date)"
julia --project="$CIRCUITSDP_DIR" "$CIRCUITSDP_DIR/scripts/windowing.jl" --N "$N" --steps 4 --configs 1:5 \
    --noise none,depolarizing --p 0.02 --modes full,cut,lc --margins 1 \
    --out "windowing_N${N}_alice_level1.csv"
echo "done $(date)"
