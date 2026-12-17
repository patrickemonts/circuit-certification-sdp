# Runs on ALICE (Leiden)

Larger-N test of the cheaper programs from `notes/implementation.md`
("Cheaper programs: time cut and light cone"): does the light-cone program
(margin 1) give the same bands as the full program and cost the same for all N?

| script | runs | partition, limit |
|---|---|---|
| `windowing_level1.sbatch` | level 1 range 5; full, cut, lc1; N = 10, 12, 16, 20, 24 (array); none and depolarizing p = 0.02 | cpu-short, 4 h, 8 cpus, 16 GB |
| `windowing_level2.sbatch` | level 2 range 1; cut, lc1; N = 10; one task per noise model (array) | cpu-medium, 1 day, 16 cpus, 64 GB |

All runs use 4 Trotter steps (8 layers, dt = 0.25). Reference values: exact
density matrix for N ≤ 10, otherwise MPS (noiseless) or 400 MPS trajectories
(noisy; the inside-band check then allows four standard errors).

## Setup (once, on the login node)

1. Julia 1.12 (the Manifest was resolved with 1.12.6): either `module -r avail '^Julia/'`
   and `export JULIA_MODULE=Julia/<version>`, or install juliaup in your home.
2. Copy the Mosek licence to `~/mosek/mosek.lic` (or set `MOSEKLM_LICENSE_FILE`).
3. Check the depot location in `env.sh` (default `/data1/$USER/julia-depot`).
4. `bash slurm/setup.sh` — installs and precompiles; prints the Mosek version.

## Submit (from the repository root)

    sbatch slurm/windowing_level1.sbatch
    sbatch slurm/windowing_level2.sbatch

Logs go to `slurm/logs/`, data to `results/windowing_N{N}_alice_*.csv`, which
`scripts/plot_windowing.py N` picks up together with any other `windowing_N{N}_*.csv`.

Partition names and limits follow the ALICE wiki (cpu-short 4 h, cpu-medium
1 day, cpu-long 7 days); the layout changed in October 2025, so check
`sinfo -s` before submitting. The time and memory requests are estimates from
the N = 6 runs and were not tested on ALICE.
