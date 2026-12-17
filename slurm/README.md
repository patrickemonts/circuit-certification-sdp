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

## Layout

- **Code:** a checkout of this repository, for example `/data1/$USER/certificate-time-sdp`,
  named by the environment variable `CIRCUITSDP_DIR`. Nothing is written there.
- **Run directory:** one directory per campaign on data storage, made by
  `slurm/new_run.sh`, which copies the `.sbatch` files into it. Jobs are submitted
  from there and write their CSV data and SLURM logs next to the `.sbatch` files.

`env.sh` stops a job that was submitted from `$HOME`, from inside the code, or
from a directory other than the one holding the job script.

## Setup (once, on the login node)

1. Clone the repository to data storage and `export CIRCUITSDP_DIR=<that path>`
   (put the export in `~/.bashrc`; sbatch passes it on to the jobs).
2. Julia 1.12 (the Manifest was resolved with 1.12.6): either `module -r avail '^Julia/'`
   and `export JULIA_MODULE=Julia/<version>`, or install juliaup.
3. Copy the Mosek licence to `~/mosek/mosek.lic` (or set `MOSEKLM_LICENSE_FILE`).
4. Check the depot location in `env.sh` (default `/data1/$USER/julia-depot`).
5. `bash $CIRCUITSDP_DIR/slurm/setup.sh` installs and precompiles; prints the Mosek version.

## Submit

    bash $CIRCUITSDP_DIR/slurm/new_run.sh /data1/$USER/circuitsdp-runs/windowing
    cd /data1/$USER/circuitsdp-runs/windowing
    sbatch windowing_level1.sbatch
    sbatch windowing_level2.sbatch

Output in the run directory: `windowing_N{N}_alice_*.csv` and `win-l{1,2}_<job>_<task>.out`.
Plot with `scripts/plot_windowing.py N RUNDIR` (figures go to `RUNDIR/plots/`).

Partition names and limits follow the ALICE wiki (cpu-short 4 h, cpu-medium
1 day, cpu-long 7 days); the layout changed in October 2025, so check
`sinfo -s` before submitting. The time and memory requests are estimates from
the N = 6 runs and were not tested on ALICE.
