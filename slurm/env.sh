# Environment shared by the ALICE (Leiden) job scripts. Sourced by setup.sh and
# every *.sbatch file; override any variable by exporting it before sbatch.
#
#   CIRCUITSDP_DIR        the code checkout (required; sbatch passes it on to the job)
#   JULIA_MODULE          module to load (e.g. Julia/1.12.x); empty: use the
#                         julia on PATH (e.g. installed with juliaup)
#   JULIA_DEPOT_PATH      package depot; home quota is small, so put it on data storage
#   MOSEKLM_LICENSE_FILE  Mosek licence (copy mosek.lic there)
#
# Jobs run in their submit directory, which must be the run directory holding
# the .sbatch file (outside $HOME and outside the code); data and logs go there.

[ -n "${CIRCUITSDP_DIR:-}" ] && [ -f "$CIRCUITSDP_DIR/Project.toml" ] ||
    { echo "set CIRCUITSDP_DIR to the code checkout (got '${CIRCUITSDP_DIR:-}')" >&2; exit 1; }
CIRCUITSDP_DIR="$(cd "$CIRCUITSDP_DIR" && pwd -P)"
export CIRCUITSDP_DIR

: "${JULIA_MODULE:=}"
: "${JULIA_DEPOT_PATH:=/data1/$USER/julia-depot}"
: "${MOSEKLM_LICENSE_FILE:=$HOME/mosek/mosek.lic}"
export JULIA_DEPOT_PATH MOSEKLM_LICENSE_FILE

if [ -n "$JULIA_MODULE" ]; then
    module purge
    module load "$JULIA_MODULE"
fi
command -v julia >/dev/null || { echo "julia not found: set JULIA_MODULE or install juliaup" >&2; exit 1; }
[ -f "$MOSEKLM_LICENSE_FILE" ] || echo "warning: no Mosek licence at $MOSEKLM_LICENSE_FILE (use --solver scs)" >&2

# Mosek's interior-point solver is multithreaded; Julia itself runs single-threaded
export JULIA_NUM_THREADS=1
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
export OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"

# inside a job: check the run directory, then work there
if [ -n "${SLURM_JOB_ID:-}" ]; then
    RUNDIR="$(cd "$SLURM_SUBMIT_DIR" && pwd -P)"
    case "$RUNDIR/" in
        "$(cd "$HOME" && pwd -P)"/*) echo "submitted from $RUNDIR: submit from a data directory, not from \$HOME" >&2; exit 1 ;;
        "$CIRCUITSDP_DIR"/*) echo "submitted from $RUNDIR: submit from a run directory outside the code" >&2; exit 1 ;;
    esac
    jobscript="$(command -v scontrol >/dev/null && scontrol show job "$SLURM_JOB_ID" | sed -n 's/^ *Command=\([^ ]*\).*/\1/p')"
    if [ -n "$jobscript" ] && [ "$(cd "$(dirname "$jobscript")" && pwd -P)" != "$RUNDIR" ]; then
        echo "job script $jobscript is not in the submit directory $RUNDIR: cd there before sbatch" >&2; exit 1
    fi
    cd "$RUNDIR" || exit 1
    echo "code $CIRCUITSDP_DIR ($(git -C "$CIRCUITSDP_DIR" rev-parse --short HEAD 2>/dev/null)), run directory $RUNDIR"
fi
