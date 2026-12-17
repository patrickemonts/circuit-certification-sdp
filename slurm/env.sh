# Environment shared by the ALICE (Leiden) job scripts. Sourced by setup.sh and
# every *.sbatch file; override any variable by exporting it before sbatch.
#
#   JULIA_MODULE          module to load (e.g. Julia/1.12.x); empty: use the
#                         julia on PATH (e.g. installed with juliaup)
#   JULIA_DEPOT_PATH      package depot; home quota is small, so put it on data storage
#   MOSEKLM_LICENSE_FILE  Mosek licence (copy mosek.lic there)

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

# repository root (the sbatch files are submitted from there)
REPO="${SLURM_SUBMIT_DIR:-$(pwd)}"
cd "$REPO" || exit 1
mkdir -p results slurm/logs
