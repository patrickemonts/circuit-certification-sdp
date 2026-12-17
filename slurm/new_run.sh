#!/bin/bash
# Create a run directory on data storage and copy the job scripts into it.
# Submit from there; data (CSV) and logs are written next to the .sbatch files.
#
#   bash $CIRCUITSDP_DIR/slurm/new_run.sh /data1/$USER/circuitsdp-runs/windowing
#   cd /data1/$USER/circuitsdp-runs/windowing && sbatch windowing_level1.sbatch
set -euo pipefail
[ $# -eq 1 ] || { echo "usage: $0 RUNDIR" >&2; exit 1; }
src="$(cd "$(dirname "$0")" && pwd -P)"
dst="$(realpath -m "$1")"
case "$dst/" in
    "$(cd "$HOME" && pwd -P)"/*) echo "$dst is in \$HOME: use a data directory" >&2; exit 1 ;;
    "$(cd "$src/.." && pwd -P)"/*) echo "$dst is inside the code checkout: use a separate directory" >&2; exit 1 ;;
esac
mkdir -p "$dst"
cp -i "$src"/*.sbatch "$dst"/
echo "copied $(ls "$src"/*.sbatch | xargs -n1 basename | tr '\n' ' ')to $dst"
echo "next: cd $dst && sbatch <file>.sbatch   (with CIRCUITSDP_DIR exported)"
