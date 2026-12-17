#!/bin/bash
# One-time setup on the ALICE login node: install and precompile the packages
# so that the compute jobs do not compile in parallel into the same depot.
#
#   export CIRCUITSDP_DIR=/data1/$USER/certificate-time-sdp
#   bash $CIRCUITSDP_DIR/slurm/setup.sh
set -euo pipefail
source "$(dirname "$0")/env.sh"
julia --version
julia --project="$CIRCUITSDP_DIR" -e 'using Pkg; Pkg.instantiate(); Pkg.precompile()'
julia --project="$CIRCUITSDP_DIR" -e 'using CircuitSDP, MosekTools, Mosek; println("Mosek ", Mosek.getversion())'
