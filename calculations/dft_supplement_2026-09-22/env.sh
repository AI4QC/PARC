#!/usr/bin/env bash
# Site-specific environment. This file is sourced on login and compute nodes.
# Add your site's module load commands here if ORCA/MPI are not already in PATH.
# For an absolute executable path, edit "orca" in server.json.
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
