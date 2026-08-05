#!/usr/bin/env bash
# Minimal end-to-end run: 2 conditions x 3 models x 1 rep, 100 warmup / 100
# sampling iterations. Takes a few minutes on a laptop.
#
#   bash sim/smoketest.sh          # run it
#   bash sim/smoketest.sh -n -p    # dry run (extra args are passed through)

set -euo pipefail

# The engine hardcodes stan/models, stan/compiled and results/group_r2 relative
# to the repository root, so Snakemake must run from there.
cd "$(dirname "$0")/.."

# The conda R is self-contained. A personal R_LIBS_USER (commonly exported from
# ~/.bashrc) puts packages built against the module R toolchain ahead of it, and
# they fail to dyn.load here -- e.g. Matrix.so: undefined symbol libintl_dgettext.
unset R_LIBS_USER R_LIBS

# Both must point at the same file: --configfile drives the DAG, $SIM_CONFIG is
# what the R scripts read (see sim/R/helpers.R).
export SIM_CONFIG="sim/config_smoketest.yaml"

snakemake -s sim/Snakefile --configfile "$SIM_CONFIG" --cores 4 --unlock 2>/dev/null || true

snakemake \
  -s sim/Snakefile \
  --configfile "$SIM_CONFIG" \
  --cores 4 \
  all \
  "$@"
