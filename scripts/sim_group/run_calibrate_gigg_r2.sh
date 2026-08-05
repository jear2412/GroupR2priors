#!/bin/bash
# Cluster driver for the GIGG -> GRR2 R2 calibration.
#
# Submit from the repository root, passing the design as flags:
#
#     sbatch scripts/sim_group/run_calibrate_gigg_r2.sh --G=50    # p = 500 block
#     sbatch scripts/sim_group/run_calibrate_gigg_r2.sh --G=10    # p = 100 block
#
# Everything after the script name is forwarded to calibrate_gigg_r2.R, so any
# of its options (--n_search, --n_eval, --aG, --seed, --method, --no-checks)
# work here too. Outputs are stamped with the design and land in
# scripts/sim_group/plots/.
#
# The cost per objective evaluation scales with G * p_g, so the p = 500 block is
# ~5x the p = 100 one; the time below is sized for G = 50 with room to spare.
#SBATCH --job-name=gigg_calib
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --output=calibrate_gigg_slurm-%j.out
#SBATCH --error=calibrate_gigg_slurm-%j.err

set -euo pipefail

# The script writes to scripts/sim_group/plots/ relative to the repository root.
# Under sbatch, $0 is SLURM's spooled copy of this file (/var/spool/slurmd/...),
# so a path derived from it points nowhere useful -- use the submit directory,
# as sim/run_snakemake.sh does. The fallback covers running this with bash.
cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")/../..}"

if [[ ! -x sim/env/bin/Rscript ]]; then
  echo "ERROR: no sim/env/bin/Rscript under $PWD -- submit from the repository root." >&2
  exit 1
fi

# The conda R is self-contained and this script needs nothing from CmdStan, so
# no `module load` is required. A personal R_LIBS_USER (commonly exported from
# ~/.bashrc) would put packages built against the module R toolchain ahead of the
# conda library, and they fail to dyn.load here -- e.g. Matrix.so: undefined
# symbol libintl_dgettext.
unset R_LIBS_USER R_LIBS

# Only the grid stage is parallel; the local refine that follows is serial.
CORES="${SLURM_CPUS_PER_TASK:-1}"

echo "Running on $(hostname) in $PWD, ${CORES} core(s), started $(date)"

sim/env/bin/Rscript scripts/sim_group/calibrate_gigg_r2.R \
  --n_cores="${CORES}" \
  "$@"

echo "Finished $(date)"
