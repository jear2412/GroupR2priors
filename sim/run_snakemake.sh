#!/bin/bash
# Cluster driver. Submit from the repository root with:
#     sbatch sim/run_snakemake.sh
# This job stays alive for the whole workflow and submits the per-rule jobs
# itself, so its --time must exceed the total wall time.
#SBATCH --job-name=grr2_sim
#SBATCH --time=48:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=5G
#SBATCH --output=snakemake_slurm-%j.out
#SBATCH --error=snakemake_slurm-%j.err

set -euo pipefail

# The engine hardcodes stan/models, stan/compiled and results/group_r2 relative
# to the repository root.
cd "$SLURM_SUBMIT_DIR"

module load triton/2024.1-gcc
module load mamba
# conda's activate hooks are not `set -u` safe: sim/env/etc/conda/activate.d/
# cmdstan_activate.sh starts with `export CMDSTAN_OLD=$CMDSTAN`, which aborts the
# whole job with "CMDSTAN: unbound variable" whenever CMDSTAN is not already set
# -- i.e. always, under sbatch's clean environment. Relax -u across activation
# only; `module load cmdstan` below sets the CMDSTAN this workflow actually uses.
set +u
source activate ./sim/env
set -u
module load gcc gmake binutils
module use /scratch/cs/bayes_ave/modulefiles
# LAST, so it overrides the CmdStan that conda's r-cmdstanr bundles.
module load cmdstan

# Deliberately no `module load r`: that would shadow the conda R and its packages.
# Same reason: a personal R_LIBS_USER (commonly exported from ~/.bashrc) puts
# packages built against the module R toolchain ahead of the conda library, and
# they fail to dyn.load here -- e.g. Matrix.so: undefined symbol libintl_dgettext.
unset R_LIBS_USER R_LIBS

if [[ -z "${CMDSTAN:-}" || "${CMDSTAN}" == "${CONDA_PREFIX}"* ]]; then
  echo "ERROR: CMDSTAN must point to the module CmdStan, but is '${CMDSTAN:-unset}'." >&2
  exit 1
fi
echo "Using module CmdStan: CMDSTAN=${CMDSTAN}"

export SIM_CONFIG="sim/config.yaml"

snakemake \
  -s sim/Snakefile \
  --configfile "$SIM_CONFIG" \
  --profile sim/slurm_profile/ \
  --cores 4 \
  -p all
