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
source activate ./sim/env
module load gcc gmake binutils
module use /scratch/cs/bayes_ave/modulefiles
# LAST, so it overrides the CmdStan that conda's r-cmdstanr bundles.
module load cmdstan

# Deliberately no `module load r`: that would shadow the conda R and its packages.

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
  all
