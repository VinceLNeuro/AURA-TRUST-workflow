#!/usr/bin/env bash
#SBATCH --job-name=fig2EH_heldout
#SBATCH --clusters=htc
#SBATCH --account=hpark
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=200G
#SBATCH --time=24:00:00
#SBATCH --chdir=/ix/hpark/tvl/AURA-TRUST-workflow
#SBATCH --output=fig2E-H_heldout_%j.log

# Build the CD4 and CD8 held-out mappings from GSE206325.
# Inputs are under figures/data/GSE206325/.
# Outputs are under figures/figure_02/output/GSE206325_TRUST_validation_heldout/.

set -e -o pipefail

module purge
module load r/4.6.0

time -p Rscript figures/figure_02/scripts/fig2E-H_gse206325_trust_validation.R
