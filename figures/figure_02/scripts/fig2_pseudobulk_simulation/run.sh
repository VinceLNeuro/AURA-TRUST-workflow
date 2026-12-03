#!/usr/bin/env bash

######## Slurm resource allocation ########
#SBATCH --job-name=sigNATURE_sim
#SBATCH --cluster=htc
#SBATCH --time=4:00:00
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=200G

#SBATCH --account=hpark
#SBATCH --mail-user=til177@pitt.edu
#SBATCH --mail-type=END,FAIL

#SBATCH --output=./%x_slurm%A.out

######## Load software into environment ########
set -ev
module purge
module load r/4.6.0

Rscript --vanilla run_sigNATURE_simulation.R

