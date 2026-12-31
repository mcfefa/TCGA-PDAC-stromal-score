#!/bin/bash
#SBATCH --job-name=pdac_stroma
#SBATCH --cpus-per-task=1
#SBATCH --mem=4gb
#SBATCH --time=00:15:00
#SBATCH --output=pdac_%j.out

set -e
module load R
Rscript survival_reconstructed.R
Rscript fix_univariable_forest.R
Rscript figure1A_scores.R
mkdir -p ./results
mv Figure_1* cox_estimate_refined_results.csv reconstructed_scores.csv ./results/
Rscript -e 'sessionInfo()' > ./results/sessionInfo.txt
