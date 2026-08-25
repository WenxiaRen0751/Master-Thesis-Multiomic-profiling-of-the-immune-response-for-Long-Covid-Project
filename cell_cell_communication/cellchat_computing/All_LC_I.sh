#!/bin/bash
#SBATCH -A sens2020504
#SBATCH -J All_LC_I
#SBATCH -t 08:00:00
#SBATCH -p node
#SBATCH --ntasks 1
#SBATCH --mem=220G
#SBATCH -o /home/wenxia/BINP51/cellchat_computing/All_LC_I.out
#SBATCH -e /home/wenxia/BINP51/cellchat_computing/All_LC_I.err

module load R/4.3.1
module load R_packages/4.3.1
Rscript /home/wenxia/BINP51/cellchat_computing/All_LC_I.R


