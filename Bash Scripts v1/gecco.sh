#!/bin/bash
#SBATCH --account=def-grandha8-ab_cpu
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --job-name=gecco
#SBATCH --output=Nlogs/gecco_%A_%a.log
#SBATCH --array=0-261

mkdir -p Nlogs Ngeccores

source ~/miniconda3/bin/activate
conda activate gecco

BAKTA=/home/nadira/projects/def-grandha8-ab/nadira/bakta/Nbaktares
FILES=($BAKTA/*/*.gbff)
f=${FILES[$SLURM_ARRAY_TASK_ID]}
SAMPLE=$(basename $f .gbff)
mkdir -p Ngeccores/${SAMPLE}

gecco run \
    --genome $f \
    --cds-feature CDS \
    --output Ngeccores/${SAMPLE} \
    --jobs 8