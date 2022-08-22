#!/bin/bash

ORGANISM_DIR='/projects/darkproteome/PRIDE/yeast'

RAW_FOLDERS=($( ls -d $ORGANISM_DIR/*))
SIZE=$((${#RAW_FOLDERS[@]} - 1))
sed -i "3s&.*&#SBATCH --array 0-${SIZE}&" "report.slurm"
