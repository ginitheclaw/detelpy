#!/bin/bash
#SBATCH -J Report_Singularity
#SBATCH --array 0-282
#SBATCH -o out-%A.out
#SBATCH -e err-%A.err
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=02:00:00

INPUT_DIR='/projects/hpcsupport/moon/projects/darkproteome'

SEARCH_RES_DIR='open_search_ionquant'
BASE_DIR='/projects/darkproteome/PRIDE'
ORGANISM_DIR=${BASE_DIR}/yeast
OUTPUTFOLDER="yeast_results_ionquant_with_report"
RAW_FOLDERS=($( ls -d $ORGANISM_DIR/*))
RAW_FOLDER=$( basename ${RAW_FOLDERS[$SLURM_ARRAY_TASK_ID]} )

cd ${INPUT_DIR}

singularity run --writable-tmpfs --bind ${ORGANISM_DIR}:/input --bind ${BASE_DIR}:/output /projects/atplab/local_software/fragpipe.sif create_dataset_report -s ${SEARCH_RES_DIR} -r /input/${RAW_FOLDER}/ -o /output/${OUTPUTFOLDER}