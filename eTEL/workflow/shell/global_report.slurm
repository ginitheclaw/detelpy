#!/bin/bash
#SBATCH -J Global_Report_Singularity
#SBATCH -o out-%A.out
#SBATCH -e err-%A.err
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=02:00:00

INPUT_DIR='/projects/hpcsupport/moon/projects/darkproteome'

PRIDE_DIR='/projects/darkproteome/PRIDE'

cd ${INPUT_DIR}

singularity run --writable-tmpfs --bind ${PRIDE_DIR}:/input /projects/atplab/local_software/fragpipe.sif create_report -d /input/s228c_orf_cds.fasta -s /input/yeast_results_ionquant_with_report