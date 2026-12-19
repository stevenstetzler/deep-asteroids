#!/bin/bash
# Submit from this directory: sbatch ephemeris_survey.sbatch  (about 5 min on 32 CPUs)
#SBATCH --job-name=eph-survey
#SBATCH --partition=compute-bigmem
#SBATCH --account=astro
#SBATCH --nodes=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=48G
#SBATCH --time=01:00:00
#SBATCH --output=%x-%j.out
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
cd "$SLURM_SUBMIT_DIR"
echo "start $(date) on $(hostname -s) with $SLURM_CPUS_PER_TASK CPUs"
time ../../../.venv/bin/python -W ignore ephemeris_survey.py analyze
echo "end $(date)"
