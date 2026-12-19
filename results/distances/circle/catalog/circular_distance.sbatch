#!/bin/bash
# Submit from this directory: sbatch circular_distance.sbatch  (about 6 min on 32 CPUs; set PY to use another Python)
#SBATCH --job-name=circ-dist
#SBATCH --partition=compute-bigmem
#SBATCH --account=astro
#SBATCH --nodes=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=48G
#SBATCH --time=01:00:00
#SBATCH --output=%x-%j.out
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
cd "$SLURM_SUBMIT_DIR"
PY=${PY:-../../../../.venv/bin/python}  # any Python with numpy, scipy, astropy, matplotlib
echo "start $(date) on $(hostname -s) with $SLURM_CPUS_PER_TASK CPUs"
time $PY -W ignore circular_distance.py estimate
time $PY -W ignore circular_distance.py truth
time $PY -W ignore circular_distance.py calibrate > circular_distance.txt
$PY root_choice.py > root_choice.txt
echo "end $(date)"
