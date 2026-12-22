#!/bin/bash
# Validate the PyroStack release in /dfs10/jranders_lab2/projects/PyroStack/output/cubes with src/validate_dataset.py.
# Run from the FireCube project folder (the PyroStack folder is read-only for this account):
#   cd /dfs10/jranders_lab2/projects/FireCube
#   sbatch src/validate_pyrostack.sbatch                                   # all fires
#   sbatch src/validate_pyrostack.sbatch --max-fires=10 --results-dir=output/pyrostack_validation_test10   # test
# Extra arguments are passed to validate_dataset.py and override the defaults below.
#SBATCH --job-name=validate_pyrostack
#SBATCH --partition=standard
#SBATCH --account=JRANDERS_LAB
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --time=08:00:00
#SBATCH --output=logs/validate_pyrostack_%j.out
#SBATCH --error=logs/validate_pyrostack_%j.err

set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1   # one thread per worker process

PYTHON=/opt/apps/anaconda/2024.06/bin/python
DATASET=/dfs10/jranders_lab2/projects/PyroStack/output/cubes
DECISIONS=/dfs10/jranders_lab2/projects/FireCube/output/cubes_trimmed_filter0.5_4_96_decisions.csv
RESULTS=/dfs10/jranders_lab2/projects/FireCube/output/pyrostack_validation

echo "Job $SLURM_JOB_ID on $(hostname), $SLURM_CPUS_PER_TASK CPUs, started $(date)"
"$PYTHON" src/validate_dataset.py \
    --dataset-dir="$DATASET" \
    --decisions="$DECISIONS" \
    --results-dir="$RESULTS" \
    --n-workers="$SLURM_CPUS_PER_TASK" \
    "$@" && status=0 || status=$?
echo "Finished $(date) with exit code $status (1 = some error-level check failed)"
exit 0
