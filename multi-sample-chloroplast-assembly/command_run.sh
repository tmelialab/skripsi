#!/bin/bash
#SBATCH --job-name=plastome_nextflow
#SBATCH --partition=short
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=24:00:00
#SBATCH --output=logs/nextflow_%j.out
#SBATCH --error=logs/nextflow_%j.err

set -euo pipefail

cd "${SLURM_SUBMIT_DIR}"

echo "========================================"
echo "NEXTFLOW PIPELINE"
echo "SLURM Job ID : ${SLURM_JOB_ID}"
echo "Node         : $(hostname)"
echo "Mulai        : $(date)"
echo "========================================"

# Muat modul Nextflow
module load bioinformatics/nextflow/26.04.6

# Jalankan pipeline
nextflow run main.nf \
    --samples "2_1,2_2,2_3" \
    --reference "2_2" \
    --outdir "${PWD}/results" \
    --run_id "3_sampel" \
    -resume

echo "========================================"
echo "PIPELINE SELESAI"
echo "Selesai: $(date)"
echo "========================================"


