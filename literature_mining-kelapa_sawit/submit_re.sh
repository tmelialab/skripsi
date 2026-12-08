#!/bin/bash
#SBATCH --job-name=llm_relation_extraction
#SBATCH --output=output_re_%j.log
#SBATCH --error=error_re_%j.log
#SBATCH --partition=short
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=24:00:00

unset PYTHONHOME
unset PYTHONPATH

export HF_HUB_OFFLINE=1
export TRANSFORMERS_OFFLINE=1
export HF_DATASETS_OFFLINE=1

source $HOME/miniconda/etc/profile.d/conda.sh
conda activate env_skripsi

python -u representasi_semantik+cosine+relation_extraction.py
