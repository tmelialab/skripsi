#!/bin/bash
#SBATCH --job-name=extract_llm_dataset
#SBATCH --output=output_%j.log
#SBATCH --error=error_%j.log
#SBATCH --partition=short
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=08:00:00

unset PYTHONHOME
unset PYTHONPATH

export HF_HUB_OFFLINE=1
export TRANSFORMERS_OFFLINE=1
export HF_DATASETS_OFFLINE=1

source $HOME/miniconda/etc/profile.d/conda.sh
conda activate env_skripsi

python -u ekstraksi_function_qwen.py
