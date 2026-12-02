#!/bin/bash
#SBATCH --account=def-vasilisa_cpu
#SBATCH --time=00:05:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --output=logs/%x_%j.out

set -e
cd /project/6033734/homo_pilot
module load StdEnv/2023 gcc/12.3 python/3.11.5 arrow/25.0.0 bcftools/1.22 samtools/1.22.1
source .venv/bin/activate
exec python3 "$@"
