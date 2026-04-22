#!/bin/bash --norc
# Generated with Siegel Lab HIVE Cluster Skill v1.1
#SBATCH --job-name=LigMPNN_MC2_56
#SBATCH --partition=gpu-a100
#SBATCH --account=genome-center-grp
#SBATCH --time=00:15:00
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --output=logs/out_ligandMPNN_%A_%a.out
#SBATCH --error=logs/err_ligandMPNN_%A_%a.err

set -euo pipefail

##### Set variables #####
NUM_RUNS=10             # LigandMPNN runs per design

# Accept PDB filename as first argument
if [[ -z "${1:-}" ]]; then
    echo "Usage: sbatch $0 <pdb_filename>"
    echo "Example: sbatch $0 my_design.pdb"
    exit 1
fi

INPUT_PDB="$1"
pdb_file="$(pwd)/${INPUT_PDB}"

if [[ ! -f "$pdb_file" ]]; then
    echo "Error: $pdb_file not found."
    exit 1
fi

filename="${INPUT_PDB%.pdb}"   # strip .pdb extension for output naming
round=$(basename "$PWD")

export TORCH_HOME=/quobyte/jbsiegelgrp/software/LigandMPNN/.cache

mkdir -p logs

eval "$(conda shell.bash hook)"
conda activate /quobyte/jbsiegelgrp/software/envs/ligandmpnn_env

LIGAND_MPNN_DIR="/quobyte/jbsiegelgrp/software/LigandMPNN"
cd "$LIGAND_MPNN_DIR"

for i in $(seq 1 $NUM_RUNS); do
    out_folder="/quobyte/jbsiegelgrp/username/${round}/MPNN_outputs/${filename}_run${i}"

    python run.py \
        --model_type "ligand_mpnn" \
        --pdb_path "$pdb_file" \
        --out_folder "$out_folder" \
        --redesigned_residues "A447 A448 A449 A450 A451 A452 A453 A454 A455 A456 A457 A458 A459 A460 A461 A462 A463 A464 A465 A466 A467 A468 A469 A470 A471 A472 A473 A474 A475 A476 A477 A478 A479 A480 A481" \
        --bias_AA "G:2.0,S:2.0"
done
