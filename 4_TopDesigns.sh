#!/bin/bash --norc
# Generated with Siegel Lab HIVE Cluster Skill v1.1
#SBATCH --job-name=top_dsgns
#SBATCH --partition=high
#SBATCH --account=publicgrp
#SBATCH --requeue
#SBATCH --time=00:10:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --output=logs/out_topd_%j.out
#SBATCH --error=logs/err_topd_%j.err

set -euo pipefail

mkdir -p logs

##### Set variables #####
round=$(basename "$PWD")
NUM_RUNS=10          # Must match NUM_RUNS in LigMPNN.sh
MPNN_DIR="MPNN"      # Folder containing PDB files and LigMPNN_*.sh scripts
BASE_PATH="/quobyte/jbsiegelgrp/missmaryr/${round}/MPNN_outputs"  # ← path to MPNN_outputs on the cluster

NUM_CHAINS=1         # Number of chains for AF3 prediction
                     # 1 = monomer       -> id: ["A"]
                     # 2 = dimer         -> id: ["A","B"]
                     # 3 = homotrimer    -> id: ["A","B","C"]

# Build chain ID string based on NUM_CHAINS
case $NUM_CHAINS in
    1) CHAIN_IDS='"A"' ;;
    2) CHAIN_IDS='"A","B"' ;;
    3) CHAIN_IDS='"A","B","C"' ;;
    *) echo "ERROR: NUM_CHAINS must be 1, 2, or 3."; exit 1 ;;
esac

# ---------------------------------------------------------------------------
# Discover design names from PDB files in MPNN/
# Names must match the PDB filenames used in step 3 (e.g. MC2.pdb -> MC2)
# ---------------------------------------------------------------------------
design_names=()
for pdb in "${MPNN_DIR}"/*.pdb; do
    [[ -f "$pdb" ]] || continue
    design_names+=("$(basename "$pdb" .pdb)")
done

if [[ ${#design_names[@]} -eq 0 ]]; then
    echo "ERROR: No .pdb files found in ${MPNN_DIR}/. Make sure steps 1-3 ran successfully."
    exit 1
fi

echo "Discovered ${#design_names[@]} design(s): ${design_names[*]}"
echo ""

# ---------------------------------------------------------------------------
# Collect LigMPNN results across all designs and runs.
#
# For each PDB, LigMPNN.sh runs NUM_RUNS times, writing one .fa file per run:
#   $BASE_PATH/$MPNN_DIR/<design>_run<N>/seqs/<design>.fa
#
# Each .fa file contains:
#   line 1: reference sequence header
#   line 2: reference sequence
#   line 3: designed sequence header (with scores)
#   line 4: designed sequence
#
# We pick the best-scoring run for each PDB, then rank across PDBs.
# ---------------------------------------------------------------------------
results=()
total_fa_found=0
total_fa_missing=0
declare -A per_design_best   # best overall_confidence seen per design (PDB)
declare -A per_design_count  # how many runs were found per design

for design in "${design_names[@]}"; do
    per_design_count["$design"]=0

    for i in $(seq 1 $NUM_RUNS); do
        fa_file="${BASE_PATH}/${MPNN_DIR}/${design}_run${i}/seqs/${design}.fa"

        if [[ -f "$fa_file" ]]; then
            (( total_fa_found++ )) || true
            (( per_design_count["$design"]++ )) || true

            header=$(sed -n '3p' "$fa_file")
            seq=$(sed -n '4p' "$fa_file")

            overall_confidence=$(echo "$header" | grep -oP "(?<=overall_confidence=)[0-9.]+")
            id=$(echo "$header" | grep -oP "(?<=id=)[^,]+")
            T=$(echo "$header" | grep -oP "(?<=T=)[^,]+")
            seed=$(echo "$header" | grep -oP "(?<=seed=)[^,]+")
            ligand_confidence=$(echo "$header" | grep -oP "(?<=ligand_confidence=)[0-9.]+")
            seq_rec=$(echo "$header" | grep -oP "(?<=seq_rec=)[0-9.]+")

            # Store the sequence directly so we don't need to re-read the file later
            results+=("$overall_confidence ${design}_run${i} $design $id $T $seed $ligand_confidence $seq_rec $seq")

            # Track best overall_confidence per design (PDB)
            current_best="${per_design_best[$design]:-0}"
            if (( $(echo "$overall_confidence > $current_best" | bc -l) )); then
                per_design_best["$design"]="$overall_confidence"
            fi
        else
            (( total_fa_missing++ )) || true
        fi
    done
done

if [[ ${#results[@]} -eq 0 ]]; then
    echo "ERROR: No .fa files found. Check that 3_submit_ligmpnn.py completed successfully."
    exit 1
fi

total_designs_seen=${#per_design_best[@]}
echo "Scan complete: $total_fa_found .fa files found, $total_fa_missing missing, across $total_designs_seen unique designs."

# -----------------------------------------------------------------------
# Select top 5 by picking the BEST RUN per unique design (PDB), then
# ranking those per-design winners. This ensures 5 DISTINCT PDBs are chosen.
# -----------------------------------------------------------------------

# Step 1: for each unique design, keep only its best-scoring run entry
declare -A best_entry_per_design
while IFS= read -r entry; do
    conf=$(echo "$entry" | awk '{print $1}')
    fname=$(echo "$entry" | awk '{print $3}')   # column 3 is the design (PDB) name
    current="${best_entry_per_design[$fname]:-}"
    if [[ -z "$current" ]]; then
        best_entry_per_design["$fname"]="$entry"
    else
        current_conf=$(echo "$current" | awk '{print $1}')
        if (( $(echo "$conf > $current_conf" | bc -l) )); then
            best_entry_per_design["$fname"]="$entry"
        fi
    fi
done < <(printf "%s\n" "${results[@]}")

# Step 2: sort the per-design winners and take top 5
sorted_results=$(printf "%s\n" "${best_entry_per_design[@]}" | sort -k1,1nr | head -n 5)

# Build the full-scan summary table (all results, sorted)
all_sorted=$(printf "%s\n" "${results[@]}" | sort -k1,1nr)

# ---------------------------------------------------------------------------
# Save ranking summary
# ---------------------------------------------------------------------------
output_file="$(dirname "$BASE_PATH")/top_5_overall_confidence.txt"
mkdir -p "$(dirname "$output_file")"
{
    echo "====================================================="
    echo "  Top-5 Selection Summary  —  Round: ${round}"
    echo "  Generated: $(date)"
    echo "====================================================="
    echo ""
    echo "SCAN STATISTICS"
    echo "---------------"
    echo "  PDB designs scanned       : ${#design_names[@]}"
    echo "  LigMPNN runs per design   : $NUM_RUNS"
    echo "  Total .fa files expected  : $(( ${#design_names[@]} * NUM_RUNS ))"
    echo "  Total .fa files found     : $total_fa_found"
    echo "  Total .fa files missing   : $total_fa_missing"
    echo "  Unique designs with data  : $total_designs_seen"
    echo ""
    echo "SELECTION METHOD"
    echo "----------------"
    echo "  For each PDB, the run with the highest overall_confidence is selected"
    echo "  as that design's representative. The top 5 are then ranked by their"
    echo "  representative score, ensuring 5 DISTINCT designs are chosen."
    echo ""
    echo "TOP 5 RESULTS (one winner per unique design)"
    echo "---------------------------------------------"
    printf "%-6s %-22s %-12s %-8s %-8s %-8s %-20s %-10s %-8s\n" \
        "Rank" "Run" "Design" "OverConf" "LigConf" "SeqRec" "ID" "T" "Seed"
    echo "------  ----------------------  ------------  --------  --------  --------  --------------------  ----------  --------"
    rank=1
    echo "$sorted_results" | while IFS= read -r result; do
        conf=$(echo "$result"      | awk '{print $1}')
        run_label=$(echo "$result" | awk '{print $2}')
        design=$(echo "$result"    | awk '{print $3}')
        id=$(echo "$result"        | awk '{print $4}')
        T=$(echo "$result"         | awk '{print $5}')
        seed=$(echo "$result"      | awk '{print $6}')
        lig=$(echo "$result"       | awk '{print $7}')
        seqrec=$(echo "$result"    | awk '{print $8}')
        printf "%-6s %-22s %-12s %-8s %-8s %-8s %-20s %-10s %-8s\n" \
            "$rank" "$run_label" "$design" "$conf" "$lig" "$seqrec" "$id" "$T" "$seed"
        rank=$(( rank + 1 ))
    done
    echo ""
    echo "PER-DESIGN BEST CONFIDENCE SCORES (all designs)"
    echo "------------------------------------------------"
    printf "%-14s  %-10s  %-6s\n" "Design" "BestConf" "Runs"
    echo "--------------  ----------  ------"
    for fname in $(echo "${!per_design_best[@]}" | tr ' ' '\n' | sort); do
        printf "%-14s  %-10s  %-6s\n" \
            "$fname" "${per_design_best[$fname]}" "${per_design_count[$fname]}"
    done
    echo ""
    echo "FULL SCAN — ALL ENTRIES (sorted by overall_confidence desc)"
    echo "------------------------------------------------------------"
    printf "%-22s %-8s %-8s %-8s %-12s %-20s %-10s %-8s\n" \
        "Run" "OverConf" "LigConf" "SeqRec" "Design" "ID" "T" "Seed"
    echo "----------------------  --------  --------  --------  ------------  --------------------  ----------  --------"
    echo "$all_sorted" | while IFS= read -r result; do
        conf=$(echo "$result"      | awk '{print $1}')
        run_label=$(echo "$result" | awk '{print $2}')
        design=$(echo "$result"    | awk '{print $3}')
        id=$(echo "$result"        | awk '{print $4}')
        T=$(echo "$result"         | awk '{print $5}')
        seed=$(echo "$result"      | awk '{print $6}')
        lig=$(echo "$result"       | awk '{print $7}')
        seqrec=$(echo "$result"    | awk '{print $8}')
        printf "%-22s %-8s %-8s %-8s %-12s %-20s %-10s %-8s\n" \
            "$run_label" "$conf" "$lig" "$seqrec" "$design" "$id" "$T" "$seed"
    done
} > "$output_file"

echo "Top 5 summary written to: $output_file"

# ---------------------------------------------------------------------------
# Write top 5 AlphaFold3 JSON files for validation
# ---------------------------------------------------------------------------
output_dir="$(dirname "$BASE_PATH")/top_5_af3_inputs"
mkdir -p "$output_dir"

rank=1
echo "$sorted_results" | while IFS= read -r result; do
    # Column 9 is the designed sequence, stored directly during the scan above.
    # For symmetric multimers LigMPNN joins chains with ':', e.g. "AAAA:AAAA:AAAA".
    # Take only the first chain (everything before the first ':') as the monomer sequence.
    full_seq=$(echo "$result" | awk '{print $9}')
    monomer_seq="${full_seq%%:*}"
    actual_len=${#monomer_seq}

    if [[ "$monomer_seq" == *:* ]]; then
        echo "ERROR: top_${rank} monomer_seq still contains ':'. Aborting."
        exit 1
    fi
    if [[ $actual_len -eq 0 ]]; then
        echo "ERROR: top_${rank} got empty sequence from results. Check .fa file parsing."
        exit 1
    fi

    name="${round}_${rank}"
    json_file="${output_dir}/top_${rank}.json"
    cat > "$json_file" << JSONEOF
{
  "name": "${name}",
  "sequences": [
    {
      "protein": {
          "id": [${CHAIN_IDS}],
        "sequence": "${monomer_seq}"
      }
    }
  ],
  "modelSeeds": [1],
  "dialect": "alphafold3",
  "version": 1
}
JSONEOF

    echo "Created: $json_file (${actual_len} residues, ${NUM_CHAINS} chain(s))"
    rank=$(( rank + 1 ))
done

echo "Done. Top 5 AlphaFold3 JSON files saved to: $output_dir"

# ---------------------------------------------------------------------------
# Auto-submit AF3 array job for top 5 validation JSONs
# ---------------------------------------------------------------------------
AF3_SCRIPT=""
for candidate_dir in "${SLURM_SUBMIT_DIR:-}" "$PWD" "$(dirname "$0")"; do
    if [[ -n "$candidate_dir" && -f "$candidate_dir/1_submit_af3_bulk.py" ]]; then
        AF3_SCRIPT="$candidate_dir/1_submit_af3_bulk.py"
        break
    fi
done

if [[ -z "$AF3_SCRIPT" ]]; then
    echo ""
    echo "WARNING: 1_submit_af3_bulk.py not found — skipping auto-submission."
    echo "  To submit manually: python 1_submit_af3_bulk.py $output_dir"
else
    echo ""
    echo "Found AF3 submitter: $AF3_SCRIPT"
    echo "Submitting AF3 array job for top 5 validation JSONs..."
    python "$AF3_SCRIPT" "$output_dir"
fi
