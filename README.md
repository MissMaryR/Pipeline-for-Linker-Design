# GGS Linker Redesign Pipeline

A semi-automated pipeline for redesigning flexible linkers in fusion proteins using AlphaFold 3 (AF3) for structure prediction and LigMPNN for sequence design. The pipeline runs on the Siegel Lab HIVE HPC cluster (SLURM).

---

## Overview

This pipeline takes fusion protein designs encoded as AF3 JSON files, predicts their structures, automatically detects the GGS linker region, generates LigMPNN jobs to redesign the linker sequence, and selects the top 5 redesigned sequences for AF3 validation.

```
AF3 JSON files
      │
      ▼
1_submit_af3_bulk.py          ← submit structure predictions to HIVE
      │
      ▼
AF3 output (.cif files)
      │  [manual: convert CIFs → PDBs, save to MPNN/]
      ▼
2_generate_ligmpnn_scripts.py ← auto-detect linkers, generate LigMPNN scripts
      │
      ▼
MPNN/ folder (PDBs + LigMPNN_*.sh scripts)
      │  [manual: upload MPNN/ + 3_submit_ligmpnn.py + 4_TopDesigns.sh to cluster]
      ▼
3_submit_ligmpnn.py           ← submit all LigMPNN jobs to HIVE
      │
      ▼
4_TopDesigns.sh                     ← rank designs, write top 5 AF3 JSONs, re-submit AF3
```

---

## Files in This Repository

| File | Description |
|------|-------------|
| `1_submit_af3_bulk.py` | Submits AF3 structure predictions as a SLURM array job |
| `2_generate_ligmpnn_scripts.py` | Detects linkers in AF3 JSON files and generates per-design LigMPNN SLURM scripts |
| `3_submit_ligmpnn.py` | Submits all LigMPNN scripts in the MPNN/ folder via sbatch |
| `4_TopDesigns.sh` | Scans LigMPNN outputs, selects the top 5 designs by confidence, writes AF3 validation JSONs, and re-submits AF3 |
| `LigMPNN.sh` | Template SLURM script for LigMPNN — edit this before running step 2 |

---

## Step-by-Step Instructions

### Prerequisites

- Access to the Siegel Lab HIVE cluster
- AF3 input JSON files formatted for AlphaFold 3 (one JSON per design)
- Each JSON should follow the AF3 format with a `sequences` field containing a `protein` entry

---

### Step 1 — Submit AlphaFold 3 predictions

From the cluster, run:

```bash
python 1_submit_af3_bulk.py <directory_containing_json_files>
```

This script:
- Finds all `.json` files in the specified directory
- Writes a SLURM array job script (`af3_array_job.sbatch`) and submits it
- Caps concurrency at 20 simultaneous tasks
- Saves outputs to `<directory>/<directory_name>_output/`
- Writes logs to `<directory>/logs/`

Each AF3 run produces a folder containing `.cif` structure files and confidence JSON files.

---

### Manual step — Convert CIF outputs to PDB and move to MPNN/

After AF3 finishes, convert the `.cif` structure files you want to redesign into `.pdb` format. Save the PDB files into the `MPNN/` folder in your working directory. The PDB filename should match the design name from the original JSON (e.g., `MC2.pdb` for a design named `MC2`).

You can use tools like PyMOL, ChimeraX, or `gemmi` to convert CIF → PDB.

---

### Step 2 — Generate LigMPNN scripts

Before running this step, open `LigMPNN.sh` and update the output path on this line to point to your own directory on the cluster:

```bash
out_folder="/quobyte/jbsiegelgrp/username/${round}/MPNN_outputs/${filename}_run${i}"
```

Replace `username` with your cluster username (and adjust the path as needed).

Then, from the directory containing your AF3 JSON files and the `LigMPNN.sh` template, run:

```bash
python 2_generate_ligmpnn_scripts.py
```

This script:
- Reads every `.json` file in the current directory
- Extracts the protein sequence from the AF3 JSON
- Detects the linker region as the longest contiguous run of linker-like residues (G, S, A, E — covering GGS, G4S, EAAAK-type linkers), requiring a minimum of 5 consecutive residues
- Generates a customized `LigMPNN_<name>.sh` script for each design, with `--redesigned_residues` automatically set to target the detected linker
- Writes all generated scripts to the `MPNN/` folder

**Optional arguments:**

```bash
python 2_generate_ligmpnn_scripts.py \
    --template LigMPNN.sh \       # path to the template (default: LigMPNN.sh)
    --out-dir MPNN \              # output directory for scripts (default: MPNN)
    --min-linker 5 \              # minimum linker length to detect (default: 5)
    --linker-chars GSAE           # residues counted as linker-like (default: GSAE)
```

---

### Manual step — Upload to the cluster

Upload the entire `MPNN/` folder (containing the PDB files and the generated `LigMPNN_*.sh` scripts), `3_submit_ligmpnn.py`, and `4_TopDesigns.sh` to the cluster. Keep them together in the same working directory.

---

### Step 3 — Submit LigMPNN jobs

From the cluster, in the directory containing `MPNN/` and `3_submit_ligmpnn.py`, run:

```bash
python 3_submit_ligmpnn.py
```

This script:
- Finds all `LigMPNN_*.sh` scripts in the `MPNN/` folder
- Matches each script to its corresponding `.pdb` file (also in `MPNN/`)
- Submits each script via `sbatch`, passing the PDB as an argument
- Skips any script that does not have a matching PDB file

**Optional arguments:**

```bash
python 3_submit_ligmpnn.py \
    --scripts-dir MPNN \   # directory containing LigMPNN_*.sh files (default: MPNN)
    --dry-run              # print sbatch commands without actually submitting
```

LigMPNN outputs will be written to the path specified in `LigMPNN.sh` (`MPNN_outputs/<design>_run<N>/`).

---

### Step 4 — Select top 5 and submit AF3 validation

Before running this step, open `4_TopDesigns.sh` and set `BASE_PATH` to the `MPNN_outputs` directory on the cluster — this is the same path you set in `LigMPNN.sh`, with `${round}/MPNN_outputs` appended:

```bash
BASE_PATH="/quobyte/jbsiegelgrp/username/${round}/MPNN_outputs"  # ← must match LigMPNN.sh output path
```

Also confirm that `NUM_RUNS` matches the value in `LigMPNN.sh` (default: 10). Then submit:

```bash
sbatch 4_TopDesigns.sh
```

This script:
- Discovers all designs by reading the PDB files in `MPNN/`
- Scans all LigMPNN output `.fa` files for every design and run
- For each design, picks the run with the highest `overall_confidence` as its representative
- Ranks those per-design winners and selects the top 5 distinct designs
- Writes a summary table to `$BASE_PATH/$round/top_5_overall_confidence.txt` with full scores (overall confidence, ligand confidence, sequence recovery) for all runs
- Writes 5 new AF3-format JSON files to `$BASE_PATH/$round/top_5_af3_inputs/`
- Automatically re-submits those JSONs to AF3 via `1_submit_af3_bulk.py` for structural validation

If `1_submit_af3_bulk.py` is not found at submission time, the script will print the manual command to run instead.

---

## Notes

- The `LigMPNN.sh` template runs **10 LigMPNN passes** per design by default (`NUM_RUNS=10`) with a bias toward G and S residues (`--bias_AA "G:2.0,S:2.0"`). Adjust these in the template as needed before running step 2. Make sure `NUM_RUNS` in `4_TopDesigns.sh` matches. A bias of 2.0 is a moderate boost; 5.0+ is a strong push toward that AA.
- `4_TopDesigns.sh` defaults to `NUM_CHAINS=1` (monomer). If your fusion protein is a multimer, update this before submitting.
- If your linker uses residues outside of G, S, A, and E (e.g., a purely polyglycine linker), use `--linker-chars` to extend the detection alphabet.
- If linker detection picks up the wrong region, try adjusting `--min-linker` to increase the minimum required run length.
