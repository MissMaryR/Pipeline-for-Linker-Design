#!/usr/bin/env python3
"""
python 3_submit_ligmpnn.py

Submits all LigMPNN_*.sh scripts found in the MPNN/ folder (or a specified
directory) using sbatch. Each script is submitted with its corresponding
.pdb file as the first argument (the script expects one PDB per call).

Usage
-----
    python submit_ligmpnn.py [--scripts-dir SCRIPTS_DIR] [--pdb-dir PDB_DIR]
                             [--dry-run]

Options
-------
--scripts-dir   Directory containing LigMPNN_*.sh scripts  (default: MPNN)
--pdb-dir       Directory to search for matching .pdb files (default: current dir)
--dry-run       Print sbatch commands without actually submitting

PDB matching
------------
For each LigMPNN_<name>.sh the script looks for <name>.pdb in --pdb-dir.
If no match is found it will warn and skip that script.

Example
-------
    python submit_ligmpnn.py
    python submit_ligmpnn.py --scripts-dir MPNN --pdb-dir pdbs/ --dry-run
"""

import argparse
import subprocess
import sys
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(
        description="Submit all LigMPNN_*.sh scripts in MPNN/ via sbatch."
    )
    parser.add_argument(
        "--scripts-dir",
        default="MPNN",
        help="Directory containing LigMPNN_*.sh scripts  (default: MPNN)",

    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Print sbatch commands without submitting",
    )
    args = parser.parse_args()

    scripts_dir = Path(args.scripts_dir)

    if not scripts_dir.exists():
        print(f"ERROR: Scripts directory not found: {scripts_dir}")
        sys.exit(1)

    scripts = sorted(scripts_dir.glob("LigMPNN_*.sh"))
    if not scripts:
        print(f"No LigMPNN_*.sh files found in {scripts_dir}/")
        sys.exit(0)

    print(f"Scripts dir : {scripts_dir.resolve()}")
    print(f"Mode        : {'DRY RUN' if args.dry_run else 'LIVE'}")
    print(f"Scripts     : {len(scripts)} found\n")

    submitted = 0
    skipped   = 0

    for script in scripts:
        # Derive the design name: LigMPNN_<name>.sh -> <name>
        # Strip the leading "LigMPNN_" prefix
        design_name = script.stem[len("LigMPNN_"):]

        pdb = scripts_dir / f"{design_name}.pdb"
        if not pdb.exists():
            print(f"  SKIP  {script.name}  (no matching PDB '{pdb.name}' in {scripts_dir})")
            skipped += 1
            continue

        cmd = ["sbatch", str(script.resolve()), f"MPNN/{pdb.name}"]

        if args.dry_run:
            print(f"  [DRY RUN]  {' '.join(cmd)}")
            submitted += 1
        else:
            result = subprocess.run(cmd, capture_output=True, text=True)
            if result.returncode == 0:
                job_id = result.stdout.strip()
                print(f"  SUBMITTED  {script.name}  ->  {job_id}")
                submitted += 1
            else:
                print(f"  FAILED     {script.name}")
                print(f"             {result.stderr.strip()}")
                skipped += 1

    print(f"\n{'Submitted' if not args.dry_run else 'Would submit'}: {submitted}  |  Skipped: {skipped}")


if __name__ == "__main__":
    main()
