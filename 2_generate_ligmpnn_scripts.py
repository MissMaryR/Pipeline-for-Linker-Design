#!/usr/bin/env python3
"""
python 2_generate_ligmpnn_scripts.py

For every AlphaFold3-style JSON in the current directory:
  1. Extracts the full protein sequence from chain A (or whichever chain is present).
  2. Detects the synthetic linker between the two fused protein domains by finding
     the longest continuous run of "linker-like" residues (G, S, A, E — the amino
     acids most commonly used in flexible/rigid linkers such as GGS, G4S, EAAAK, etc.).
     A minimum run length of 5 residues is required to avoid false positives from
     short GS stretches inside globular domains.
  3. Generates a customised copy of the provided LigMPNN SLURM template, updating
     only --job-name and --redesigned_residues to target the detected linker.

Usage
-----
    python generate_ligmpnn_scripts.py [--template TEMPLATE] [--out-dir OUT_DIR]
                                       [--min-linker MIN_LINKER]
                                       [--linker-chars LINKER_CHARS]

Options
-------
--template      LigMPNN SLURM template script  (default: LigMPNN.sh)
--out-dir       Directory for generated scripts (default: current directory)
--min-linker    Minimum run length to call a linker (default: 5)
--linker-chars  Amino-acid characters that count as linker residues
                (default: "GSAE")

The script has no dependencies beyond Python 3.6+.
"""

import json
import re
import argparse
from pathlib import Path


# ---------------------------------------------------------------------------
# Linker detection
# ---------------------------------------------------------------------------

DEFAULT_LINKER_CHARS = "GSAE"   # G, S flexible; A, E rigid-linker building blocks
DEFAULT_MIN_LINKER   = 5        # ignore short GS di/tri-peptides inside folded domains


def find_linker(sequence: str,
                linker_chars: str = DEFAULT_LINKER_CHARS,
                min_len: int = DEFAULT_MIN_LINKER):
    """
    Find the synthetic linker between two fused protein domains.

    The linker is defined as the **longest** contiguous run of residues whose
    characters are all members of `linker_chars` and whose length is >= `min_len`.

    Parameters
    ----------
    sequence    : full single-chain amino acid sequence (1-letter codes)
    linker_chars: characters considered "linker-like"  (default: 'GSAE')
    min_len     : minimum run length to qualify as a linker (default: 5)

    Returns
    -------
    (linker_start_1based, linker_end_1based, linker_sequence)

    Raises
    ------
    ValueError  if no qualifying run is found
    """
    allowed = set(linker_chars)
    n = len(sequence)
    best_run = None   # (start_0based, end_0based_exclusive, length)

    i = 0
    while i < n:
        if sequence[i] in allowed:
            j = i
            while j < n and sequence[j] in allowed:
                j += 1
            run_len = j - i
            if run_len >= min_len:
                if best_run is None or run_len > best_run[2]:
                    best_run = (i, j, run_len)
            i = j
        else:
            i += 1

    if best_run is None:
        raise ValueError(
            f"No linker found: no run of >= {min_len} consecutive residues "
            f"drawn from '{linker_chars}' in the sequence.\n"
            f"  Try lowering --min-linker or extending --linker-chars."
        )

    start_0, end_0, _ = best_run
    linker_seq   = sequence[start_0:end_0]
    start_1based = start_0 + 1        # convert to 1-based inclusive
    end_1based   = end_0              # 0-based exclusive == 1-based inclusive

    return start_1based, end_1based, linker_seq


# ---------------------------------------------------------------------------
# JSON parsing
# ---------------------------------------------------------------------------

def extract_sequence(json_path: Path):
    """
    Parse an AlphaFold3-style JSON and return (name, chain_id, sequence).

    Expected format:
        { "name": "...",
          "sequences": [ { "protein": { "id": ["A"], "sequence": "..." } } ] }
    """
    with open(json_path) as fh:
        data = json.load(fh)

    name = data.get("name", json_path.stem)

    sequences = data.get("sequences", [])
    if not sequences:
        raise ValueError(f"'sequences' field is missing or empty.")

    for entry in sequences:
        if "protein" in entry:
            prot  = entry["protein"]
            seq   = prot.get("sequence", "")
            ids   = prot.get("id", ["A"])
            chain = ids[0] if isinstance(ids, list) else str(ids)
            if seq:
                return name, chain, seq

    raise ValueError(f"No protein sequence found in 'sequences'.")


# ---------------------------------------------------------------------------
# SLURM script patching
# ---------------------------------------------------------------------------

def build_redesigned_residues(chain: str, start: int, end: int) -> str:
    """Return a space-separated residue list, e.g. 'A449 A450 ... A481'."""
    return " ".join(f"{chain}{r}" for r in range(start, end + 1))


def patch_slurm_script(template_text: str,
                       redesigned_residues: str,
                       job_name: str) -> str:
    """
    Patch only --job-name and --redesigned_residues in the template.
    All other SLURM directives, paths, bias settings, etc. are preserved.
    """
    # 1. Update --job-name
    patched = re.sub(
        r'(#SBATCH\s+--job-name=)\S+',
        rf'\g<1>{job_name}',
        template_text,
        count=1,
    )

    # 2. Update --redesigned_residues (handles both quoted and unquoted values)
    patched = re.sub(
        r'(--redesigned_residues\s+)["\']?[A-Za-z0-9 ]+["\']?',
        rf'\1"{redesigned_residues}"',
        patched,
        count=1,
    )

    return patched


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description=(
            "Detect linkers in AlphaFold3 JSON files and generate "
            "per-JSON LigMPNN SLURM scripts that redesign only the linker."
        )
    )
    parser.add_argument(
        "--template",
        default="LigMPNN.sh",
        help="Path to the LigMPNN SLURM template script  (default: LigMPNN.sh)",
    )
    parser.add_argument(
        "--out-dir",
        default="MPNN",
        help="Directory to write generated .sh scripts  (default: MPNN dir)",
    )
    parser.add_argument(
        "--min-linker",
        type=int,
        default=DEFAULT_MIN_LINKER,
        help=(
            f"Minimum consecutive linker-char run to call a linker "
            f"(default: {DEFAULT_MIN_LINKER})"
        ),
    )
    parser.add_argument(
        "--linker-chars",
        default=DEFAULT_LINKER_CHARS,
        help=(
            f"Residues considered linker-like (default: '{DEFAULT_LINKER_CHARS}'). "
            "Covers GGS, G4S, EAAAK, etc."
        ),
    )
    args = parser.parse_args()

    template_path = Path(args.template)
    if not template_path.exists():
        raise FileNotFoundError(f"Template script not found: {template_path}")

    template_text = template_path.read_text()
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    json_files = sorted(Path(".").glob("*.json"))
    if not json_files:
        print("No .json files found in the current directory.")
        return

    print(f"Template     : {template_path}")
    print(f"Output dir   : {out_dir.resolve()}")
    print(f"Linker chars : '{args.linker_chars}',  min run length: {args.min_linker}")
    print(f"JSON files   : {len(json_files)} found\n")

    success = 0
    for jf in json_files:
        print(f"{'='*60}")
        print(f"File : {jf.name}")
        try:
            name, chain, seq = extract_sequence(jf)
            print(f"  Design name : {name}")
            print(f"  Chain       : {chain}")
            print(f"  Seq length  : {len(seq)} aa")

            start, end, linker_seq = find_linker(
                seq,
                linker_chars=args.linker_chars,
                min_len=args.min_linker,
            )
            print(f"  Linker      : residues {start}–{end}  ({len(linker_seq)} aa)")
            print(f"  Linker seq  : {linker_seq}")

            residues_str = build_redesigned_residues(chain, start, end)
            job_name     = f"LigMPNN_{name}"
            patched      = patch_slurm_script(template_text, residues_str, job_name)

            out_path = out_dir / f"LigMPNN_{jf.stem}.sh"
            out_path.write_text(patched)
            print(f"  Written     : {out_path}")
            success += 1

        except Exception as exc:
            print(f"  ERROR: {exc}")

    print(f"\n{'='*60}")
    print(f"Generated {success}/{len(json_files)} script(s).")


if __name__ == "__main__":
    main()
