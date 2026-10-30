#!/usr/bin/env python3
"""
Step 2: MAFFT sequence alignment of full-length transposase proteins, per family.

Reads a family's protein FASTA (one record per element, full-length —
not domain-clipped) and runs MAFFT to produce a multiple sequence alignment.

Usage:
    python scripts/02_align_tpases.py --family IS30
    python scripts/02_align_tpases.py --family IS30 --mafft-args "--localpair --maxiterate 1000"

Requires:
    - MAFFT on PATH
    - input/IS_tpases/<family>_tpases.fasta

Output:
    output/IS_tpase_alignments/<family>_tpases_aligned.fasta
"""

import argparse
import os
import subprocess
import sys

INPUT_DIR = "input/IS_tpases"
OUTPUT_DIR = "output/IS_tpase_alignments"


def main():
    parser = argparse.ArgumentParser(description="MAFFT-align a family's full-length tpase sequences")
    parser.add_argument("--family", required=True, help="Family name, e.g. IS30")
    parser.add_argument("--mafft", default="mafft", help="Path to MAFFT binary")
    parser.add_argument("--mafft-args", default="--auto",
                        help="Extra MAFFT arguments (default: --auto)")
    args = parser.parse_args()

    in_path = os.path.join(INPUT_DIR, f"{args.family}_tpases.fasta")
    if not os.path.exists(in_path):
        sys.exit(f"Error: {in_path} not found.")

    if os.path.getsize(in_path) == 0:
        sys.exit(f"Error: {in_path} is empty (placeholder). Populate it first.")

    try:
        subprocess.run([args.mafft, "--version"], capture_output=True)
    except FileNotFoundError:
        sys.exit(f"Error: MAFFT not found at '{args.mafft}'. Install: conda install -c bioconda mafft")

    os.makedirs(OUTPUT_DIR, exist_ok=True)
    out_path = os.path.join(OUTPUT_DIR, f"{args.family}_tpases_aligned.fasta")

    cmd = [args.mafft] + args.mafft_args.split() + [in_path]
    print(f"Running: {' '.join(cmd)}")
    result = subprocess.run(cmd, capture_output=True, text=True)

    if result.returncode != 0:
        sys.exit(f"Error: MAFFT failed:\n{result.stderr}")

    with open(out_path, "w") as f:
        f.write(result.stdout)

    n_seqs = result.stdout.count(">")
    print(f"Aligned {n_seqs} sequences -> {out_path}")


if __name__ == "__main__":
    main()
