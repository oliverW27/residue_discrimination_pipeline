#!/usr/bin/env python3
"""
Step 1: MAFFT alignment of full-length IS element DNA sequences, per family.

input/IS_sequences/<family>_seqs.fasta holds nucleotide sequences (the IS
element / transposase gene DNA), distinct from input/IS_tpases/<family>_tpases.fasta
(the translated protein, aligned by 02_align_tpases.py). MAFFT is told
explicitly to treat this as nucleotide input (--nuc) since sequence content
alone can't always be auto-detected reliably.

Usage:
    python scripts/01_align_seqs.py --family IS30

Requires:
    - MAFFT on PATH
    - input/IS_sequences/<family>_seqs.fasta (non-empty, real FASTA records)

Output:
    output/IS_seqs_alignments/<family>_seqs_aligned.fasta
"""

import argparse
import os
import subprocess
import sys

INPUT_DIR = "input/IS_sequences"
OUTPUT_DIR = "output/IS_seqs_alignments"


def main():
    parser = argparse.ArgumentParser(description="MAFFT-align a family's IS_sequences (DNA) FASTA")
    parser.add_argument("--family", required=True, help="Family name, e.g. IS30")
    parser.add_argument("--mafft", default="mafft", help="Path to MAFFT binary")
    parser.add_argument("--mafft-args", default="--nuc --auto",
                        help="Extra MAFFT arguments (default: --nuc --auto)")
    args = parser.parse_args()

    in_path = os.path.join(INPUT_DIR, f"{args.family}_seqs.fasta")
    if not os.path.exists(in_path):
        sys.exit(f"Error: {in_path} not found.")

    with open(in_path) as f:
        content = f.read()
    if not content.strip() or not content.lstrip().startswith(">"):
        sys.exit(f"Error: {in_path} has no FASTA records yet.")

    try:
        subprocess.run([args.mafft, "--version"], capture_output=True)
    except FileNotFoundError:
        sys.exit(f"Error: MAFFT not found at '{args.mafft}'. Install: conda install -c bioconda mafft")

    os.makedirs(OUTPUT_DIR, exist_ok=True)
    out_path = os.path.join(OUTPUT_DIR, f"{args.family}_seqs_aligned.fasta")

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
