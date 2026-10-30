#!/usr/bin/env python3
"""
Step 4a: Report a MAFFT alignment as a %identity matrix + dendrogram.

Works on either alignment track (DNA from 01_align_seqs.py, or protein from
02_align_tpases.py) — just point --alignment at the aligned FASTA.

%identity is computed pairwise over aligned columns where both sequences have
a residue (gap-gap columns ignored; a gap in one sequence vs a residue in the
other counts as a mismatch). The dendrogram uses average-linkage hierarchical
clustering on (1 - %identity) as the distance, with leaf labels coloured by
group if a groupings file is given.

Usage:
    python scripts/04_report_seq_alignment.py \\
        --alignment output/IS_tpase_alignments/IS30_tpases_aligned.fasta \\
        --label IS30_tpases \\
        --groupings input/groupings/IS30_groupings.txt

Output:
    output/reports/<label>_identity_matrix.txt
    output/reports/<label>_dendrogram.png
"""

import argparse
import itertools
import os
import re
import sys

from Bio import SeqIO
import numpy as np
from scipy.cluster.hierarchy import linkage, dendrogram
from scipy.spatial.distance import squareform
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from groupings import load_groupings, lookup_group

OUTPUT_DIR = "output/reports"

GROUP_COLORS = [
    "#1b9e77", "#d95f02", "#7570b3", "#e7298a",
    "#66a61e", "#e6ab02", "#a6761d", "#666666",
]


def pct_identity(seq1, seq2):
    compared = 0
    identical = 0
    for a, b in zip(seq1, seq2):
        if a == "-" and b == "-":
            continue
        compared += 1
        if a.upper() == b.upper():
            identical += 1
    return identical / compared if compared else 0.0


def main():
    parser = argparse.ArgumentParser(description="Report %identity matrix + dendrogram for a MAFFT alignment")
    parser.add_argument("--alignment", required=True, help="Aligned FASTA path")
    parser.add_argument("--label", required=True, help="Output filename prefix, e.g. IS30_tpases")
    parser.add_argument("--groupings", default=None, help="Optional NAME<TAB>GROUP file for colouring")
    parser.add_argument("--title", default=None, help="Dendrogram title (default: derived from --label)")
    args = parser.parse_args()

    if not os.path.exists(args.alignment):
        sys.exit(f"Error: {args.alignment} not found.")

    records = list(SeqIO.parse(args.alignment, "fasta"))
    if len(records) < 2:
        sys.exit(f"Error: {args.alignment} has fewer than 2 sequences.")

    names = [r.id for r in records]
    seqs = [str(r.seq) for r in records]
    n = len(records)

    groups = load_groupings(args.groupings) if args.groupings else {}
    unmatched = []

    # Build %identity matrix
    ident = np.zeros((n, n))
    for i in range(n):
        ident[i, i] = 1.0
    for i, j in itertools.combinations(range(n), 2):
        pid = pct_identity(seqs[i], seqs[j])
        ident[i, j] = ident[j, i] = pid

    os.makedirs(OUTPUT_DIR, exist_ok=True)

    # --- Text report: %identity matrix + ranked pairs ---
    txt_path = os.path.join(OUTPUT_DIR, f"{args.label}_identity_matrix.txt")
    with open(txt_path, "w") as f:
        f.write(f"Pairwise %identity: {args.label}\n")
        f.write(f"Source alignment: {args.alignment}\n")
        f.write(f"{n} sequences\n")
        f.write("=" * 100 + "\n\n")

        short = [re.sub(r"_transposase$|_tpase$", "", nm, flags=re.IGNORECASE)[:12] for nm in names]
        f.write(f"{'':14}" + "".join(f"{s:>8}" for s in short) + "\n")
        for i in range(n):
            f.write(f"{short[i]:14}" + "".join(f"{ident[i,j]*100:>7.1f}%" for j in range(n)) + "\n")

        f.write("\n\nRanked pairs (highest identity first):\n")
        f.write("-" * 60 + "\n")
        pairs = []
        for i, j in itertools.combinations(range(n), 2):
            pairs.append((names[i], names[j], ident[i, j]))
        pairs.sort(key=lambda x: -x[2])
        for n1, n2, pid in pairs:
            f.write(f"  {n1:<20} {n2:<20} {pid*100:6.1f}%\n")

        if groups:
            f.write("\n\nGroup assignments:\n")
            f.write("-" * 40 + "\n")
            for nm in names:
                g = lookup_group(groups, nm)
                if g is None:
                    unmatched.append(nm)
                f.write(f"  {nm:<25} {g or 'UNASSIGNED'}\n")

    print(f"Identity matrix: {txt_path}")

    # --- Dendrogram ---
    dist = 1.0 - ident
    np.fill_diagonal(dist, 0.0)
    condensed = squareform(dist, checks=False)
    Z = linkage(condensed, method="average")

    fig, ax = plt.subplots(figsize=(8, max(4, n * 0.35)))
    title = args.title or f"{args.label} — average-linkage clustering (1 − %identity)"

    dend = dendrogram(Z, labels=names, orientation="left", ax=ax, color_threshold=0)
    ax.set_title(title)
    ax.set_xlabel("Distance (1 − %identity)")

    if groups:
        label_to_group = {nm: lookup_group(groups, nm) for nm in names}
        distinct_groups = sorted(set(g for g in label_to_group.values() if g is not None))
        color_map = {g: GROUP_COLORS[i % len(GROUP_COLORS)] for i, g in enumerate(distinct_groups)}

        for lbl in ax.get_ymajorticklabels():
            g = label_to_group.get(lbl.get_text())
            if g:
                lbl.set_color(color_map[g])
                lbl.set_fontweight("bold")

        handles = [plt.Line2D([0], [0], color=color_map[g], lw=4, label=g) for g in distinct_groups]
        if unmatched:
            handles.append(plt.Line2D([0], [0], color="black", lw=4, label="UNASSIGNED"))
        ax.legend(handles=handles, loc="lower right", fontsize=9)

    plt.tight_layout()
    png_path = os.path.join(OUTPUT_DIR, f"{args.label}_dendrogram.png")
    plt.savefig(png_path, dpi=150)
    plt.close()

    print(f"Dendrogram:      {png_path}")

    if unmatched:
        print(f"\nWARNING: {len(unmatched)} sequence(s) not found in groupings file: {', '.join(unmatched)}")


if __name__ == "__main__":
    main()
