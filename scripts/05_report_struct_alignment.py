#!/usr/bin/env python3
"""
Step 4b: Report all-pairs TM-align results as a TM-score matrix + dendrogram
(plus the structural SeqID matrix, as a bonus cross-check against the MAFFT
protein track).

Usage:
    python scripts/05_report_struct_alignment.py --family IS30 \\
        --groupings input/groupings/IS30_groupings.txt

Requires:
    output/IS_structural_alignments/<family>/summary.tsv (from 03_align_struct.py)

Output:
    output/reports/<family>_struct_tmscore_matrix.txt
    output/reports/<family>_struct_dendrogram.png
"""

import argparse
import itertools
import os
import sys
from collections import defaultdict

import numpy as np
from scipy.cluster.hierarchy import linkage, dendrogram
from scipy.spatial.distance import squareform
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from groupings import load_groupings, lookup_group

STRUCT_DIR = "output/IS_structural_alignments"
OUTPUT_DIR = "output/reports"

GROUP_COLORS = [
    "#1b9e77", "#d95f02", "#7570b3", "#e7298a",
    "#66a61e", "#e6ab02", "#a6761d", "#666666",
]


def short_name(name):
    """fold_is1062_tpase_monomer_model_0 -> is1062"""
    n = name
    if n.startswith("fold_"):
        n = n[len("fold_"):]
    n = n.split("_tpase_monomer")[0]
    return n.upper()


def main():
    parser = argparse.ArgumentParser(description="Report TM-score matrix + dendrogram from step 03 output")
    parser.add_argument("--family", required=True, help="Family name, e.g. IS30")
    parser.add_argument("--groupings", default=None, help="Optional NAME<TAB>GROUP file for colouring")
    args = parser.parse_args()

    summary_path = os.path.join(STRUCT_DIR, args.family, "summary.tsv")
    if not os.path.exists(summary_path):
        sys.exit(f"Error: {summary_path} not found. Run 03_align_struct.py --family {args.family} first.")

    rows = []
    with open(summary_path) as f:
        header = f.readline().strip().split("\t")
        for line in f:
            vals = line.rstrip("\n").split("\t")
            row = dict(zip(header, vals))
            vs_idx = row["pair"].find("_vs_")
            if vs_idx < 0:
                continue
            row["name1"] = row["pair"][:vs_idx]
            row["name2"] = row["pair"][vs_idx + 4:]
            rows.append(row)

    if not rows:
        sys.exit(f"Error: {summary_path} has no data rows.")

    names = sorted(set(short_name(r["name1"]) for r in rows) | set(short_name(r["name2"]) for r in rows))
    n = len(names)
    idx = {nm: i for i, nm in enumerate(names)}

    tm = np.full((n, n), np.nan)
    seqid = np.full((n, n), np.nan)
    for i in range(n):
        tm[i, i] = 1.0
        seqid[i, i] = 1.0

    for r in rows:
        i, j = idx[short_name(r["name1"])], idx[short_name(r["name2"])]
        t1 = float(r.get("tm_chain1", 0) or 0)
        t2 = float(r.get("tm_chain2", 0) or 0)
        avg_tm = (t1 + t2) / 2
        tm[i, j] = tm[j, i] = avg_tm
        sid = float(r.get("seq_id", 0) or 0)
        seqid[i, j] = seqid[j, i] = sid

    groups = load_groupings(args.groupings) if args.groupings else {}
    unmatched = []

    os.makedirs(OUTPUT_DIR, exist_ok=True)

    # --- Text report ---
    txt_path = os.path.join(OUTPUT_DIR, f"{args.family}_struct_tmscore_matrix.txt")
    with open(txt_path, "w") as f:
        f.write(f"Pairwise TM-align results (full-length structures): {args.family}\n")
        f.write(f"Source: {summary_path}\n")
        f.write(f"{n} structures, {len(rows)} pairs\n")
        f.write("=" * 100 + "\n\n")

        f.write("TM-SCORE MATRIX (average of both chain normalisations; >0.5 = same fold)\n")
        f.write("-" * 100 + "\n")
        short = [nm[:10] for nm in names]
        f.write(f"{'':12}" + "".join(f"{s:>9}" for s in short) + "\n")
        for i in range(n):
            f.write(f"{short[i]:12}" + "".join(
                f"{tm[i,j]:>9.3f}" if not np.isnan(tm[i, j]) else f"{'—':>9}" for j in range(n)
            ) + "\n")

        f.write("\n\nStructural SEQ_ID MATRIX (from TM-align's own alignment, cross-check vs MAFFT)\n")
        f.write("-" * 100 + "\n")
        f.write(f"{'':12}" + "".join(f"{s:>9}" for s in short) + "\n")
        for i in range(n):
            f.write(f"{short[i]:12}" + "".join(
                f"{seqid[i,j]*100:>8.1f}%" if not np.isnan(seqid[i, j]) else f"{'—':>9}" for j in range(n)
            ) + "\n")

        f.write("\n\nRanked pairs (highest TM-score first):\n")
        f.write("-" * 70 + "\n")
        pairs = []
        for i, j in itertools.combinations(range(n), 2):
            if not np.isnan(tm[i, j]):
                pairs.append((names[i], names[j], tm[i, j], seqid[i, j]))
        pairs.sort(key=lambda x: -x[2])
        for n1, n2, t, s in pairs:
            f.write(f"  {n1:<12} {n2:<12} TM={t:.3f}  SeqID={s*100:5.1f}%\n")

        if groups:
            f.write("\n\nGroup assignments:\n")
            f.write("-" * 40 + "\n")
            for nm in names:
                g = lookup_group(groups, nm)
                if g is None:
                    unmatched.append(nm)
                f.write(f"  {nm:<25} {g or 'UNASSIGNED'}\n")

    print(f"TM-score matrix: {txt_path}")

    # --- Dendrogram (distance = 1 - TM-score) ---
    dist = 1.0 - np.nan_to_num(tm, nan=0.0)
    np.fill_diagonal(dist, 0.0)
    dist = (dist + dist.T) / 2  # enforce symmetry against float noise
    condensed = squareform(dist, checks=False)
    Z = linkage(condensed, method="average")

    fig, ax = plt.subplots(figsize=(8, max(4, n * 0.35)))
    dend = dendrogram(Z, labels=names, orientation="left", ax=ax, color_threshold=0)
    ax.set_title(f"{args.family} — full-length structural clustering (1 − TM-score)")
    ax.set_xlabel("Distance (1 − TM-score)")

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
    png_path = os.path.join(OUTPUT_DIR, f"{args.family}_struct_dendrogram.png")
    plt.savefig(png_path, dpi=150)
    plt.close()

    print(f"Dendrogram:       {png_path}")

    if unmatched:
        print(f"\nWARNING: {len(unmatched)} structure(s) not found in groupings file: {', '.join(unmatched)}")


if __name__ == "__main__":
    main()
