#!/usr/bin/env python3
"""
Step 3: All-pairs TM-align on full-length structures, per family.

Unlike the old pipeline, this does NOT clip to a recognition-domain residue
range first — it aligns the full-length AF3 monomer models directly. Domain
clipping was found to mask signal from the rest of the protein.

Usage:
    python scripts/03_align_struct.py --family IS30 --tmalign /path/to/TMalign

Requires:
    - TM-align binary
    - input/IS_cifs/<family>/*.cif (AF3 monomer model CIFs, one per element)

Output:
    output/IS_structural_alignments/<family>/<pair>/ — superposition + text output
    output/IS_structural_alignments/<family>/summary.tsv
"""

import argparse
import glob
import itertools
import os
import re
import subprocess
import sys

try:
    import gemmi
except ImportError:
    sys.exit("Error: gemmi not installed. Run: pip install gemmi")

CIF_DIR = "input/IS_cifs"
OUTPUT_DIR = "output/IS_structural_alignments"


def cif_to_pdb(cif_path, pdb_path):
    doc = gemmi.cif.read(cif_path)
    st = gemmi.make_structure_from_block(doc[0])
    st.write_pdb(pdb_path)


def parse_tmalign_output(text):
    result = {}
    m = re.search(r"Length of Chain_1:\s+(\d+)", text)
    if m: result["len1"] = int(m.group(1))
    m = re.search(r"Length of Chain_2:\s+(\d+)", text)
    if m: result["len2"] = int(m.group(1))
    m = re.search(r"Aligned length=\s*(\d+),\s*RMSD=\s*([\d.]+),\s*Seq_ID=.*?=\s*([\d.]+)", text)
    if m:
        result["aligned"] = int(m.group(1))
        result["rmsd"] = float(m.group(2))
        result["seq_id"] = float(m.group(3))
    tm_scores = re.findall(r"TM-score=\s*([\d.]+)\s*\(if normalized by length of Chain_(\d)", text)
    for score, chain in tm_scores:
        result[f"tm_chain{chain}"] = float(score)
    return result


def run_pair(pdb1, pdb2, tmalign_bin, pair_dir):
    os.makedirs(pair_dir, exist_ok=True)
    sup_prefix = os.path.join(pair_dir, "superposed")
    result = subprocess.run(
        [tmalign_bin, pdb1, pdb2, "-o", sup_prefix],
        capture_output=True, text=True
    )
    if result.returncode != 0:
        return None
    with open(os.path.join(pair_dir, "tmalign_output.txt"), "w") as f:
        f.write(result.stdout)
    return parse_tmalign_output(result.stdout)


def main():
    parser = argparse.ArgumentParser(description="All-pairs TM-align on full-length structures for one family")
    parser.add_argument("--family", required=True, help="Family name, e.g. IS30")
    parser.add_argument("--tmalign", default="TMalign", help="Path to TM-align binary")
    args = parser.parse_args()

    try:
        subprocess.run([args.tmalign, "-h"], capture_output=True)
    except FileNotFoundError:
        sys.exit(
            f"Error: TM-align not found at '{args.tmalign}'.\n"
            "Install: wget https://zhanggroup.org/TM-align/TMalign.cpp && "
            "g++ -O3 -o TMalign TMalign.cpp"
        )

    fam_cif_dir = os.path.join(CIF_DIR, args.family)
    cifs = sorted(glob.glob(os.path.join(fam_cif_dir, "*.cif")))
    if not cifs:
        sys.exit(f"Error: no CIF files in {fam_cif_dir}/")

    fam_out_dir = os.path.join(OUTPUT_DIR, args.family)
    os.makedirs(fam_out_dir, exist_ok=True)

    # Convert CIF -> PDB once per element (TM-align needs PDB input)
    tmp_pdb_dir = os.path.join(fam_out_dir, "_tmp_pdb")
    os.makedirs(tmp_pdb_dir, exist_ok=True)
    pdbs = []
    print(f"Converting {len(cifs)} CIF structures to PDB...")
    for cif in cifs:
        name = os.path.splitext(os.path.basename(cif))[0]
        pdb_path = os.path.join(tmp_pdb_dir, f"{name}.pdb")
        cif_to_pdb(cif, pdb_path)
        pdbs.append(pdb_path)
        print(f"  {name}")

    pairs = list(itertools.combinations(pdbs, 2))
    print(f"\nRunning {len(pairs)} pairwise full-length TM-align comparisons...\n")

    all_results = []
    for pdb1, pdb2 in pairs:
        name1 = os.path.splitext(os.path.basename(pdb1))[0]
        name2 = os.path.splitext(os.path.basename(pdb2))[0]
        pair_name = f"{name1}_vs_{name2}"
        print(f"  {name1} vs {name2}...", end=" ")

        pair_dir = os.path.join(fam_out_dir, pair_name)
        metrics = run_pair(pdb1, pdb2, args.tmalign, pair_dir)
        if metrics:
            metrics["pair"] = pair_name
            metrics["name1"] = name1
            metrics["name2"] = name2
            print(f"TM={metrics.get('tm_chain1', 0):.3f}/{metrics.get('tm_chain2', 0):.3f}  "
                  f"RMSD={metrics.get('rmsd', 0):.2f}  SeqID={metrics.get('seq_id', 0):.1%}")
            all_results.append(metrics)
        else:
            print("FAILED")

    summary_path = os.path.join(fam_out_dir, "summary.tsv")
    with open(summary_path, "w") as f:
        headers = ["pair", "len1", "len2", "aligned", "rmsd", "tm_chain1", "tm_chain2", "seq_id"]
        f.write("\t".join(headers) + "\n")
        for r in all_results:
            f.write("\t".join(str(r.get(h, "")) for h in headers) + "\n")

    print(f"\nSummary saved to {summary_path}")
    print(f"Per-pair superpositions in {fam_out_dir}/<pair>/")


if __name__ == "__main__":
    main()
