"""
Align a family's transposase proteins with MAFFT (--auto). Only elements that are
in the groupings file get aligned.

    python scripts/align.py --family Tn3_CG --tpases input/IS_tpases/Tn3.fasta \
        --groupings input/groupings/Tn3_CG_groupings.txt

-> output/IS_tpase_alignments/<family>/<family>_tpases_aligned.fasta
"""

import argparse
import subprocess
import tempfile

from Bio import SeqIO

from common import alignment_path, element_name, load_groupings

p = argparse.ArgumentParser()
p.add_argument("--family", required=True)
p.add_argument("--tpases", required=True)
p.add_argument("--groupings", required=True)
args = p.parse_args()

groups = load_groupings(args.groupings)
with tempfile.NamedTemporaryFile("w", suffix=".fasta") as tmp:
    SeqIO.write((r for r in SeqIO.parse(args.tpases, "fasta") if element_name(r.id) in groups), tmp, "fasta")
    tmp.flush()
    aln = subprocess.run(["mafft", "--auto", tmp.name], capture_output=True, text=True, check=True).stdout

out = alignment_path(args.family)
out.parent.mkdir(parents=True, exist_ok=True)
out.write_text(aln)
