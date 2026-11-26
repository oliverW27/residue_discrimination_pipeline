"""Bits shared by all the scripts."""

import argparse
import itertools
from pathlib import Path

from Bio import SeqIO

ROOT = Path(__file__).resolve().parent.parent
COLOUR_A, COLOUR_B = "#b2182b", "#2166ac"  # red = Group A, blue = Group B in every figure


def alignment_path(fam):
    return ROOT / f"output/IS_tpase_alignments/{fam}/{fam}_tpases_aligned.fasta"


def output_path(kind, fam, suffix):
    path = ROOT / "output" / kind / fam / f"{fam}{suffix}"
    path.parent.mkdir(parents=True, exist_ok=True)
    return path


def element_name(seq_id):
    return seq_id.removesuffix("_transposase")  # IS FASTAs use 'IS3_transposase', Tn3 just 'Tn3'


def load_groupings(path):
    # one 'NAME GROUP' per line -> {name: group}
    return dict(line.split() for line in open(path) if line.strip())


def load_two_groups(fasta, groupings, group_a, group_b):
    # -> ({name: sequence}, Group A names, Group B names); anything in neither group is dropped
    groups = load_groupings(groupings)
    seqs = {element_name(r.id): str(r.seq).upper() for r in SeqIO.parse(fasta, "fasta")}  # MAFFT writes lowercase
    a, b = (sorted((n for n in seqs if groups.get(n) == g), key=str.lower) for g in (group_a, group_b))
    return {n: seqs[n] for n in a + b}, a, b


def own_numbers(seq):
    # each element's own residue number at every alignment column (None at gaps)
    return [n if c != "-" else None for n, c in zip(itertools.accumulate(c != "-" for c in seq), seq)]


def base_args():
    # the arguments every analysis script takes
    p = argparse.ArgumentParser()
    p.add_argument("--family", required=True)
    p.add_argument("--groupings", required=True)
    p.add_argument("--group-a", default="Group_A")
    p.add_argument("--group-b", default="Group_B")
    return p
