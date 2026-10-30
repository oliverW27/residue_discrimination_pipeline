#!/usr/bin/env python3
"""
Step 7: Alignment-independent k-mer discrimination between two groups.

The k-mer counterpart to 06_find_discriminating_positions.py. Instead of
scanning alignment columns, every k-mer is pulled straight out of each raw
(unaligned) sequence and compared by presence/absence across the two groups:
a k-mer is discriminating when it occurs (anywhere, at any position) in
>= --min-ingroup-frac of the ingroup and <= --max-outgroup-frac of the
outgroup. Because position is ignored, a motif shared by the ingroup is
still found even if MAFFT placed it in different columns in different
elements, or split it with a gap.

Works on protein or DNA FASTA. Any gap characters in the input are stripped,
so an aligned FASTA can be passed too (it is treated as unaligned).

k runs from --min-k upwards until no k-mer is shared by enough of the
ingroup (or --max-k is reached), so the longest shared motifs are found
without having to guess their length.

Redundancy collapsing
---------------------
Every substring of a discriminating motif is usually discriminating too, so
by default a k-mer is dropped when it is contained in a longer discriminating
k-mer carried by exactly the same elements (it adds no information). A
shorter k-mer carried by MORE ingroup elements than its extensions is kept,
since it tells you something the long one doesn't (only possible under
--min-ingroup-frac < 1). Use --keep-redundant to report every k-mer.

Optional alignment cross-check
------------------------------
With --alignment, each occurrence is mapped onto the alignment columns it
falls in, and each motif is flagged as "consistent" (every ingroup carrier's
occurrence starts at the same alignment column) or "inconsistent" (the
alignment put them in different places — exactly the cases 06 would miss).

Usage:
    python scripts/07_kmer_analysis.py \\
        --fasta input/IS_tpases/IS30_tpases.fasta \\
        --groupings input/groupings/IS30_groupings.txt \\
        --group-a Group_A --group-b Group_B \\
        --label IS30_tpases \\
        --alignment output/IS_tpase_alignments/IS30_tpases_aligned.fasta

    --min-k:             shortest k-mer reported (default 4 for protein, 8 for DNA)
    --max-k:             longest k-mer considered (default: no limit)
    --min-ingroup-frac:  fraction of ingroup elements that must contain the
                         k-mer (default 1.0 = all of them)
    --max-outgroup-frac: fraction of outgroup elements allowed to contain it
                         (default 0.0 = none of them)

Output:
    output/reports/<label>_kmers.txt
    output/reports/<label>_kmers.tsv           one row per reported motif
    output/reports/<label>_kmers_per_seq.tsv   one row per (motif x sequence)

    For every motif, the text report gives each element's 1-based ungapped
    start-end position(s), and for each element that does NOT carry the motif,
    its closest window (fewest mismatches) so near-variants in the outgroup
    are visible, e.g. "IS1062: closest DEKR 212-215 (1 mismatch)".
"""

import argparse
import math
import os
import sys
from collections import Counter

from Bio import SeqIO

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from groupings import load_groupings, lookup_group

OUTPUT_DIR = "output/reports"
GAP_CHARS = {"-", ".", "~"}
# Characters that never belong in a motif (stop codons, ambiguity codes).
# N is asparagine in protein, so it is only excluded for DNA.
EXCLUDE_CHARS = {"*", "X", "B", "Z", "J", "U", "O"}
DNA_EXCLUDE_CHARS = {"*", "N"}
DEFAULT_MIN_K = {"protein": 4, "dna": 8}


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def looks_like_nucleotide(records, threshold=0.9):
    counts = Counter(c for _, s in records for c in s)
    total = sum(counts.values())
    if total == 0:
        return False
    return sum(counts[c] for c in "ACGTUN") / total >= threshold


def kmer_set(seq, k, exclude):
    return {seq[i:i + k] for i in range(len(seq) - k + 1)
            if not exclude.intersection(seq[i:i + k])}


def find_occurrences(seq, kmer):
    """0-based start of every (possibly overlapping) occurrence."""
    out, i = [], seq.find(kmer)
    while i != -1:
        out.append(i)
        i = seq.find(kmer, i + 1)
    return out


def closest_window(seq, kmer):
    """(mismatches, 0-based start, window) of the best-matching window, or None if seq is too short."""
    k = len(kmer)
    best = None
    for i in range(len(seq) - k + 1):
        mm = sum(1 for a, b in zip(seq[i:i + k], kmer) if a != b)
        if best is None or mm < best[0]:
            best = (mm, i, seq[i:i + k])
            if mm == 0:
                break
    return best


def build_col_maps(aligned_records):
    """{name: [alignment column for each ungapped residue, 0-based]}"""
    maps = {}
    for nm, seq in aligned_records:
        maps[nm] = [col for col, c in enumerate(seq) if c not in GAP_CHARS]
    return maps


def fmt_span(start0, k):
    return f"{start0 + 1}-{start0 + k}"


# ---------------------------------------------------------------------------
# Core k-mer scan
# ---------------------------------------------------------------------------

def scan_kmers(seq_by_name, a_names, b_names, min_k, max_k,
               min_ingroup_frac, max_outgroup_frac, exclude):
    """
    Returns {kmer: {"a_carriers": frozenset, "b_carriers": frozenset}} for every
    discriminating k-mer with min_k <= k <= max_k, plus the largest k at which
    any k-mer was still shared by enough of the ingroup.
    """
    min_a = math.ceil(min_ingroup_frac * len(a_names) - 1e-9)
    max_b = math.floor(max_outgroup_frac * len(b_names) + 1e-9)
    min_a = max(min_a, 1)

    hits = {}
    k = min_k
    last_shared_k = None
    while max_k is None or k <= max_k:
        a_sets = {nm: kmer_set(seq_by_name[nm], k, exclude) for nm in a_names}
        a_counts = Counter(km for s in a_sets.values() for km in s)
        candidates = {km for km, n in a_counts.items() if n >= min_a}
        if not candidates:
            break  # no longer k-mer can reach the ingroup threshold either
        last_shared_k = k

        b_sets = {nm: kmer_set(seq_by_name[nm], k, exclude) for nm in b_names}
        for km in candidates:
            b_carriers = frozenset(nm for nm in b_names if km in b_sets[nm])
            if len(b_carriers) > max_b:
                continue
            hits[km] = {
                "a_carriers": frozenset(nm for nm in a_names if km in a_sets[nm]),
                "b_carriers": b_carriers,
            }
        k += 1

    return hits, last_shared_k


def collapse_redundant(hits):
    """
    Drop a k-mer when a (k+1)-mer extending it is also a hit with the identical
    carrier sets. Checking only k+1 is sufficient: carrier sets shrink
    monotonically with extension, so any longer equal-carrier superstring
    implies an equal-carrier (k+1)-mer in between.
    """
    redundant = set()
    for km, h in hits.items():
        for sub in (km[:-1], km[1:]):
            s = hits.get(sub)
            if s and s["a_carriers"] == h["a_carriers"] and s["b_carriers"] == h["b_carriers"]:
                redundant.add(sub)
    return {km: h for km, h in hits.items() if km not in redundant}


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description="Alignment-independent k-mer motifs that discriminate one group from another"
    )
    parser.add_argument("--fasta", required=True,
                        help="Unaligned FASTA (protein or DNA); gaps are stripped if present")
    parser.add_argument("--groupings", required=True, help="NAME<TAB>GROUP file")
    parser.add_argument("--group-a", required=True, help="Ingroup label (from the groupings file)")
    parser.add_argument("--group-b", required=True, help="Outgroup label (from the groupings file)")
    parser.add_argument("--label", required=True, help="Output filename prefix, e.g. IS30_tpases")
    parser.add_argument("--min-k", type=int, default=None,
                        help="Shortest k-mer to report (default 4 for protein, 8 for DNA)")
    parser.add_argument("--max-k", type=int, default=None,
                        help="Longest k-mer to consider (default: no limit — stops once no "
                             "k-mer is shared by enough of the ingroup)")
    parser.add_argument("--min-ingroup-frac", type=float, default=1.0,
                        help="Min fraction of ingroup elements containing the k-mer "
                             "(default 1.0 = all)")
    parser.add_argument("--max-outgroup-frac", type=float, default=0.0,
                        help="Max fraction of outgroup elements allowed to contain it "
                             "(default 0.0 = none)")
    parser.add_argument("--keep-redundant", action="store_true",
                        help="Report every discriminating k-mer, including substrings of "
                             "longer motifs carried by the same elements")
    parser.add_argument("--alignment", default=None,
                        help="Optional aligned FASTA of the same sequences: map each occurrence "
                             "to alignment columns and flag motifs the alignment split apart")
    args = parser.parse_args()

    for path in (args.fasta, args.groupings, args.alignment):
        if path and not os.path.exists(path):
            sys.exit(f"Error: {path} not found.")

    recs = list(SeqIO.parse(args.fasta, "fasta"))
    if len(recs) < 2:
        sys.exit(f"Error: {args.fasta} has fewer than 2 sequences.")
    records = [(r.id, "".join(c for c in str(r.seq).upper() if c not in GAP_CHARS))
               for r in recs]
    seq_by_name = dict(records)

    alphabet = "dna" if looks_like_nucleotide(records) else "protein"
    exclude = DNA_EXCLUDE_CHARS if alphabet == "dna" else EXCLUDE_CHARS
    min_k = args.min_k or DEFAULT_MIN_K[alphabet]
    if min_k < 1 or (args.max_k is not None and args.max_k < min_k):
        sys.exit("Error: need 1 <= --min-k <= --max-k.")

    groups = load_groupings(args.groupings)
    group_of = {name: lookup_group(groups, name) for name, _ in records}
    unassigned = [nm for nm, g in group_of.items() if g is None]
    if unassigned:
        print(f"WARNING: {len(unassigned)} sequence(s) not found in groupings file "
              f"(excluded from both groups): {', '.join(unassigned)}")

    a_names = [nm for nm, _ in records if group_of[nm] == args.group_a]
    b_names = [nm for nm, _ in records if group_of[nm] == args.group_b]
    if not a_names:
        sys.exit(f"Error: no sequences assigned to group '{args.group_a}' in {args.groupings}.")
    if not b_names:
        sys.exit(f"Error: no sequences assigned to group '{args.group_b}' in {args.groupings}.")

    col_maps = None
    if args.alignment:
        aln = [(r.id, str(r.seq).upper()) for r in SeqIO.parse(args.alignment, "fasta")]
        col_maps = build_col_maps(aln)
        aln_ungapped = {nm: "".join(c for c in s if c not in GAP_CHARS) for nm, s in aln}
        for nm in a_names + b_names:
            if aln_ungapped.get(nm) != seq_by_name[nm]:
                sys.exit(f"Error: '{nm}' is missing from {args.alignment} or its ungapped "
                         "sequence differs from the FASTA — pass the matching alignment.")

    all_hits, last_shared_k = scan_kmers(
        seq_by_name, a_names, b_names, min_k, args.max_k,
        args.min_ingroup_frac, args.max_outgroup_frac, exclude,
    )
    hits = all_hits if args.keep_redundant else collapse_redundant(all_hits)

    # Longest first, then most ingroup carriers, then fewest outgroup carriers
    motifs = sorted(hits, key=lambda km: (-len(km), -len(hits[km]["a_carriers"]),
                                          len(hits[km]["b_carriers"]), km))

    # Per-motif occurrence + alignment-consistency details
    details = {}
    for km in motifs:
        occ = {nm: find_occurrences(seq_by_name[nm], km) for nm in a_names + b_names}
        consistency = ""
        if col_maps:
            start_cols = {col_maps[nm][p] for nm in hits[km]["a_carriers"] for p in occ[nm]}
            consistency = "consistent" if len(start_cols) == 1 else "inconsistent"
        details[km] = {"occ": occ, "consistency": consistency}

    os.makedirs(OUTPUT_DIR, exist_ok=True)
    groups_and_names = [(args.group_a, a_names), (args.group_b, b_names)]

    # --- Text report ---
    txt_path = os.path.join(OUTPUT_DIR, f"{args.label}_kmers.txt")
    with open(txt_path, "w") as f:
        f.write(f"Discriminating k-mers (alignment-independent): {args.label}\n")
        f.write(f"Sequences: {args.fasta}  ({alphabet})\n")
        if args.alignment:
            f.write(f"Alignment cross-check: {args.alignment}\n")
        f.write(f"Group A (ingroup):  {args.group_a}  [{', '.join(sorted(a_names))}]\n")
        f.write(f"Group B (outgroup): {args.group_b}  [{', '.join(sorted(b_names))}]\n")
        f.write(f"Thresholds: k-mer present in >= {args.min_ingroup_frac:.0%} of ingroup, "
                f"<= {args.max_outgroup_frac:.0%} of outgroup\n")
        f.write(f"k range scanned: {min_k}-{last_shared_k if last_shared_k else min_k} "
                f"(stopped: {'--max-k reached' if args.max_k and last_shared_k == args.max_k else 'no longer k-mer shared by enough of the ingroup'})\n")
        f.write(f"Redundant substrings: {'kept' if args.keep_redundant else 'collapsed'} "
                f"({len(all_hits)} discriminating k-mers -> {len(hits)} reported)\n")
        f.write("Positions are 1-based, ungapped.\n")
        f.write("=" * 90 + "\n\n")

        if args.alignment:
            n_incons = sum(1 for km in motifs if details[km]["consistency"] == "inconsistent")
            f.write(f"{len(motifs)} motif(s); {n_incons} placed at different alignment "
                    f"columns in different ingroup members (missed by column-wise scans)\n\n")
        else:
            f.write(f"{len(motifs)} motif(s)\n\n")

        for km in motifs:
            h, d = hits[km], details[km]
            tag = f"  [alignment: {d['consistency']}]" if d["consistency"] else ""
            f.write(f"{km}  (k={len(km)})  ingroup {len(h['a_carriers'])}/{len(a_names)}, "
                    f"outgroup {len(h['b_carriers'])}/{len(b_names)}{tag}\n")
            for glabel, names in groups_and_names:
                for nm in sorted(names):
                    starts = d["occ"][nm]
                    if starts:
                        spans = ", ".join(fmt_span(p, len(km)) for p in starts)
                        cols = ""
                        if col_maps:
                            cols = "  [aln cols " + ", ".join(
                                f"{col_maps[nm][p]}-{col_maps[nm][p + len(km) - 1]}"
                                for p in starts) + "]"
                        f.write(f"  {nm} ({glabel}): {spans}{cols}\n")
                    else:
                        best = closest_window(seq_by_name[nm], km)
                        if best is None:
                            f.write(f"  {nm} ({glabel}): absent (sequence shorter than k)\n")
                        else:
                            mm, p, win = best
                            f.write(f"  {nm} ({glabel}): absent; closest {win} "
                                    f"{fmt_span(p, len(km))} ({mm} mismatch"
                                    f"{'' if mm == 1 else 'es'})\n")
            f.write("\n")

        if not motifs:
            f.write("No k-mers met the thresholds. Try loosening --min-ingroup-frac, "
                    "raising --max-outgroup-frac, or lowering --min-k.\n")

    print(f"Report: {txt_path}")

    # --- TSV (one row per motif) ---
    tsv_path = os.path.join(OUTPUT_DIR, f"{args.label}_kmers.tsv")
    with open(tsv_path, "w") as f:
        headers = ["motif_id", "kmer", "k", "n_ingroup_carriers", "n_ingroup_total",
                   "n_outgroup_carriers", "n_outgroup_total",
                   "ingroup_carriers", "outgroup_carriers"]
        if col_maps:
            headers.append("alignment_consistency")
        f.write("\t".join(headers) + "\n")
        for i, km in enumerate(motifs):
            h = hits[km]
            row = [str(i), km, str(len(km)),
                   str(len(h["a_carriers"])), str(len(a_names)),
                   str(len(h["b_carriers"])), str(len(b_names)),
                   ",".join(sorted(h["a_carriers"])), ",".join(sorted(h["b_carriers"]))]
            if col_maps:
                row.append(details[km]["consistency"])
            f.write("\t".join(row) + "\n")
    print(f"TSV:    {tsv_path}")

    # --- Per-sequence long format: one row per (motif x sequence x occurrence) ---
    per_seq_path = os.path.join(OUTPUT_DIR, f"{args.label}_kmers_per_seq.tsv")
    with open(per_seq_path, "w") as f:
        headers = ["motif_id", "kmer", "sequence", "group", "present", "start", "end",
                   "closest_window", "mismatches"]
        if col_maps:
            headers += ["aln_col_start", "aln_col_end"]
        f.write("\t".join(headers) + "\n")
        for i, km in enumerate(motifs):
            k = len(km)
            for glabel, names in groups_and_names:
                for nm in names:
                    starts = details[km]["occ"][nm]
                    if starts:
                        for p in starts:
                            row = [str(i), km, nm, glabel, "yes", str(p + 1), str(p + k), km, "0"]
                            if col_maps:
                                row += [str(col_maps[nm][p]), str(col_maps[nm][p + k - 1])]
                            f.write("\t".join(row) + "\n")
                    else:
                        best = closest_window(seq_by_name[nm], km)
                        if best is None:
                            row = [str(i), km, nm, glabel, "no", "", "", "", ""]
                            if col_maps:
                                row += ["", ""]
                        else:
                            mm, p, win = best
                            row = [str(i), km, nm, glabel, "no", str(p + 1), str(p + k),
                                   win, str(mm)]
                            if col_maps:
                                row += [str(col_maps[nm][p]), str(col_maps[nm][p + k - 1])]
                        f.write("\t".join(row) + "\n")
    print(f"Per-sequence coordinates: {per_seq_path}")

    print(f"\n{len(motifs)} motif(s) reported "
          f"({len(all_hits)} discriminating k-mers before collapsing), "
          f"k scanned {min_k}-{last_shared_k if last_shared_k else min_k}")
    if col_maps:
        n_incons = sum(1 for km in motifs if details[km]["consistency"] == "inconsistent")
        print(f"{n_incons} motif(s) sit at different alignment columns across the ingroup")
    if unassigned:
        print(f"({len(unassigned)} sequence(s) excluded as unassigned — see warning above)")


if __name__ == "__main__":
    main()
