#!/usr/bin/env python3
"""
Step 6: Find alignment positions that discriminate one group from another.

Works on any aligned FASTA — DNA (from 01_align_seqs.py) or protein (from
02_align_tpases.py) — since both are plain aligned-column FASTA and the
scoring logic (exact residue/base identity per column) doesn't care about
the alphabet.

For each alignment column, checks whether a large-enough fraction of the
ingroup shares one residue/base while a small-enough fraction of the
outgroup has that same residue/base at that column. Gaps don't count as
either a match or a mismatch — they're simply excluded from that element's
"vote" at the column, so an element with a gap there doesn't drag either
side's fraction down.

Consecutive discriminating columns are merged into a single reported region
in the output (e.g. "142-148") rather than listed as separate rows.

Functional mode (protein alignments only)
-----------------------------------------
With --functional, a second analysis is run in addition to the exact one.
Each amino-acid class in the JSON file (e.g. acidic = D/E,
guanine_readers = R/K/H) is treated as a single "letter": a column is a
functional hit for a class when >= --min-ingroup-frac of the ingroup carry
ANY residue of that class and <= --max-outgroup-frac of the outgroup do.
So an ingroup of D,D,E,E vs an outgroup of K,R,S,T is a hit for "acidic"
even though no single residue is shared by the whole ingroup. Hits that also
pass the exact test are flagged, so the functional-only columns (the new
information) are easy to pick out. The same thresholds and outgroup-coverage
guard as the exact test are used.

Usage:
    python scripts/06_find_discriminating_positions.py \\
        --alignment output/IS_tpase_alignments/IS30_tpases_aligned.fasta \\
        --groupings input/groupings/IS30_groupings.txt \\
        --group-a Group_A --group-b Group_B \\
        --label IS30_tpases \\
        --functional input/aa_functional_groups.json \\
        --functional-groups acidic,cytosine_readers,guanine_readers

    --min-ingroup-frac: minimum fraction of (non-gap) ingroup members that
                        must share the same residue at a column (default 1.0
                        = all of them)
    --max-outgroup-frac: maximum fraction of (non-gap) outgroup members
                        allowed to share that same residue (default 0.0
                        = none of them)
    --functional [JSON]: enable functional-class analysis; the path is
                        optional (default input/aa_functional_groups.json)
    --functional-groups: comma-separated subset of class names to test
                        (default: all classes in the JSON)

Output:
    output/reports/<label>_discriminating_positions.txt
    output/reports/<label>_discriminating_positions.tsv
    output/reports/<label>_functional_positions.txt   (with --functional)
    output/reports/<label>_functional_positions.tsv   (with --functional)
    output/reports/<label>_discriminating_positions_per_seq.tsv
    output/reports/<label>_functional_positions_per_seq.tsv   (with --functional)

    The text reports give, for every region, the 1-based ungapped coordinates
    of that region in EVERY ingroup and outgroup sequence (e.g. "IS30_x: 212-215
    (DERK)"), and each per-column detail line shows residue + its own position
    (e.g. "IS30_x:D212"). The *_per_seq.tsv files are long-format: one row per
    (discriminating column x sequence), with that sequence's residue and real
    position, for easy filtering/plotting.
"""

import argparse
import json
import os
import sys
from collections import Counter

from Bio import SeqIO

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from groupings import load_groupings, lookup_group

OUTPUT_DIR = "output/reports"
GAP_CHARS = {"-", ".", "~"}
DEFAULT_FUNCTIONAL_JSON = "input/aa_functional_groups.json"


# ---------------------------------------------------------------------------
# Shared helpers
# ---------------------------------------------------------------------------

def split_groups(records, group_of, group_a, group_b):
    a_names = [nm for nm, _ in records if group_of.get(nm) == group_a]
    b_names = [nm for nm, _ in records if group_of.get(nm) == group_b]
    return a_names, b_names


def column_residues(seq_by_name, names, col):
    """Non-gap residues at `col` for the given names."""
    return [seq_by_name[nm][col] for nm in names if seq_by_name[nm][col] not in GAP_CHARS]


def alignment_col_to_ungapped_pos(seq, col):
    """1-based ungapped residue number at alignment column `col` for `seq`, or None if gap."""
    if seq[col] in GAP_CHARS:
        return None
    return sum(1 for c in seq[:col + 1] if c not in GAP_CHARS)


def build_position_maps(records):
    """{name: [1-based ungapped position or None for each alignment column]}"""
    maps = {}
    for nm, seq in records:
        n, m = 0, []
        for c in seq:
            if c in GAP_CHARS:
                m.append(None)
            else:
                n += 1
                m.append(n)
        maps[nm] = m
    return maps


def fmt_detail(detail, pos_maps, col):
    """'name:D212' per sequence; gaps shown as 'name:-'."""
    out = []
    for nm, r in sorted(detail.items()):
        pos = pos_maps[nm][col]
        out.append(f"{nm}:{r}{pos}" if pos is not None else f"{nm}:{r}")
    return ", ".join(out)


def write_region_coords(f, region, groups_and_names, pos_maps, seq_by_name, indent):
    """Per-sequence real (ungapped, 1-based) coordinates of a region."""
    cols = [h["col"] for h in region]
    f.write(f"{indent}sequence coordinates (1-based, ungapped):\n")
    for glabel, names in groups_and_names:
        for nm in sorted(names):
            present = [c for c in cols if pos_maps[nm][c] is not None]
            if not present:
                f.write(f"{indent}  {nm} ({glabel}): all gap\n")
                continue
            first, last = pos_maps[nm][present[0]], pos_maps[nm][present[-1]]
            span = str(first) if first == last else f"{first}-{last}"
            residues = "".join(seq_by_name[nm][c] for c in present)
            note = "" if len(present) == len(cols) else f"  [{len(cols) - len(present)} gapped col(s)]"
            f.write(f"{indent}  {nm} ({glabel}): {span} ({residues}){note}\n")


def write_per_seq_tsv(path, labelled_regions, groups_and_names, pos_maps, seq_by_name,
                      functional):
    """
    Long format: one row per (discriminating column x sequence).
    labelled_regions: list of (functional_group_name or None, members set or None, regions)
    'matches' = residue equals the discriminating residue (exact mode) or is a
    member of the class (functional mode); blank for gaps.
    """
    with open(path, "w") as f:
        headers = (["functional_group"] if functional else []) + [
            "region_id", "alignment_col", "sequence", "group", "residue", "position", "matches"]
        f.write("\t".join(headers) + "\n")
        for gname, members, regions in labelled_regions:
            for i, region in enumerate(regions):
                for h in region:
                    col = h["col"]
                    for glabel, names in groups_and_names:
                        for nm in names:
                            r = seq_by_name[nm][col]
                            pos = pos_maps[nm][col]
                            if pos is None:
                                match = ""
                            elif members is not None:
                                match = "yes" if r.upper() in members else "no"
                            else:
                                match = "yes" if r == h["residue"] else "no"
                            row = ([gname] if functional else []) + [
                                str(i), str(col), nm, glabel, r,
                                str(pos) if pos is not None else "", match]
                            f.write("\t".join(row) + "\n")


def merge_into_regions(hits):
    """Merge consecutive (by alignment column) hits into contiguous regions."""
    if not hits:
        return []
    hits = sorted(hits, key=lambda h: h["col"])
    regions = [[hits[0]]]
    for h in hits[1:]:
        if h["col"] == regions[-1][-1]["col"] + 1:
            regions[-1].append(h)
        else:
            regions.append([h])
    return regions


def region_label(region, ref_name, ref_seq):
    cols = [h["col"] for h in region]
    ref_positions = [alignment_col_to_ungapped_pos(ref_seq, c) for c in cols]
    if len(region) == 1:
        if ref_positions[0] is not None:
            return f"{ref_name}:{ref_positions[0]}"
        return f"(gap in {ref_name} at col {cols[0]})"
    start, end = ref_positions[0], ref_positions[-1]
    if start is not None and end is not None:
        return f"{ref_name}:{start}-{end}"
    return f"alignment cols {cols[0]}-{cols[-1]}"


def fmt_counts(counter):
    return ", ".join(f"{r}:{n}" for r, n in counter.most_common()) or "none"


# ---------------------------------------------------------------------------
# Exact-identity analysis (unchanged logic)
# ---------------------------------------------------------------------------

def find_discriminating_columns(records, group_of, group_a, group_b,
                                 min_ingroup_frac, max_outgroup_frac,
                                 min_outgroup_coverage):
    """
    records: list of (name, seq) in alignment order
    group_of: {name: group_label}
    Returns a list of dicts, one per discriminating column.

    min_outgroup_coverage guards against a heavily-gapped column looking like
    a "discriminating" one just because most of the outgroup isn't aligned
    there at all (0 gapped members can't provide evidence of absence).
    """
    a_names, b_names = split_groups(records, group_of, group_a, group_b)
    seq_by_name = dict(records)
    aln_len = len(records[0][1])

    results = []
    for col in range(aln_len):
        a_residues = column_residues(seq_by_name, a_names, col)
        b_residues = column_residues(seq_by_name, b_names, col)

        if not a_residues:
            continue

        outgroup_coverage = len(b_residues) / len(b_names) if b_names else 0.0
        if outgroup_coverage < min_outgroup_coverage:
            continue

        a_counts = Counter(a_residues)
        candidate, count = a_counts.most_common(1)[0]
        ingroup_frac = count / len(a_names)  # denominator = full ingroup, not just non-gap
        if ingroup_frac < min_ingroup_frac:
            continue

        b_with_candidate = sum(1 for r in b_residues if r == candidate)
        outgroup_frac = b_with_candidate / len(b_names) if b_names else 0.0
        if outgroup_frac > max_outgroup_frac:
            continue

        results.append({
            "col": col,
            "residue": candidate,
            "n_ingroup_match": count,
            "n_ingroup_total": len(a_names),
            "n_ingroup_gapped": len(a_names) - len(a_residues),
            "ingroup_frac": ingroup_frac,
            "n_outgroup_match": b_with_candidate,
            "n_outgroup_total": len(b_names),
            "n_outgroup_gapped": len(b_names) - len(b_residues),
            "a_detail": {nm: seq_by_name[nm][col] for nm in a_names},
            "b_detail": {nm: seq_by_name[nm][col] for nm in b_names},
        })

    return results, a_names, b_names


# ---------------------------------------------------------------------------
# Functional-class analysis
# ---------------------------------------------------------------------------

def load_functional_groups(path, selected=None):
    """
    Returns {group_name: {"members": set_of_uppercase_residues, "description": str}}
    in file order, optionally restricted to `selected` names.
    """
    if not os.path.exists(path):
        sys.exit(f"Error: functional groups file {path} not found.")
    with open(path) as fh:
        try:
            data = json.load(fh)
        except json.JSONDecodeError as e:
            sys.exit(f"Error: could not parse {path}: {e}")

    raw = data.get("groups", data)
    groups = {}
    for name, spec in raw.items():
        if name.startswith("_"):
            continue
        if isinstance(spec, str):
            residues, desc = spec, ""
        elif isinstance(spec, dict) and "residues" in spec:
            residues, desc = spec["residues"], spec.get("description", "")
        else:
            sys.exit(f"Error: group '{name}' in {path} needs a 'residues' string.")
        members = {c.upper() for c in residues if not c.isspace()}
        if not members:
            sys.exit(f"Error: group '{name}' in {path} has no residues.")
        groups[name] = {"members": members, "description": desc}

    if selected:
        missing = [g for g in selected if g not in groups]
        if missing:
            sys.exit(f"Error: functional group(s) not in {path}: {', '.join(missing)}. "
                     f"Available: {', '.join(groups)}")
        groups = {g: groups[g] for g in selected}

    return groups


def looks_like_nucleotide(records, threshold=0.9):
    counts = Counter(c.upper() for _, s in records for c in s if c not in GAP_CHARS)
    total = sum(counts.values())
    if total == 0:
        return False
    return sum(counts[c] for c in "ACGTUN") / total >= threshold


def find_functional_columns(records, a_names, b_names, func_groups,
                            min_ingroup_frac, max_outgroup_frac,
                            min_outgroup_coverage, exact_cols):
    """
    For each functional class, find columns where the class (any member residue)
    is present in >= min_ingroup_frac of the ingroup and <= max_outgroup_frac of
    the outgroup. Returns {group_name: [hit dicts]}.
    """
    seq_by_name = dict(records)
    aln_len = len(records[0][1])
    results = {g: [] for g in func_groups}

    for col in range(aln_len):
        a_residues = column_residues(seq_by_name, a_names, col)
        b_residues = column_residues(seq_by_name, b_names, col)

        if not a_residues:
            continue
        outgroup_coverage = len(b_residues) / len(b_names) if b_names else 0.0
        if outgroup_coverage < min_outgroup_coverage:
            continue

        for gname, g in func_groups.items():
            members = g["members"]
            a_in = [r.upper() for r in a_residues if r.upper() in members]
            ingroup_frac = len(a_in) / len(a_names)  # full-ingroup denominator, as in exact test
            if ingroup_frac < min_ingroup_frac:
                continue

            b_in = [r.upper() for r in b_residues if r.upper() in members]
            outgroup_frac = len(b_in) / len(b_names) if b_names else 0.0
            if outgroup_frac > max_outgroup_frac:
                continue

            results[gname].append({
                "col": col,
                "residue": "".join(sorted(set(a_in))),
                "n_ingroup_match": len(a_in),
                "n_ingroup_total": len(a_names),
                "n_ingroup_gapped": len(a_names) - len(a_residues),
                "ingroup_counts": Counter(a_in),
                "n_outgroup_match": len(b_in),
                "n_outgroup_total": len(b_names),
                "n_outgroup_gapped": len(b_names) - len(b_residues),
                "outgroup_counts": Counter(r.upper() for r in b_residues),
                "also_exact": col in exact_cols,
                "a_detail": {nm: seq_by_name[nm][col] for nm in a_names},
                "b_detail": {nm: seq_by_name[nm][col] for nm in b_names},
            })

    return results


def col_motif(hit):
    """Single residue as-is; a mix of class members as [DE]."""
    r = hit["residue"]
    return r if len(r) == 1 else f"[{r}]"


def write_functional_reports(args, func_groups, func_hits, a_names, b_names, ref_name, ref_seq,
                             pos_maps, seq_by_name):
    txt_path = os.path.join(OUTPUT_DIR, f"{args.label}_functional_positions.txt")
    tsv_path = os.path.join(OUTPUT_DIR, f"{args.label}_functional_positions.tsv")
    per_seq_path = os.path.join(OUTPUT_DIR, f"{args.label}_functional_positions_per_seq.tsv")
    groups_and_names = [(args.group_a, a_names), (args.group_b, b_names)]

    with open(txt_path, "w") as f:
        f.write(f"Functionally discriminating positions: {args.label}\n")
        f.write(f"Alignment: {args.alignment}\n")
        f.write(f"Functional classes: {args.functional}\n")
        f.write(f"Group A (ingroup):  {args.group_a}  [{', '.join(sorted(a_names))}]\n")
        f.write(f"Group B (outgroup): {args.group_b}  [{', '.join(sorted(b_names))}]\n")
        f.write(f"Thresholds: >= {args.min_ingroup_frac:.0%} of ingroup carry a class member, "
                f"<= {args.max_outgroup_frac:.0%} of outgroup do, "
                f"outgroup column coverage >= {args.min_outgroup_coverage:.0%}\n")
        f.write(f"Reference for residue numbering: {ref_name}\n")
        f.write("[exact] marks columns that ALSO pass the exact-identity test; "
                "unmarked columns are functional-only hits.\n")
        f.write("=" * 90 + "\n\n")

        for gname, g in func_groups.items():
            hits = func_hits[gname]
            regions = merge_into_regions(hits)
            n_func_only = sum(1 for h in hits if not h["also_exact"])
            f.write(f"### {gname}  ({', '.join(sorted(g['members']))})\n")
            if g["description"]:
                f.write(f"    {g['description']}\n")
            f.write(f"    {len(hits)} column(s) in {len(regions)} region(s); "
                    f"{n_func_only} functional-only\n\n")

            for region in regions:
                cols = [h["col"] for h in region]
                motif = "".join(col_motif(h) for h in region)
                f.write(f"  {region_label(region, ref_name, ref_seq)}  ({motif})\n")
                f.write(f"    alignment columns: {cols[0]}-{cols[-1]}\n")
                write_region_coords(f, region, groups_and_names, pos_maps, seq_by_name, "    ")
                for h in region:
                    tag = " [exact]" if h["also_exact"] else ""
                    f.write(f"    col {h['col']}{tag}: "
                            f"ingroup {h['n_ingroup_match']}/{h['n_ingroup_total']} "
                            f"({fmt_counts(h['ingroup_counts'])}; {h['n_ingroup_gapped']} gapped), "
                            f"outgroup {h['n_outgroup_match']}/{h['n_outgroup_total']} in class "
                            f"(residues {fmt_counts(h['outgroup_counts'])}; "
                            f"{h['n_outgroup_gapped']} gapped)\n")
                    a_str = fmt_detail(h["a_detail"], pos_maps, h["col"])
                    b_str = fmt_detail(h["b_detail"], pos_maps, h["col"])
                    f.write(f"      {args.group_a}: {a_str}\n")
                    f.write(f"      {args.group_b}: {b_str}\n")
                f.write("\n")

            if not regions:
                f.write("  No columns met the thresholds for this class.\n\n")

    with open(tsv_path, "w") as f:
        headers = ["functional_group", "region_id", "alignment_col", f"{ref_name}_pos",
                   "ingroup_residues", "n_ingroup_match", "n_ingroup_total", "n_ingroup_gapped",
                   "n_outgroup_match", "n_outgroup_total", "n_outgroup_gapped",
                   "outgroup_residues", "also_exact"]
        f.write("\t".join(headers) + "\n")
        for gname in func_groups:
            for i, region in enumerate(merge_into_regions(func_hits[gname])):
                for h in region:
                    ref_pos = alignment_col_to_ungapped_pos(ref_seq, h["col"])
                    row = [
                        gname, str(i), str(h["col"]),
                        str(ref_pos) if ref_pos is not None else "",
                        fmt_counts(h["ingroup_counts"]),
                        str(h["n_ingroup_match"]), str(h["n_ingroup_total"]),
                        str(h["n_ingroup_gapped"]),
                        str(h["n_outgroup_match"]), str(h["n_outgroup_total"]),
                        str(h["n_outgroup_gapped"]),
                        fmt_counts(h["outgroup_counts"]),
                        "yes" if h["also_exact"] else "no",
                    ]
                    f.write("\t".join(row) + "\n")

    write_per_seq_tsv(
        per_seq_path,
        [(g, func_groups[g]["members"], merge_into_regions(func_hits[g])) for g in func_groups],
        groups_and_names, pos_maps, seq_by_name, functional=True,
    )

    return txt_path, tsv_path, per_seq_path


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description="Find alignment columns/regions that discriminate one group from another"
    )
    parser.add_argument("--alignment", required=True, help="Aligned FASTA (DNA or protein)")
    parser.add_argument("--groupings", required=True, help="NAME<TAB>GROUP file")
    parser.add_argument("--group-a", required=True, help="Ingroup label (from the groupings file)")
    parser.add_argument("--group-b", required=True, help="Outgroup label (from the groupings file)")
    parser.add_argument("--label", required=True, help="Output filename prefix, e.g. IS30_tpases")
    parser.add_argument("--min-ingroup-frac", type=float, default=1.0,
                        help="Min fraction of ingroup sharing a residue (default 1.0 = all)")
    parser.add_argument("--max-outgroup-frac", type=float, default=0.0,
                        help="Max fraction of outgroup allowed to share it (default 0.0 = none)")
    parser.add_argument("--min-outgroup-coverage", type=float, default=0.5,
                        help="Min fraction of outgroup that must be non-gap at a column for it "
                             "to count as evidence of absence (default 0.5)")
    parser.add_argument("--reference", default=None,
                        help="Element name to report ungapped residue numbers against "
                             "(default: first ingroup member)")
    parser.add_argument("--functional", nargs="?", const=DEFAULT_FUNCTIONAL_JSON, default=None,
                        metavar="JSON",
                        help="Also test amino-acid functional classes from this JSON "
                             f"(default path if flag given alone: {DEFAULT_FUNCTIONAL_JSON}). "
                             "Protein alignments only.")
    parser.add_argument("--functional-groups", default=None,
                        help="Comma-separated class names to test with --functional "
                             "(default: all classes in the JSON), "
                             "e.g. acidic,cytosine_readers,guanine_readers")
    args = parser.parse_args()

    if not os.path.exists(args.alignment):
        sys.exit(f"Error: {args.alignment} not found.")
    if not os.path.exists(args.groupings):
        sys.exit(f"Error: {args.groupings} not found.")
    if args.functional_groups and not args.functional:
        sys.exit("Error: --functional-groups requires --functional.")

    recs = list(SeqIO.parse(args.alignment, "fasta"))
    if len(recs) < 2:
        sys.exit(f"Error: {args.alignment} has fewer than 2 sequences.")
    records = [(r.id, str(r.seq)) for r in recs]

    func_groups = None
    if args.functional:
        if looks_like_nucleotide(records):
            sys.exit(f"Error: --functional is for protein alignments, but {args.alignment} "
                     "looks like DNA/RNA.")
        selected = ([g.strip() for g in args.functional_groups.split(",") if g.strip()]
                    if args.functional_groups else None)
        func_groups = load_functional_groups(args.functional, selected)

    groups = load_groupings(args.groupings)
    group_of = {name: lookup_group(groups, name) for name, _ in records}

    unassigned = [nm for nm, g in group_of.items() if g is None]
    if unassigned:
        print(f"WARNING: {len(unassigned)} sequence(s) not found in groupings file "
              f"(excluded from both groups): {', '.join(unassigned)}")

    hits, a_names, b_names = find_discriminating_columns(
        records, group_of, args.group_a, args.group_b,
        args.min_ingroup_frac, args.max_outgroup_frac, args.min_outgroup_coverage
    )

    if not a_names:
        sys.exit(f"Error: no sequences assigned to group '{args.group_a}' in {args.groupings}.")
    if not b_names:
        sys.exit(f"Error: no sequences assigned to group '{args.group_b}' in {args.groupings}.")

    ref_name = args.reference or a_names[0]
    ref_seq = dict(records).get(ref_name)
    if ref_seq is None:
        sys.exit(f"Error: reference '{ref_name}' not found in alignment.")

    regions = merge_into_regions(hits)
    seq_by_name = dict(records)
    pos_maps = build_position_maps(records)
    groups_and_names = [(args.group_a, a_names), (args.group_b, b_names)]

    os.makedirs(OUTPUT_DIR, exist_ok=True)

    # --- Text report ---
    txt_path = os.path.join(OUTPUT_DIR, f"{args.label}_discriminating_positions.txt")
    with open(txt_path, "w") as f:
        f.write(f"Discriminating positions: {args.label}\n")
        f.write(f"Alignment: {args.alignment}\n")
        f.write(f"Group A (ingroup):  {args.group_a}  [{', '.join(sorted(a_names))}]\n")
        f.write(f"Group B (outgroup): {args.group_b}  [{', '.join(sorted(b_names))}]\n")
        f.write(f"Thresholds: >= {args.min_ingroup_frac:.0%} of ingroup agree, "
                f"<= {args.max_outgroup_frac:.0%} of outgroup share it, "
                f"outgroup column coverage >= {args.min_outgroup_coverage:.0%}\n")
        f.write(f"Reference for residue numbering: {ref_name}\n")
        f.write("=" * 90 + "\n\n")

        f.write(f"{len(hits)} discriminating column(s) in {len(regions)} region(s)\n\n")

        for region in regions:
            cols = [h["col"] for h in region]
            residues = "".join(h["residue"] for h in region)
            f.write(f"{region_label(region, ref_name, ref_seq)}  ({residues})\n")
            f.write(f"  alignment columns: {cols[0]}-{cols[-1]}\n")
            write_region_coords(f, region, groups_and_names, pos_maps, seq_by_name, "  ")
            for h in region:
                f.write(f"  col {h['col']}: '{h['residue']}' — "
                        f"ingroup {h['n_ingroup_match']}/{h['n_ingroup_total']} "
                        f"({h['n_ingroup_gapped']} gapped), "
                        f"outgroup {h['n_outgroup_match']}/{h['n_outgroup_total']} "
                        f"({h['n_outgroup_gapped']} gapped)\n")
                a_str = fmt_detail(h["a_detail"], pos_maps, h["col"])
                b_str = fmt_detail(h["b_detail"], pos_maps, h["col"])
                f.write(f"    {args.group_a}: {a_str}\n")
                f.write(f"    {args.group_b}: {b_str}\n")
            f.write("\n")

        if not regions:
            f.write("No columns met the thresholds. Try loosening --min-ingroup-frac "
                    "and/or raising --max-outgroup-frac.\n")

    print(f"Report: {txt_path}")

    # --- TSV (one row per discriminating column, for downstream use) ---
    tsv_path = os.path.join(OUTPUT_DIR, f"{args.label}_discriminating_positions.tsv")
    with open(tsv_path, "w") as f:
        headers = ["region_id", "alignment_col", f"{ref_name}_pos", "residue",
                   "n_ingroup_match", "n_ingroup_total", "n_ingroup_gapped",
                   "n_outgroup_match", "n_outgroup_total", "n_outgroup_gapped"]
        f.write("\t".join(headers) + "\n")
        for i, region in enumerate(regions):
            for h in region:
                ref_pos = alignment_col_to_ungapped_pos(ref_seq, h["col"])
                row = [
                    str(i), str(h["col"]), str(ref_pos) if ref_pos is not None else "",
                    h["residue"],
                    str(h["n_ingroup_match"]), str(h["n_ingroup_total"]), str(h["n_ingroup_gapped"]),
                    str(h["n_outgroup_match"]), str(h["n_outgroup_total"]), str(h["n_outgroup_gapped"]),
                ]
                f.write("\t".join(row) + "\n")

    print(f"TSV:    {tsv_path}")

    per_seq_path = os.path.join(OUTPUT_DIR, f"{args.label}_discriminating_positions_per_seq.tsv")
    write_per_seq_tsv(per_seq_path, [(None, None, regions)], groups_and_names,
                      pos_maps, seq_by_name, functional=False)
    print(f"Per-sequence coordinates: {per_seq_path}")
    print(f"\n{len(hits)} discriminating column(s) in {len(regions)} region(s)")

    # --- Functional-class analysis ---
    if func_groups:
        exact_cols = {h["col"] for h in hits}
        func_hits = find_functional_columns(
            records, a_names, b_names, func_groups,
            args.min_ingroup_frac, args.max_outgroup_frac, args.min_outgroup_coverage,
            exact_cols,
        )
        f_txt, f_tsv, f_per_seq = write_functional_reports(
            args, func_groups, func_hits, a_names, b_names, ref_name, ref_seq,
            pos_maps, seq_by_name,
        )
        print(f"\nFunctional report: {f_txt}")
        print(f"Functional TSV:    {f_tsv}")
        print(f"Functional per-sequence coordinates: {f_per_seq}")
        for gname, ghits in func_hits.items():
            n_only = sum(1 for h in ghits if not h["also_exact"])
            print(f"  {gname:<28} {len(ghits):>4} column(s), "
                  f"{len(merge_into_regions(ghits)):>3} region(s), {n_only:>4} functional-only")

    if unassigned:
        print(f"({len(unassigned)} sequence(s) excluded as unassigned — see warning above)")


if __name__ == "__main__":
    main()