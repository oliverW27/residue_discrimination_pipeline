"""
Alignment-free version of find_residues.py: look for short motifs (k-mers) that
are found anywhere in all of Group A and nowhere in Group B.

k starts at 4 and goes up until Group A no longer shares anything. A motif
is dropped if it's just part of a longer hit, so each motif shows up once, at full length. Motifs containing X are skipped.

    python scripts/find_motifs.py --family Tn3_CG --groupings input/groupings/Tn3_CG_groupings.txt

-> output/kmers/<family>/<family>.txt / .tsv  (where each element has the motif, or its
   closest match with mismatches in lowercase)
"""

from common import alignment_path, base_args, load_two_groups, output_path


def kmers(seq, k):
    return {seq[i:i + k] for i in range(len(seq) - k + 1) if "X" not in seq[i:i + k]}


args = base_args().parse_args()
fam, A, B = args.family, args.group_a, args.group_b

seqs, a, b = load_two_groups(alignment_path(fam), args.groupings, A, B)
seqs = {n: s.replace("-", "") for n, s in seqs.items()}

hits, k = set(), 4
while True:
    sets = {n: kmers(seqs[n], k) for n in a + b}
    shared = set.intersection(*(sets[n] for n in a))
    if not shared:
        break
    hits |= {m for m in shared if not any(m in sets[n] for n in b)}
    k += 1
# keep each motif at its longest: drop anything that's a hit with one residue chopped off
motifs = sorted(hits - {sub for m in hits for sub in (m[:-1], m[1:])}, key=lambda m: (-len(m), m))

lines = [
    f"{fam}: motifs that discriminate {A} ({len(a)}) from {B} ({len(b)}), alignment-free",
    f"  {A}: {', '.join(a)}",
    f"  {B}: {', '.join(b)}",
    f"Rule: motif found anywhere in >= 100% of {A} and <= 0% of {B} (k >= 4)",
    f"Positions are each element's own residue numbers. For elements without the motif, the closest",
    "match is shown with mismatching residues in lowercase.",
    "",
    f"{len(motifs)} motifs ({len(hits)} before dropping shorter parts of longer motifs)",
]
tsv = ["motif\tlength\tsequence\tgroup\tpresent\tstart\tend\tmatch\tmismatches"]
for m in motifs:
    k = len(m)
    lines += ["", f"{m}  (length {k}, in {len(a)}/{len(a)} {A}, 0/{len(b)} {B})"]
    for group, names in ((A, a), (B, b)):
        for n in names:
            seq = seqs[n]
            if m in seq:
                starts = [i for i in range(len(seq) - k + 1) if seq.startswith(m, i)]
                lines.append(f"    {n:<10}{group:<12}{', '.join(f'{i + 1}-{i + k}' for i in starts)}")
                tsv += [f"{m}\t{k}\t{n}\t{group}\tyes\t{i + 1}\t{i + k}\t{m}\t0" for i in starts]
            else:
                # closest window: fewest mismatches, first one wins
                mm, i = min((sum(x != y for x, y in zip(seq[i:i + k], m)), i) for i in range(len(seq) - k + 1))
                window = "".join(x if x == y else x.lower() for x, y in zip(seq[i:i + k], m))
                lines.append(f"    {n:<10}{group:<12}absent; closest {window} at {i + 1}-{i + k} "
                             f"({mm} mismatch{'es' if mm > 1 else ''})")
                tsv.append(f"{m}\t{k}\t{n}\t{group}\tno\t{i + 1}\t{i + k}\t{window}\t{mm}")

txt = output_path("kmers", fam, ".txt")
txt.write_text("\n".join(lines) + "\n")
txt.with_suffix(".tsv").write_text("\n".join(tsv) + "\n")
