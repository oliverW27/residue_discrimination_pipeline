"""
Find alignment positions that discriminate Group A from Group B.

A column is a hit when ALL of Group A carry the same residue and NONE of the
non-gap Group B do. Gaps never count, and columns where more than
half of Group B is gap are skipped (absence there is just missing data).
Neighbouring hits are merged into stretches.

    python scripts/find_residues.py --family Tn3_CG --groupings input/groupings/Tn3_CG_groupings.txt

-> output/discriminating_positions/<family>/<family>.txt / .tsv
   output/figures/<family>/<family>_alignment.png
"""

import itertools
from collections import Counter

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch

from common import COLOUR_A, COLOUR_B, alignment_path, base_args, load_two_groups, output_path, own_numbers

CELLS = [("Same as consensus", "#d9d9d9"), ("Different", "#737373"), ("Gap", "#ffffff")]
HIT = "#b2182b"


def plot(seqs, names, n_a, cols, hits, ref_numbers, title, path):
    # grey = same as consensus (residue shared by 2+ elements), dark = different, white = gap, red band = hit
    grid = np.array([[seqs[n][c] for c in cols] for n in names])
    top = [Counter(c for c in col if c != "-").most_common(1)[0] for col in grid.T]
    consensus = np.array([res if count > 1 else "?" for res, count in top])
    codes = np.where(grid == consensus, 0, 1)
    codes[grid == "-"] = 2

    fig, ax = plt.subplots(figsize=(14, 0.3 * len(names) + 1.2))
    ax.imshow(codes, aspect="auto", interpolation="nearest",
              cmap=ListedColormap([c for _, c in CELLS]), vmin=-0.5, vmax=2.5)
    half = max(0.5, len(cols) / 800)  # wider hit bands in long alignments so they're still visible
    for x, col in enumerate(cols):
        if col in hits:
            ax.axvspan(x - half, x + half, color=HIT, alpha=0.6, lw=0)
    ax.axhline(n_a - 0.5, color="black", lw=1)

    ax.set_yticks(range(len(names)), names, fontsize=9)
    for i, lbl in enumerate(ax.get_yticklabels()):
        lbl.set_color(COLOUR_A if i < n_a else COLOUR_B)
    step = 50 if len(cols) < 800 else 200
    ticks = [x for x, col in enumerate(cols) if (ref_numbers[col] or 1) % step == 0]
    ax.set_xticks(ticks, [ref_numbers[cols[x]] for x in ticks], fontsize=8)
    ax.set_xlabel(f"{names[0]} position", fontsize=9)
    ax.set_title(title, loc="left", fontsize=10)
    legend = [Patch(facecolor=c, edgecolor="#999999", label=lbl) for lbl, c in CELLS] + [Patch(color=HIT, label="Hit")]
    ax.legend(handles=legend, loc="lower right", bbox_to_anchor=(1, 1), ncol=len(legend), fontsize=8,
              frameon=False, borderaxespad=0.2)
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)


args = base_args().parse_args()
fam, A, B = args.family, args.group_a, args.group_b

seqs, a, b = load_two_groups(alignment_path(fam), args.groupings, A, B)
names, group_of = a + b, {**{n: A for n in a}, **{n: B for n in b}}

# skip columns that are gap in every grouped element
cols = [c for c in range(len(seqs[a[0]])) if any(seqs[n][c] != "-" for n in names)]
hits = {}  # {column: the Group A residue}
for col in cols:
    a_res = {seqs[n][col] for n in a}
    b_res = [seqs[n][col] for n in b if seqs[n][col] != "-"]
    if len(a_res) == 1 and "-" not in a_res and not a_res & set(b_res) and len(b_res) >= 0.5 * len(b):
        hits[col] = a_res.pop()
# stretches = runs of neighbouring hit columns, longest first
stretches = sorted((list(run) for is_hit, run in itertools.groupby(cols, lambda c: c in hits) if is_hit),
                   key=lambda s: (-len(s), s[0]))
num = {n: own_numbers(seqs[n]) for n in names}
ref = a[0]  # positions are numbered by the first Group A element

lines = [
    f"{fam}: residues that discriminate {A} ({len(a)}) from {B} ({len(b)})",
    f"  {A}: {', '.join(a)}",
    f"  {B}: {', '.join(b)}",
    f"Rule: carried by >= 100% of {A} and <= 0% of non-gap {B}",
    f"Stretches are runs of neighbouring hit positions, longest first, numbered by {ref} position.",
    f"Each element's residues ('-' = gap) and own positions are shown.",
    "",
    f"{len(hits)} hit positions in {len(stretches)} stretches",
]
tsv = [f"stretch\tcolumn\t{ref}_pos\thits\tsequence\tgroup\tresidue\tposition"]
span_of = lambda first, last: "-".join(dict.fromkeys(map(str, (first, last))))  # "5-9", or just "5"
for run in stretches:
    span = span_of(num[ref][run[0]] or "-", num[ref][run[-1]] or "-")
    lines += ["", f"{ref} {span}  ({len(run)} position{'s' if len(run) > 1 else ''})"]
    for n in names:
        own = [num[n][c] for c in run if num[n][c]]
        lines.append(f"    {n:<10}{group_of[n]:<12}{''.join(seqs[n][c] for c in run):<{len(run) + 3}}"
                     f"{span_of(own[0], own[-1]) if own else 'gap'}")
    lines += [f"    {num[ref][c] or '-'}: {hits[c]}" for c in run]
    tsv += ["\t".join(map(str, [span, c, num[ref][c] or "", hits[c], n, group_of[n], seqs[n][c],
                                num[n][c] or ""])) for c in run for n in names]

txt = output_path("discriminating_positions", fam, ".txt")
txt.write_text("\n".join(lines) + "\n")
txt.with_suffix(".tsv").write_text("\n".join(tsv) + "\n")
plot(seqs, names, len(a), cols, hits, num[ref], f"{fam}: {len(hits)} hit positions",
     output_path("figures", fam, "_alignment.png"))
