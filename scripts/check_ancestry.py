"""
Are the hits from find_residues.py / find_motifs.py just down to shared ancestry?

Close relatives share lots of residues simply by descent, so:
  1. Build an ML tree with IQ-TREE (ModelFinder picks the model, 1000 UFBoot) and
     count how often Group A membership has to change on it (parsimony):
     1 = Group A is one branch, 2+ = it's spread over separate branches.
  2. Re-score every other way of picking the same number of elements as
     "Group A" (or 500 random ones) with the same rules as find_residues /
     find_motifs (default thresholds).
If the real grouping beats groupings that are just as closely related and just
as spread over the tree, ancestry alone doesn't explain the hits. If Group A
is one tight branch, ancestry and function can't be told apart.

    python scripts/check_ancestry.py --family Tn3_CG --groupings input/groupings/Tn3_CG_groupings.txt

-> output/ancestry_check/<family>/<family>.txt           summary
   output/ancestry_check/<family>/<family>_identity.md   pairwise % identity matrix + group means
   output/ancestry_check/<family>/iqtree/                IQ-TREE run
   output/figures/<family>/<family>_tree.png              tree (midpoint rooted, UFBoot on branches)
   output/figures/<family>/<family>_ancestry_residues.png / _motifs.png   real vs other groupings
"""

import itertools
import random
import subprocess

import matplotlib.pyplot as plt
import numpy as np
from Bio import Phylo

from common import COLOUR_A, COLOUR_B, alignment_path, base_args, load_two_groups, output_path

MAX_GROUPINGS = 500
MIN_K = 4  # shortest motif, same as find_motifs.py


def residue_hits(grid, a, b):
    # find_residues default rule: all of a share a residue that no non-gap b has
    n = 0
    for col in grid.T:
        b_res = set(col[b]) - {"-"}
        if col[a[0]] != "-" and all(col[a] == col[a[0]]) and col[a[0]] not in b_res \
                and len(col[b][col[b] != "-"]) >= 0.5 * len(b):
            n += 1
    return n


def motif_hits(raw, a, b):
    # find_motifs default rule: motifs in all of a and none of b, counted at their longest
    hits, k = set(), MIN_K
    while True:
        sets = [{s[i:i + k] for i in range(len(s) - k + 1) if "X" not in s[i:i + k]} for s in raw]
        shared = set.intersection(*(sets[i] for i in a))
        if not shared:
            break
        hits |= {m for m in shared if not any(m in sets[i] for i in b)}
        k += 1
    return len(hits - {sub for m in hits for sub in (m[:-1], m[1:])})


def changes(tree, in_a):
    # min number of in/out-of-Group-A switches on the tree (Sankoff parsimony, works with polytomies)
    def cost(clade):  # -> (cost if not in A, cost if in A)
        if clade.is_terminal():
            return (np.inf, 0) if clade.name in in_a else (0, np.inf)
        total = [0, 0]
        for c in map(cost, clade.clades):
            for s in (0, 1):
                total[s] += min(c[s], c[1 - s] + 1)
        return total
    return int(min(cost(tree.root)))


def ml_tree(seqs, names, fam):
    folder = output_path("ancestry_check", fam, "").parent / "iqtree"
    folder.mkdir(exist_ok=True)
    # leaves are named 0..N-1 so IQ-TREE doesn't mangle any names
    (folder / f"{fam}.fasta").write_text("".join(f">{i}\n{seqs[n]}\n" for i, n in enumerate(names)))
    subprocess.run(["iqtree2", "-s", f"{fam}.fasta", "-st", "AA", "-m", "MFP", "-B", "1000", "-seed", "1",
                    "-T", "AUTO", "-pre", fam, "-redo", "-quiet"], cwd=folder, check=True)
    model = next(l.split(":", 1)[1].strip() for l in open(folder / f"{fam}.iqtree") if l.startswith("Best-fit model"))
    tree = Phylo.read(folder / f"{fam}.treefile", "newick")

    # Bio.Phylo puts support values on the wrong branches when it reroots, so remember
    # support by split (the set of leaves on the side without leaf "0") and put it back after
    leaves = frozenset(c.name for c in tree.get_terminals())
    def split(clade):
        side = frozenset(c.name for c in clade.get_terminals())
        return side if "0" not in side else leaves - side
    support = {split(c): c.confidence for c in tree.get_nonterminals() if c.confidence is not None}
    tree.root_at_midpoint()
    seen = set()
    for c in tree.get_nonterminals():
        # the two branches either side of the root are the same split, so only label one
        c.confidence = None if c is tree.root or split(c) in seen else support.get(split(c))
        seen.add(split(c))
    return tree, model


def plot_tree(tree, names, n_a, path):
    x = tree.depths()
    y = {tip: i for i, tip in enumerate(tree.get_terminals())}
    for clade in tree.get_nonterminals(order="postorder"):
        y[clade] = (y[clade.clades[0]] + y[clade.clades[-1]]) / 2
    parent = {child: clade for clade in tree.get_nonterminals() for child in clade.clades}
    x_max = max(x.values())

    fig, ax = plt.subplots(figsize=(6, 0.3 * len(names) + 0.8))
    lines = [(x[parent[c]], y[c], x[c], y[c]) for c in parent] + \
            [(x[c], y[c.clades[0]], x[c], y[c.clades[-1]]) for c in tree.get_nonterminals()]
    for x0, y0, x1, y1 in lines:
        ax.plot([x0, x1], [y0, y1], color="black", lw=1.2, solid_capstyle="butt")
    # names in a column on the right, with dotted leaders, so they never sit on a branch
    texts = []
    for tip in tree.get_terminals():
        i = int(tip.name)
        ax.plot([x[tip], x_max], [y[tip], y[tip]], color="#bbbbbb", lw=0.6, ls=(0, (1, 2)))
        lines.append((x[tip], y[tip], x_max, y[tip]))
        texts.append(ax.annotate(names[i], (x_max, y[tip]), xytext=(4, 0), textcoords="offset points",
                                 va="center", fontsize=9, color=COLOUR_A if i < n_a else COLOUR_B))
    ax.set_xlim(0, x_max)
    ax.set_ylim(len(names) - 0.5, -0.5)
    ax.set_xlabel("Substitutions per site", fontsize=9)
    ax.set_yticks([])
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)

    # UFBoot values: try a few spots and take the first that doesn't touch any line or text.
    # Preferably above/below the node's own branch, then right of the node, and only as a
    # last resort hanging off past the start of the branch.
    fig.canvas.draw()
    renderer, px = fig.canvas.get_renderer(), ax.transData.transform
    def clashes(box):
        box = box.padded(1)
        for x0, y0, x1, y1 in lines:
            (ax0, ay0), (ax1, ay1) = px((x0, y0)), px((x1, y1))
            if min(ax0, ax1) - 0.6 <= box.x1 and max(ax0, ax1) + 0.6 >= box.x0 \
                    and min(ay0, ay1) - 0.6 <= box.y1 and max(ay0, ay1) + 0.6 >= box.y0:
                return True
        return any(box.overlaps(t.get_window_extent(renderer)) for t in texts)
    on_branch = [((-3, 2), "right", "bottom"), ((-3, -2), "right", "top")]
    spots = [(*s, True) for s in on_branch] + \
            [((dx, dy), "left", "center", False) for dy in (0, 4, -4, 8, -8) for dx in (3, 10)] + \
            [(*s, False) for s in on_branch]
    for clade in tree.get_nonterminals():
        if clade.confidence is None:
            continue
        branch_start = px((x[parent[clade]], 0))[0] if clade in parent else np.inf
        for offset, ha, va, must_fit_branch in spots:
            t = ax.annotate(f"{clade.confidence:.0f}", (x[clade], y[clade]), xytext=offset, textcoords="offset points",
                            ha=ha, va=va, fontsize=6.5, color="#666666")
            box = t.get_window_extent(renderer)
            if not clashes(box) and not (must_fit_branch and box.x0 < branch_start + 2):
                texts.append(t)
                break
            t.remove()
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def plot_groupings(scores, real_key, key, fit, title, xlabel, path):
    real = scores[real_key]
    others = [s for k, s in scores.items() if k != real_key]
    jitter = random.Random(1)  # a little vertical jitter so stacked whole-number counts stay visible
    fig, ax = plt.subplots(figsize=(5, 3.6))
    for same, style, label in ((False, dict(color="#bbbbbb", s=16), "Other groupings"),
                               (True, dict(facecolor="none", edgecolor="black", s=26), "Same tree spread")):
        pts = [(s["identity"] * 100, s[key] + jitter.uniform(-0.15, 0.15))
               for s in others if (s["changes"] == real["changes"]) == same]
        if pts:
            ax.scatter(*zip(*pts), lw=0.8, label=label, **style)
    xs = np.linspace(min(s["identity"] for s in scores.values()), real["identity"], 50)
    ax.plot(xs * 100, np.polyval(fit, xs), color="#888888", ls="--", lw=1, label="Trend")
    ax.scatter(real["identity"] * 100, real[key], marker="*", s=220, color=COLOUR_A, zorder=3, label="Real grouping")
    ax.set_ylim(-0.5, max(s[key] for s in scores.values()) * 1.2 + 1)
    ax.set_xlabel(xlabel, fontsize=9)
    ax.set_ylabel("Hits", fontsize=9)
    ax.set_title(title, loc="left", fontsize=10)
    ax.legend(fontsize=7, loc="upper left", frameon=False)
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)


args = base_args().parse_args()
fam, A, B = args.family, args.group_a, args.group_b

seqs, a_names, b_names = load_two_groups(alignment_path(fam), args.groupings, A, B)
names = a_names + b_names
N = len(names)
grid = np.array([list(seqs[n]) for n in names])
raw = [seqs[n].replace("-", "") for n in names]
real_a = tuple(range(len(a_names)))

# pairwise % identity, over columns where both have a residue
ident = np.ones((N, N))
for i, j in itertools.combinations(range(N), 2):
    both = (grid[i] != "-") & (grid[j] != "-")
    ident[i, j] = ident[j, i] = (grid[i][both] == grid[j][both]).mean()

tree, model = ml_tree(seqs, names, fam)

# score the real grouping and every other one with the same number of Group A elements
groupings = list(itertools.combinations(range(N), len(real_a)))
if len(groupings) > MAX_GROUPINGS:
    groupings = [real_a] + random.Random(0).sample(groupings, MAX_GROUPINGS)
scores = {}
for a in set(groupings):
    b = [i for i in range(N) if i not in a]
    scores[a] = {"identity": np.mean([ident[i, j] for i, j in itertools.combinations(a, 2)]),
                 "changes": changes(tree, {str(i) for i in a}),
                 "residues": residue_hits(grid, list(a), b),
                 "motifs": motif_hits(raw, list(a), b)}
real = scores[real_a]
others = [s for k, s in scores.items() if k != real_a]
similar = [s for s in others if s["changes"] == real["changes"]]

# expected hits for a grouping this closely related: straight line through all the other groupings
fits = {key: np.polyfit([s["identity"] for s in others], [s[key] for s in others], 1) for key in ("residues", "motifs")}
outside = real["identity"] > max(s["identity"] for s in others)

lines = [
    f"{fam}: is {A} vs {B} explained by ancestry?",
    f"  {A}: {', '.join(a_names)}",
    f"  {B}: {', '.join(b_names)}",
    "",
    f"{A} mean % identity: {real['identity']:.0%}   (all pairs: {ident[np.triu_indices(N, 1)].mean():.0%})",
    f"ML tree: IQ-TREE, best-fit model {model}, 1000 UFBoot replicates, midpoint rooted",
    f"{A} membership changes at least {real['changes']} time(s) on the tree "
    f"({'a single branch' if real['changes'] == 1 else 'spread over separate branches'})",
    f"Compared against {len(others)} other groupings of {len(real_a)} elements, "
    f"{len(similar)} of them just as spread over the tree.",
]
for key, label in (("residues", "Discriminating residues"), ("motifs", "Motifs")):
    lines += ["", f"{label}: {real[key]}",
              f"  trend value for a grouping this closely related: {max(0, np.polyval(fits[key], real['identity'])):.1f}"
              + ("  (extrapolated: no other grouping is this closely related)" if outside else ""),
              f"  other groupings with as many or more: {sum(s[key] >= real[key] for s in others)}/{len(others)}",
              "  ... of those just as spread over the tree: "
              + (f"{sum(s[key] >= real[key] for s in similar)}/{len(similar)}" if similar else "none to compare with")]
txt = output_path("ancestry_check", fam, ".txt")
txt.write_text("\n".join(lines) + "\n")

# identity matrix as a markdown table (the tree doesn't show % identity any more)
tag = lambda i: f"{names[i]} ({'A' if i < len(a_names) else 'B'})"
ia, ib = range(len(a_names)), range(len(a_names), N)
within = lambda g: np.mean([ident[i, j] for i, j in itertools.combinations(g, 2)])
md = [f"## {fam}", "", "| | " + " | ".join(map(tag, range(N))) + " |", "|---|" + "---:|" * N]
md += [f"| **{tag(i)}** | " + " | ".join(f"{v:.0%}" for v in ident[i]) + " |" for i in range(N)]
md += ["", "| Comparison | Mean % identity |", "|---|---:|", f"| Within Group A | {within(ia):.0%} |",
       f"| Within Group B | {within(ib):.0%} |", f"| Between A and B | {np.mean(ident[np.ix_(ia, ib)]):.0%} |", ""]
output_path("ancestry_check", fam, "_identity.md").write_text("\n".join(md))

xlabel = f"Mean % identity within {A}"
plot_tree(tree, names, len(a_names), output_path("figures", fam, "_tree.png"))
plot_groupings(scores, real_a, "residues", fits["residues"], f"{fam}: discriminating residues", xlabel,
               output_path("figures", fam, "_ancestry_residues.png"))
if any(s["motifs"] for s in scores.values()):  # nothing to plot otherwise
    plot_groupings(scores, real_a, "motifs", fits["motifs"], f"{fam}: motifs", xlabel,
                   output_path("figures", fam, "_ancestry_motifs.png"))
