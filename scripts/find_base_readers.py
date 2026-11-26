"""
Look for alignment positions where one group has a guanine reader and the other
a cytosine reader, i.e. a residue that could explain a G vs C preference in the
target flank (see run_base_readers.sh for how it was run).

Readers (main side-chain/base contacts in Luscombe et al. 2001, NAR 29:2860):
    G readers: R, K (--g-readers)      C readers: D, E

Each column gets a score, using fractions (gaps never count; Group B fractions
only use non-gap Group B, like find_residues.py):
    score = G(A) + C(B) - G(B) - C(A)       runs from -2 to +2
    +2 = every A has R/K and every B has D/E,  -2 = the other way round
Both directions are reported, since which group is "A" is arbitrary.

Low identity makes any one alignment shaky, so this is repeated on several
MAFFT alignments (built on the first run, then reused):
    auto           mafft --auto, same as align.py
    linsi / einsi / ginsi    L-INS-i (local), E-INS-i (long unalignable bits), G-INS-i (global)
    linsi_context  L-INS-i on ALL sequences in --tpases (extra homologs help the
                   alignment), then only the grouped elements are scored
Candidates are matched across alignments by the --ref element's residue number.

Significance: the same score is worked out for every other way of picking |A|
elements as Group A (or 5000 random ones).
    p_fw  = share of groupings whose BEST column anywhere scores at least as high
            (takes care of testing every column)
    p_col = share of groupings scoring at least as high at that same column

-> output/base_readers/<family>/<family>[_tag].txt / .tsv
   output/figures/<family>/<family>[_tag]_base_readers.png
"""

import itertools
import random
import subprocess
import tempfile

import matplotlib.pyplot as plt
import numpy as np
from Bio import SeqIO

from common import ROOT, base_args, element_name, load_groupings, load_two_groups, output_path, own_numbers

METHODS = {
    "auto": ["--auto"],
    "linsi": ["--localpair", "--maxiterate", "1000"],
    "einsi": ["--genafpair", "--ep", "0", "--maxiterate", "1000"],
    "ginsi": ["--globalpair", "--maxiterate", "1000"],
    "linsi_context": ["--localpair", "--maxiterate", "1000"],
}
C_READERS = "DE"
MIN_SCORE = 1.0  # report columns with |score| >= this...
TOP = 15         # ...but always show at least this many per direction
MAX_GROUPINGS = 5000


def get_alignment(method):
    out = ROOT / "output/IS_tpase_alignments" / fam / "variants" / f"{fam}_{method}.fasta"
    if not out.exists():
        groups = load_groupings(args.groupings)
        recs = [r for r in SeqIO.parse(args.tpases, "fasta") if method == "linsi_context" or element_name(r.id) in groups]
        with tempfile.NamedTemporaryFile("w", suffix=".fasta") as tmp:
            SeqIO.write(recs, tmp, "fasta")
            tmp.flush()
            # multithreaded --auto gives a different alignment, so keep that one single-threaded (= align.py)
            threads = [] if method == "auto" else ["--thread", str(args.threads)]
            cmd = ["mafft", *threads, "--quiet", *METHODS[method], tmp.name]
            aln = subprocess.run(cmd, capture_output=True, text=True, check=True).stdout
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(aln)
    return out


def scores(isG, isC, nongap, in_a):
    # score every column for lots of groupings at once; in_a is (groupings x sequences) bool
    in_a = in_a.astype(float)
    in_b = 1 - in_a
    nb = in_b @ nongap  # non-gap B per column
    gA, cA = (in_a @ isG) / in_a.sum(1, keepdims=True), (in_a @ isC) / in_a.sum(1, keepdims=True)
    gB, cB = (in_b @ isG) / nb, (in_b @ isC) / nb
    s = gA + cB - gB - cA
    s[nb < 0.5 * in_b.sum(1, keepdims=True)] = np.nan  # skip columns where most of B is gap
    return s, gA, gB, cA, cB


def analyse(path):
    seqs, a, b = load_two_groups(path, args.groupings, A, B)
    names = a + b
    grid = np.array([list(seqs[n]) for n in names])
    grid = grid[:, (grid != "-").any(0)]
    isG = np.isin(grid, list(args.g_readers)).astype(float)
    isC = np.isin(grid, list(C_READERS)).astype(float)
    nongap = (grid != "-").astype(float)

    s, gA, gB, cA, cB = (x[0] for x in scores(isG, isC, nongap, np.array([[n in a for n in names]])))
    null_in_a = np.zeros((len(combos), len(names)), bool)
    for i, combo in enumerate(combos):
        null_in_a[i, list(combo)] = True
    ns = scores(isG, isC, nongap, null_in_a)[0]
    null_best = {1: np.nanmax(ns, 1), -1: np.nanmax(-ns, 1)}

    nums = {n: own_numbers("".join(grid[i])) for i, n in enumerate(names)}
    rows = []
    for col in np.flatnonzero(~np.isnan(s)):
        sign = 1 if s[col] >= 0 else -1
        rows.append(dict(col=col, ref=nums[args.ref][col], score=s[col], gA=gA[col], gB=gB[col], cA=cA[col],
                         cB=cB[col], p_fw=np.mean(null_best[sign] >= sign * s[col] - 1e-9),
                         p_col=np.mean(sign * ns[:, col] >= sign * s[col] - 1e-9),
                         residues="".join(grid[:, col]), own=[nums[n][col] for n in names]))
    return names, a, b, rows


p = base_args()
p.add_argument("--tpases", required=True)
p.add_argument("--ref", required=True, help="element whose residue numbers are reported")
p.add_argument("--g-readers", default="RK")
p.add_argument("--tag", default="", help="suffix for the output files")
p.add_argument("--threads", type=int, default=8)
args = p.parse_args()
fam, A, B = args.family, args.group_a, args.group_b
suffix = f"_{args.tag}" if args.tag else ""

# null groupings, picked once and shared by every alignment
_, a0, b0 = load_two_groups(get_alignment("auto"), args.groupings, A, B)
combos = list(itertools.combinations(range(len(a0) + len(b0)), len(a0)))
if len(combos) > MAX_GROUPINGS:
    random.seed(1)
    combos = random.sample(combos, MAX_GROUPINGS)

results = {m: analyse(get_alignment(m)) for m in METHODS}
names, a, b = results["auto"][:3]

# {ref residue number: {alignment: row}}
by_ref = {}
for m in METHODS:
    for r in results[m][3]:
        if r["ref"] is not None:
            by_ref.setdefault(r["ref"], {})[m] = r


def candidate_block(ref_pos, sign):
    per = by_ref[ref_pos]
    best_m = max(per, key=lambda m: sign * per[m]["score"])
    best = per[best_m]
    n_pass = sum(sign * per[m]["score"] >= MIN_SCORE for m in per)
    lines = [f"{args.ref} {ref_pos}   best score {best['score']:+.2f} ({best_m}),  "
             f">= {MIN_SCORE:g} in {n_pass}/{len(METHODS)} alignments",
             "    " + "  ".join(f"{m}: {per[m]['score']:+.2f} (p_fw {per[m]['p_fw']:.3f})" if m in per else f"{m}: n/a"
                               for m in METHODS),
             f"    in {best_m}: G-readers A {best['gA']:.0%} / B {best['gB']:.0%};  "
             f"C-readers A {best['cA']:.0%} / B {best['cB']:.0%};  p_col {best['p_col']:.3f}"]
    for n, res, own in zip(names, best["residues"], best["own"]):
        reader = "G" if res in args.g_readers else "C" if res in C_READERS else ""
        lines.append(f"      {n:<10}{A if n in a else B:<10}{res} {str(own or 'gap'):>5}  {reader}")
    return lines, n_pass, best["score"]


lines = [
    f"{fam}: G-reader vs C-reader positions",
    f"  {A} ({len(a)}): {', '.join(a)}",
    f"  {B} ({len(b)}): {', '.join(b)}",
    f"G readers: {args.g_readers}   C readers: {C_READERS}",
    "score = G(A) + C(B) - G(B) - C(A), fractions; +2 = all A G-reader & all B C-reader, -2 = reverse",
    f"Alignments: {', '.join(METHODS)}. Positions numbered by {args.ref}.",
    f"Null: {len(combos)} groupings of {len(a)} elements as Group A.",
    "p_fw = share of groupings whose best column anywhere scores >= this (multiple-testing corrected)",
    "p_col = share of groupings scoring >= this at the same column",
    "",
]
for sign, title in [(1, f"G-readers in {A}, C-readers in {B}"), (-1, f"C-readers in {A}, G-readers in {B}")]:
    # rank by how many alignments pass, then by best score
    ranked = sorted(by_ref, key=lambda p: (-sum(sign * r["score"] >= MIN_SCORE for r in by_ref[p].values()),
                                           -max(sign * r["score"] for r in by_ref[p].values())))
    lines += ["=" * 90, title, "  (ranked by number of alignments passing, then best score)", "=" * 90]
    shown = 0
    for pos in ranked:
        block, n_pass, best = candidate_block(pos, sign)
        if (shown >= TOP and n_pass == 0) or sign * best <= 0:
            break
        lines += block + [""]
        shown += 1
    lines.append("Best column per alignment:")
    for m in METHODS:
        r = max(results[m][3], key=lambda r: sign * r["score"])
        lines.append(f"    {m:<14}{args.ref} {r['ref'] or '-':<6}score {r['score']:+.2f}  p_fw {r['p_fw']:.3f}")
    lines.append("")

txt = output_path("base_readers", fam, f"{suffix}.txt")
txt.write_text("\n".join(lines) + "\n")
tsv = [f"alignment\tcolumn\t{args.ref}_pos\tscore\tG_A\tG_B\tC_A\tC_B\tp_fw\tp_col\t" + "\t".join(names)]
for m in METHODS:
    for r in results[m][3]:
        tsv.append("\t".join([m, str(r["col"]), str(r["ref"] or ""), f"{r['score']:.3f}",
                              *(f"{r[k]:.2f}" for k in ("gA", "gB", "cA", "cB")), f"{r['p_fw']:.4f}",
                              f"{r['p_col']:.4f}", *(f"{res}{o or ''}" for res, o in zip(r["residues"], r["own"]))]))
txt.with_suffix(".tsv").write_text("\n".join(tsv) + "\n")

# score along the reference, one line per alignment
fig, ax = plt.subplots(figsize=(14, 3.5))
for m in METHODS:
    ax.plot(*zip(*sorted((r["ref"], r["score"]) for r in results[m][3] if r["ref"])), lw=0.7, label=m, alpha=0.8)
for yy in (MIN_SCORE, -MIN_SCORE):
    ax.axhline(yy, color="grey", ls="--", lw=0.7)
ax.axhline(0, color="black", lw=0.5)
ax.set_xlabel(f"{args.ref} position")
ax.set_ylabel("score")
ax.set_ylim(-2.05, 2.05)
ax.set_title(f"{fam}: +ve = G-readers ({args.g_readers}) in {A} & C-readers ({C_READERS}) in {B};"
             f" -ve = reverse", loc="left", fontsize=9)
ax.legend(fontsize=7, ncol=len(METHODS), loc="lower right", frameon=False)
fig.savefig(output_path("figures", fam, f"{suffix}_base_readers.png"), dpi=150, bbox_inches="tight")
plt.close(fig)
