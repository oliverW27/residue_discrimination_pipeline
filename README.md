# resiDisco

Finds transposase residues and motifs that separate two groups of IS elements
(e.g. elements that target GC-rich palindromes vs. those that don't). It then
checks whether those differences could just be shared ancestry.

## Setup

```bash
conda env create -f environment.yml
conda activate residisco
```

## Reproduce all results

```bash
./run_all.sh
```

This aligns each comparison (IS3, IS5, Tn3) once, then runs the three
analyses on the protein alignment, writing everything to `output/`.
IQ-TREE takes a couple of minutes per comparison.

## Inputs

```
input/
├── IS_tpases/<FAM>.fasta           transposase proteins
└── groupings/<NAME>_groupings.txt  which elements are in which preference group
```

**Groupings file:** one element per line, `NAME GROUP` (tab or spaces).

```
IS1397	Group_A
ISKpn1	Group_A
IS150	Group_B
```

Only elements listed here are analysed; everything else in the FASTA files is ignored.
Names have to match the FASTA IDs exactly, apart from a `_transposase` suffix
(`IS3_transposase` in the FASTA = `IS3` in the groupings file).

## Steps

```bash
G=input/groupings/IS3_groupings.txt

# Align the grouped elements' transposases (MAFFT)
python scripts/align.py --family IS3 --tpases input/IS_tpases/IS3.fasta --groupings $G

# The three analyses
OPTS="--family IS3 --groupings $G"    # groups are called Group_A / Group_B by default
python scripts/find_residues.py $OPTS    # discriminating positions and stretches
python scripts/find_motifs.py $OPTS      # discriminating motifs, ignoring the alignment
python scripts/check_ancestry.py $OPTS   # are the hits explained by ancestry?
```

All figures go to `output/figures/<FAM>/`, one file each:

| Figure | Shows |
|---|---|
| `<FAM>_alignment.png` | The grouped elements' alignment (Group A names in red), with hit positions highlighted |
| `<FAM>_tree.png` | Maximum-likelihood tree of the grouped elements (midpoint rooted, UFBoot support on branches), Group A in red |
| `<FAM>_ancestry_residues.png` | Discriminating positions: real grouping vs. all other groupings |
| `<FAM>_ancestry_motifs.png` | The same for motifs (skipped when no grouping has any motifs) |

`scripts/common.py` has any shared functions (file paths, reading groupings files, loading the two groups etc.).

**Rules (`find_residues.py` and `find_motifs.py`):**
- A hit must be in **all** of Group A and **none** of Group B.
- **Gaps (`find_residues.py`):** a gap never counts as having or lacking a residue. A position is only tested if at least half of Group B has a residue there.

## Ancestry check

Closely related elements share many residues just by descent, so a shared residue
isn't evidence of shared function per se. `check_ancestry.py` tests this in two ways:

1. **Where does Group A sit on the tree?** It builds a maximum-likelihood tree
   with IQ-TREE (best model picked by ModelFinder, 1000 ultrafast bootstraps,
   midpoint rooted) and counts the minimum number of changes in Group A
   membership on it.
   - **1 = Group A is a single branch:** ancestry and function can't be separated.
   - **2 or more = Group A is spread over separate branches:** residues shared
     across them must have arisen (or been lost) more than once, which suggests function.
2. **Is the real grouping unusual?** Every other way of choosing the same number
   of Group A elements is scored with the `find_residues` and `find_motifs`
   rules (default thresholds). This gives the number of hits expected for a
   grouping this closely related (a straight-line fit, shown dashed in the
   figure). It is also compared with groupings that are just as spread over the
   tree. Above 500 possible groupings, a random 500 are used.


**Caveats:**
- **Small groups:** with 6–9 elements there are few alternative groupings, so the test has little power.
- **Uncertain trees:** at low identity the deeper branches are shaky, so check the UFBoot values
  on the branches that split Group A up before reading much into "spread over separate branches".

