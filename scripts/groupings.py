"""
Shared helper: load a NAME<TAB>GROUP groupings file.

Format (see input/groupings/<family>_groupings.txt for an example):
    # comment lines start with '#'
    ELEMENT_NAME<TAB>GROUP_LABEL

Any number of distinct GROUP_LABELs is supported. Element names are matched
case-insensitively, after stripping common suffixes ("_transposase", "_tpase")
and any "fold_..._monomer_model_N" AF3 filename wrapping, so the same file
works whether you're matching against FASTA headers or structure filenames.
"""

import re


def _normalise(name):
    """Reduce an element id/header/filename to a bare lowercase element name."""
    n = name.strip()
    # Strip AF3-style filenames: fold_<elem>_tpase_monomer_model_N(.cif/.pdb)
    m = re.match(r"fold_(.+?)_tpase_monomer(?:_model_\d+)?", n, re.IGNORECASE)
    if m:
        n = m.group(1)
    n = re.sub(r"_transposase.*$", "", n, flags=re.IGNORECASE)
    n = re.sub(r"_tpase.*$", "", n, flags=re.IGNORECASE)
    n = n.lstrip(">").strip()
    return n.lower()


def load_groupings(path):
    """Return {normalised_name: group_label} from a NAME<TAB>GROUP file."""
    groups = {}
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 2:
                parts = line.split()
            if len(parts) < 2:
                continue
            name, group = parts[0], parts[1]
            groups[_normalise(name)] = group.strip()
    return groups


def lookup_group(groups, element_id):
    """Look up a group label for an arbitrary element id/header/filename."""
    return groups.get(_normalise(element_id), None)
