#!/usr/bin/env bash
# Everything for one comparison: align -> discriminating residues -> motifs -> ancestry check.
# Groupings come from input/groupings/<comparison>_groupings.txt, results land in output/.
set -euo pipefail
cd "$(dirname "$0")"

run() {  # run <comparison> <protein fasta in input/IS_tpases/> [--ref <element to number positions by>]
    local g=input/groupings/$1_groupings.txt
    echo "=== $1 ==="
    python scripts/align.py --family "$1" --groupings "$g" --tpases "input/IS_tpases/$2.fasta"
    python scripts/find_residues.py --family "$1" --groupings "$g" "${@:3}"
    python scripts/find_motifs.py --family "$1" --groupings "$g"
    python scripts/check_ancestry.py --family "$1" --groupings "$g"
    echo
}

run IS3 IS3 --ref ISEnfa3
run IS5 IS5
run Tn3 Tn3
