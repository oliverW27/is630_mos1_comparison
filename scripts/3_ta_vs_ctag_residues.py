#!/usr/bin/env python3
"""Step 3: residue each element has at key Mos1 positions, from the step 2 structural alignments.

    python3 3_ta_vs_ctag_residues.py            # default positions -> output/3_ta_vs_ctag/ta_vs_ctag_residues.md
    python3 3_ta_vs_ctag_residues.py 180 192    # any Mos1 range, printed only
"""
import os
import sys

from Bio.PDB import MMCIFParser
from Bio.PDB.Polypeptide import is_aa
from Bio.SeqUtils import seq1

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
IN = os.path.join(ROOT, "input")
ALN = os.path.join(ROOT, "output", "2_structural_alignment", "tmalign")
OUT = os.path.join(ROOT, "output", "3_ta_vs_ctag")
POSITIONS = [156, 159, 186, 187, 190, 213, 214, 249, 284]  # DDD triad 156/249/284 + Morris et al. 2016 residues


def residues(cif, chain="A"):
    """[(PDB resnum, aa)] - real numbering (5HOO chain A starts at 3 and lacks 235-242)."""
    c = MMCIFParser(QUIET=True).get_structure("s", cif)[0][chain]
    return [(r.id[1], seq1(r.get_resname())) for r in c if r.id[0] == " " and is_aa(r, standard=True)]


def number(aligned, res):
    """Alignment column -> (resnum, aa); checks alignment and structure agree."""
    out, k = {}, 0
    for col, ch in enumerate(aligned):
        if ch != "-":
            assert res[k][1] == ch, f"alignment/structure mismatch at {res[k]}"
            out[col] = res[k]
            k += 1
    assert k == len(res)
    return out


def main():
    positions = list(range(int(sys.argv[1]), int(sys.argv[2]) + 1)) if len(sys.argv) == 3 else POSITIONS
    mos1 = residues(os.path.join(IN, "cif", "Mos1_STC.cif"))
    mos1_aa = dict(mos1)
    rows = []
    for line in list(open(os.path.join(IN, "elements.tsv")))[1:]:
        e, pref = line.split()
        a, b = open(os.path.join(ALN, f"{e}_vs_Mos1_aligned.fasta")).read().split("\n")[1:4:2]
        elem_at = number(a, residues(os.path.join(IN, "cif", f"{e}.cif")))
        col = {n: c for c, (n, _) in number(b, mos1).items()}
        cells = [f"{elem_at[col[p]][1]}{elem_at[col[p]][0]}" if p in col and col[p] in elem_at else "-"
                 for p in positions]
        rows.append((pref != "TA", e, pref, cells))

    head = [f"{mos1_aa.get(p, '?')}{p}" for p in positions]
    table = ["| Element | Preference | " + " | ".join(head) + " |", "|---|---|" + "---|" * len(positions),
             "| **Mos1** | TA | " + " | ".join(head) + " |"]
    table += [f"| {e} | {p} | " + " | ".join(c) + " |" for _, e, p, c in sorted(rows)]
    print("\n".join(table))
    if positions == POSITIONS:
        os.makedirs(OUT, exist_ok=True)
        open(os.path.join(OUT, "ta_vs_ctag_residues.md"), "w").write(
            "# Residues aligned to key Mos1 positions (structural alignment)\n\n"
            "From each element's TM-align alignment to Mos1 (5HOO chain A, step 2). Headers are Mos1 residues "
            "(PDB numbering); cells are the element residue aligned there, numbered in the element's own "
            "sequence. `-` = nothing aligned. D156/D249/D284 = Mos1 DDD catalytic triad; W159, R186, F187, "
            "K190, T213, V214 = target-recognition residues (Morris et al. 2016).\n\n" + "\n".join(table) + "\n")


if __name__ == "__main__":
    main()
