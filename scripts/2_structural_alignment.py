#!/usr/bin/env python3
"""Step 2: TM-align each AF3 model to Mos1 (5HOO chain A): whole protein, DNA-binding and catalytic domains."""
import os
import re
import statistics
import subprocess
import tempfile

from Bio.PDB import MMCIFParser, PDBIO, Select

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
IN = os.path.join(ROOT, "input")
OUT = os.path.join(ROOT, "output", "2_structural_alignment")
TMALIGN = os.path.join(ROOT, "scripts", "TMalign")
REGIONS = {"Whole protein": None, "DNA-binding domain (1–112)": (1, 112), "Catalytic domain (126–345)": (126, 345)}


class Chain(Select):
    def __init__(self, chain, rng=None):
        self.chain, self.rng = chain, rng

    def accept_chain(self, c):
        return c.id == self.chain

    def accept_residue(self, r):
        return r.id[0] == " " and (self.rng is None or self.rng[0] <= r.id[1] <= self.rng[1])


def to_pdb(cif, chain, path, rng=None):
    io = PDBIO()
    io.set_structure(MMCIFParser(QUIET=True).get_structure("s", cif))
    io.save(path, Chain(chain, rng))
    return sum(1 for l in open(path) if l.startswith("ATOM") and l[12:16] == " CA ")


def tmalign(a, b):
    out = subprocess.run([TMALIGN, a, b], capture_output=True, text=True, check=True).stdout
    return float(re.search(r"TM-score=\s*([0-9.]+)\s*\(if normalized by length of Chain_2", out).group(1)), out


def main():
    os.makedirs(os.path.join(OUT, "tmalign"), exist_ok=True)
    elements = [l.split("\t")[0] for l in open(os.path.join(IN, "elements.tsv"))][1:]
    rows = []
    with tempfile.TemporaryDirectory() as tmp:
        mos1 = {}
        for label, rng in REGIONS.items():
            path = os.path.join(tmp, f"mos1_{rng}.pdb")
            mos1[label] = (path, to_pdb(os.path.join(IN, "cif", "Mos1_STC.cif"), "A", path, rng))
        for e in elements:
            pdb = os.path.join(tmp, f"{e}.pdb")
            to_pdb(os.path.join(IN, "cif", f"{e}.cif"), "A", pdb)
            scores = {}
            for label in REGIONS:
                scores[label], out = tmalign(pdb, mos1[label][0])
                if label == "Whole protein":  # keep the alignment for step 3
                    open(os.path.join(OUT, "tmalign", f"{e}_vs_Mos1.txt"), "w").write(out)
                    lines = out.splitlines()
                    i = next(k for k, l in enumerate(lines) if l.startswith('(":"'))
                    open(os.path.join(OUT, "tmalign", f"{e}_vs_Mos1_aligned.fasta"), "w").write(
                        f">{e}\n{lines[i + 1]}\n>Mos1_STC_chainA\n{lines[i + 3]}\n")
            rows.append((e, scores))

    cols = list(REGIONS)
    table = ["| Element | " + " | ".join(cols) + " |", "|---|" + "---|" * len(cols)]
    table += [f"| {e} | " + " | ".join(f"{s[c]:.3f}" for c in cols) + " |" for e, s in rows]
    for stat, f in (("Mean", statistics.mean), ("SD", statistics.stdev)):
        table.append(f"| **{stat}** | " + " | ".join(f"{f([s[c] for _, s in rows]):.3f}" for c in cols) + " |")
    sizes = ", ".join(f"{c.split(' (')[0]} {mos1[c][1]}" for c in cols)
    text = ("# TM-scores of AlphaFold3 models against Mos1 (5HOO chain A)\n\n"
            "Each full model was TM-aligned to Mos1 chain A and to Mos1 fragments of the DNA-binding (1–112) "
            "and catalytic (126–345) domains. TM-scores are normalised by the Mos1 structure aligned to "
            f"(modelled residues: {sizes}; 5HOO lacks 1–2 and 235–242). SD = sample SD (n − 1).\n\n"
            + "\n".join(table) + "\n")
    open(os.path.join(OUT, "tmscores.md"), "w").write(text)
    print("\n".join(table))


if __name__ == "__main__":
    main()
