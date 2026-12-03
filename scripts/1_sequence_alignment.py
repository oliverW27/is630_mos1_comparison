#!/usr/bin/env python3
"""Step 1: MAFFT alignment -> pairwise identity matrix + IQ-TREE ML tree (rooted on Mos1)."""
import os
import subprocess
import tempfile

import matplotlib
matplotlib.use("Agg")
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
from Bio import Phylo, SeqIO

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
IN = os.path.join(ROOT, "input")
OUT = os.path.join(ROOT, "output", "1_sequence_alignment")
ALIGNED = os.path.join(OUT, "IS630_aligned.fasta")
IQTREE = os.environ.get("IQTREE_BIN", os.path.expanduser("~/anaconda3/envs/iqtree/bin/iqtree3"))
IQ_PREFIX = os.path.join(OUT, "iqtree", "IS630_ml")
COLORS = {"TA": "#0072B2", "CTAG": "#D55E00"}  # Okabe-Ito
MOS1 = "Mos1"


def name(rec):
    return rec.id.split("_transposase")[0]


def load_elements():
    rows = [l.rstrip("\n").split("\t") for l in open(os.path.join(IN, "elements.tsv"))][1:]
    return dict(rows) | {MOS1: "TA"}


def align(prefs):
    recs = [r for r in SeqIO.parse(os.path.join(IN, "IS630.fasta"), "fasta-pearson") if name(r) in prefs]
    recs += list(SeqIO.parse(os.path.join(IN, "Mos1.fasta"), "fasta-pearson"))
    assert {name(r) for r in recs} == set(prefs), "element missing from input FASTA"
    with tempfile.NamedTemporaryFile("w", suffix=".fasta") as tmp:
        SeqIO.write(recs, tmp.name, "fasta")
        with open(ALIGNED, "w") as out:
            subprocess.run(["mafft", "--auto", tmp.name], stdout=out, stderr=subprocess.DEVNULL, check=True)


def run_iqtree():
    os.makedirs(os.path.dirname(IQ_PREFIX), exist_ok=True)
    subprocess.run([IQTREE, "-s", ALIGNED, "-st", "AA", "-m", "MFP", "-B", "1000", "-seed", "12345",
                    "-T", "1", "--prefix", IQ_PREFIX, "-redo", "-quiet"], check=True)


def identity(a, b):
    """Identical residues / columns where neither sequence has a gap."""
    cols = [(x, y) for x, y in zip(a, b) if x != "-" and y != "-"]
    return 100 * sum(x == y for x, y in cols) / len(cols)


def support_labels(fig, ax, tree):
    """UFBoot just left of each node, above its branch; right of the node if the branch is too short."""
    depths = tree.depths()
    ys = {t: i + 1 for i, t in enumerate(tree.get_terminals())}

    def y(c):
        if c not in ys:
            ys[c] = (y(c.clades[0]) + y(c.clades[-1])) / 2
        return ys[c]

    parent = {ch: c for c in tree.find_clades() for ch in c.clades}
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    for c in tree.get_nonterminals():
        if c is tree.root or c.confidence is None:
            continue
        t = ax.annotate(f"{c.confidence:.0f}", (depths[c], y(c)), xytext=(-4, 2), textcoords="offset points",
                        ha="right", va="bottom", fontsize=8, color="#333333")
        if t.get_window_extent(renderer).x0 < ax.transData.transform((depths[parent[c]], 0))[0] + 4:
            t.set_position((4, 0))
            t.set_ha("left")
            t.set_va("center")


def plot_tree(prefs):
    tree = Phylo.read(IQ_PREFIX + ".treefile", "newick")
    for leaf in tree.get_terminals():
        leaf.name = leaf.name.split("_transposase")[0]

    # UFBoot belongs to a split; rerooting moves Newick node labels, so store per split and reattach.
    leaves = frozenset(l.name for l in tree.get_terminals())

    def split(c):
        side = frozenset(l.name for l in c.get_terminals())
        return leaves - side if MOS1 in side else side

    support = {split(c): c.confidence for c in tree.get_nonterminals() if c is not tree.root}
    mos1 = next(l for l in tree.get_terminals() if l.name == MOS1)
    tree.root_with_outgroup(mos1, outgroup_branch_length=mos1.branch_length / 2)
    tree.ladderize(reverse=True)
    for c in tree.get_nonterminals():
        c.confidence = None if c is tree.root else support.get(split(c))

    fig, ax = plt.subplots(figsize=(9, max(5, len(leaves) * 0.45)))
    Phylo.draw(tree, axes=ax, do_show=False, branch_labels=lambda c: None,
               label_func=lambda c: c.name if c.is_terminal() else None,
               label_colors=lambda n: COLORS[prefs[n.strip()]])
    for txt in ax.texts:
        txt.set_fontweight("bold")
        txt.set_fontsize(10)
        if txt.get_text().strip() == MOS1:
            txt.set_bbox(dict(boxstyle="round,pad=0.25", facecolor="#F0E442", edgecolor="black", linewidth=1))
    ax.legend(handles=[mpatches.Patch(facecolor=COLORS["TA"], label="TA"),
                       mpatches.Patch(facecolor=COLORS["CTAG"], label="CTAG"),
                       mpatches.Patch(facecolor="#F0E442", edgecolor="black", label="Mos1 (outgroup, root)")],
              loc="upper left", fontsize=8, title="Target preference")
    ax.set_xlabel("Substitutions per site")
    ax.set_ylabel("")
    ax.set_yticks([])
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    plt.tight_layout()
    support_labels(fig, ax, tree)
    plt.savefig(os.path.join(OUT, "IS630_tree.png"), dpi=150)
    return [l.name for l in tree.get_terminals()]


def write_identity(prefs, order):
    seqs = {name(r): str(r.seq) for r in SeqIO.parse(ALIGNED, "fasta")}
    ncol = len(next(iter(seqs.values())))
    it = lambda n: f"IS*{n[2:]}*" if n.startswith("IS") else n
    lines = ["# Pairwise sequence identity (%) — IS*630*-family transposases + Mos1", "",
             f"MAFFT `--auto` alignment (`IS630_aligned.fasta`, {len(order)} sequences, {ncol} columns), "
             "the same alignment the tree was built from. Identity = identical residues / columns in which "
             "neither sequence has a gap. Order follows the tree.", "",
             "| | " + " | ".join(it(n) for n in order) + " |", "|---" * (len(order) + 1) + "|"]
    for a in order:
        tag = "TA, outgroup" if a == MOS1 else prefs[a]
        lines.append(f"| **{it(a)}** ({tag}) | " + " | ".join(
            "—" if a == b else f"{identity(seqs[a], seqs[b]):.1f}" for b in order) + " |")
    open(os.path.join(OUT, "pairwise_identity.md"), "w").write("\n".join(lines) + "\n")


def main():
    os.makedirs(OUT, exist_ok=True)
    prefs = load_elements()
    align(prefs)
    run_iqtree()
    write_identity(prefs, plot_tree(prefs))
    print(next(l.strip() for l in open(IQ_PREFIX + ".iqtree") if l.startswith("Best-fit model")))
    print(f"Outputs in {OUT}")


if __name__ == "__main__":
    main()
