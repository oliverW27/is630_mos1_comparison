# IS630 workflow

This pipeline includes scripts and input data used to investigate whether the bacterial IS630 family shares the "bend-flip-trap" (Morris et al., 2016) transposition mechanism of Mos1.
```
input/      elements.tsv (element, TA/CTAG), IS630.fasta (ISFinder), Mos1.fasta,
            cif/ (AF3 model_0 per element + Mos1_STC.cif = PDB 5HOO,
                  AF3_terms_of_use.md)
scripts/    1_sequence_alignment.py, 2_structural_alignment.py, 3_ta_vs_ctag_residues.py
output/     one folder per step
```

Run in order (from any directory):

```bash
python3 scripts/1_sequence_alignment.py
python3 scripts/2_structural_alignment.py
python3 scripts/3_ta_vs_ctag_residues.py            # or: ... 183 190  (any Mos1 range, printed only)
```

## Scripts

- `1_sequence_alignment.py`: MAFFT alignment, IQ-TREE tree and pairwise identity → `output/1_sequence_alignment/`
- `2_structural_alignment.py`: TM-aligns each AF3 model to Mos1 (whole protein and per domain) → `output/2_structural_alignment/`
- `3_ta_vs_ctag_residues.py`: residues aligned to key Mos1 positions → `output/3_ta_vs_ctag/`

## Dependencies (not in this folder)

Python 3.12.2, Biopython 1.87, Matplotlib 3.11.2, MAFFT v7.505 (`mafft` on
`$PATH`), IQ-TREE 3.1.4 (`$IQTREE_BIN`, default
`~/anaconda3/envs/iqtree/bin/iqtree3`), TM-align (Version 20220412).

### TM-align

Step 2 expects the binary at `scripts/TMalign`. Download `TMalign.cpp` from
https://zhanggroup.org/TM-align/ and compile it there:

```bash
g++ -static -O3 -ffast-math -lm -o scripts/TMalign TMalign.cpp
```

Please cite:

> Zhang Y, Skolnick J (2005) TM-align: a protein structure alignment
> algorithm based on the TM-score. *Nucleic Acids Res* 33:2302–2309.
> https://doi.org/10.1093/nar/gki524

## AlphaFold 3 models

The element structures in `input/cif/` were predicted with AlphaFold 3 on
the AlphaFold Server and are used under the AlphaFold Server Output Terms
of Use (`input/cif/AF3_terms_of_use.md`). Please cite:

> Abramson J, Adler J, Dunger J, et al. (2024) Accurate structure
> prediction of biomolecular interactions with AlphaFold 3. *Nature*
> 630:493–500. https://doi.org/10.1038/s41586-024-07487-w