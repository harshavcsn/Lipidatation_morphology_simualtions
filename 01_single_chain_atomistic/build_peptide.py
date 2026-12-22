#!/usr/bin/env python3
"""
Step 1: build an extended peptide for each sequence with PeptideBuilder.

Input : a text file with "<name> <sequence> ..." per line (see sequences.txt;
        lines starting with # are skipped)
Output: <name>/<name>.pdb  (residue 1 is a plain GLY here; it becomes the
        myristoylated GLYM in make_crd.py / CHARMM)

Usage:
    python build_peptide.py sequences.txt            # all sequences
    python build_peptide.py sequences.txt GAAA GLSL  # only these
"""
import os
import sys

import Bio.PDB
import PeptideBuilder
from PeptideBuilder import Geometry


def build(name, seq, outdir="."):
    structure = PeptideBuilder.initialize_res(Geometry.geometry(seq[0]))
    for aa in seq[1:]:
        PeptideBuilder.add_residue(structure, Geometry.geometry(aa))
    os.makedirs(os.path.join(outdir, name), exist_ok=True)
    out = Bio.PDB.PDBIO()
    out.set_structure(structure)
    path = os.path.join(outdir, name, name + ".pdb")
    out.save(path)
    print("wrote", path)


if __name__ == "__main__":
    seqs = dict(line.split()[:2] for line in open(sys.argv[1])
                if line.strip() and not line.startswith("#"))
    wanted = sys.argv[2:] or list(seqs)
    for name in wanted:
        build(name, seqs[name])
