#!/usr/bin/env python3
"""
Radius of gyration and end-to-end distance of a myristoylated peptide, per frame.

  E2E = distance from the myristoyl tail end (C14) to the last backbone C atom
  Rg  = of the backbone N and CA atoms plus the myristoyl carbons C1-C14
        (selection 'name CA or name N or name C1 ... C14', as in the paper;
        the backbone carbonyl C is not included)

Usage:
    python rg_save.py equilibration.gro cent_production.xtc [output]
(a .gro topology is used because MDAnalysis cannot read .tpr files from very new GROMACS)
Output columns: time (ps), E2E (Angstrom), Rg (Angstrom)
"""
import sys

import MDAnalysis
import numpy as np

top, xtc = sys.argv[1], sys.argv[2]
out = sys.argv[3] if len(sys.argv) > 3 else "rg_e2e.dat"

u = MDAnalysis.Universe(top, xtc)
nterm = u.select_atoms("name C14")[0]
cterm = u.select_atoms("protein and name C")[-1]
bb = u.select_atoms("name CA or name N or name C1 C2 C3 C4 C5 C6 C7 C8 C9 C10 C11 C12 C13 C14")

with open(out, "w") as f:
    f.write("# Time (ps)   End-to-End Distance (A)   Radius of Gyration (A)\n")
    for ts in u.trajectory:
        d = np.linalg.norm(cterm.position - nterm.position)
        f.write(f"{ts.time:.3f}   {d:.3f}   {bb.radius_of_gyration():.3f}\n")
print("wrote", out)
