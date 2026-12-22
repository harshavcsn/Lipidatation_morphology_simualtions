#!/usr/bin/env python3
"""
Step 1: write one species of a CG slab frame to a PDB, with one segment ID per chain
(B001, B002, ...). In the paper this was done in VMD (selection of the 200 mV40
chains of a k40_mv40 slab frame -> slab_mv40_only.pdb); this script does the same.

Usage:
    python extract_species.py start_minimized.pdb output_two_species.xtc \
        --species B --chain-length 217 --frame -1 --out slab_mv40_only.pdb
"""
import argparse

import MDAnalysis as mda

ap = argparse.ArgumentParser()
ap.add_argument("structure")
ap.add_argument("trajectory", nargs="?")
ap.add_argument("--species", default="B", help="chain ID of the species in the slab files (A or B)")
ap.add_argument("--chain-length", type=int, default=217, help="beads per chain (mV40 = 217)")
ap.add_argument("--frame", type=int, default=-1)
ap.add_argument("--out", default="slab_mv40_only.pdb")
a = ap.parse_args()

u = mda.Universe(a.structure, a.trajectory) if a.trajectory else mda.Universe(a.structure)
u.trajectory[a.frame]
sel = u.select_atoms(f"chainID {a.species}") if hasattr(u.atoms, "chainIDs") else u.select_atoms(f"segid {a.species}*")
n = len(sel) // a.chain_length
assert n * a.chain_length == len(sel), f"{len(sel)} atoms is not a multiple of {a.chain_length}"

new = mda.Merge(*[sel[i * a.chain_length:(i + 1) * a.chain_length] for i in range(n)])
new.dimensions = u.dimensions
for i, seg in enumerate(new.segments):
    seg.segid = f"{a.species}{i + 1:03d}"
new.atoms.write(a.out)
print(f"wrote {a.out}: {n} chains of {a.chain_length} beads, frame {a.frame}")
