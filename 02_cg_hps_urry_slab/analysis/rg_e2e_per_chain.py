#!/usr/bin/env python3
"""
Per-frame, per-chain radius of gyration and end-to-end distance in the CG slab (SFig 53).

Lipid beads (resname LIP) are left out, so Rg/E2E are for the protein part only.
Rg is mass-weighted with the HPS bead masses; E2E is first-to-last protein bead.

Usage (inside a simulation folder):
    python rg_e2e_per_chain.py --mix k40_mv40
    python rg_e2e_per_chain.py --mix k40_mv40 --nA 10 --nB 10 --structure start_minimized.pdb
Writes Rg_chainA_per_frame.txt, Rg_chainB_per_frame.txt, E2E_chainA_per_frame.txt,
E2E_chainB_per_frame.txt (rows = frames, columns = chains, Angstrom).
"""
import argparse
import os
import sys

import MDAnalysis as mda
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from run_slab import SEQS  # noqa: E402

MASS = {'ALA': 71.08, 'ARG': 156.20, 'ASN': 114.10, 'ASP': 115.10, 'CYS': 103.10,
        'GLN': 128.10, 'GLU': 129.10, 'GLY': 57.05, 'HIS': 137.10, 'ILE': 113.20,
        'LEU': 113.20, 'LYS': 128.20, 'MET': 131.20, 'PHE': 147.20, 'PRO': 97.12,
        'SER': 87.08, 'THR': 101.10, 'TRP': 186.20, 'TYR': 163.20, 'VAL': 99.07, 'LIP': 52,
        'LLL': 128.20, 'YYY': 163.20, 'AAA': 71.08, 'SSS': 87.08, 'GGG': 57.05}  # as in the patched HPS parser

ap = argparse.ArgumentParser()
ap.add_argument("--mix", required=True)
ap.add_argument("--nA", type=int, default=200)
ap.add_argument("--nB", type=int, default=200)
ap.add_argument("--structure", default="start.pdb")
ap.add_argument("--trajectory", default="output_two_species.xtc")
a = ap.parse_args()

name_a, name_b = a.mix.lower().split("_")
len_a, len_b = len(SEQS[name_a]), len(SEQS[name_b])
u = mda.Universe(a.structure, a.trajectory)

chains = {"A": [], "B": []}
cursor = 0
for key, n, length in (("A", a.nA, len_a), ("B", a.nB, len_b)):
    for _ in range(n):
        chains[key].append(u.atoms[cursor:cursor + length].select_atoms("not resname LIP"))
        cursor += length
masses = {k: np.array([MASS[r] for r in v[0].resnames]) for k, v in chains.items()}


def rg(pos, m):
    com = (pos * m[:, None]).sum(0) / m.sum()
    return np.sqrt((m * ((pos - com) ** 2).sum(1)).sum() / m.sum())


out = {f"{p}_chain{k}": [] for p in ("Rg", "E2E") for k in "AB"}
for ts in u.trajectory:
    for k in "AB":
        out[f"Rg_chain{k}"].append([rg(c.positions, masses[k]) for c in chains[k]])
        out[f"E2E_chain{k}"].append([np.linalg.norm(c.positions[-1] - c.positions[0]) for c in chains[k]])

for name, rows in out.items():
    np.savetxt(f"{name}_per_frame.txt", np.array(rows), fmt="%.6f",
               header=f"{name} (Angstrom, LIP excluded). Rows = frames, columns = chains")
    print("wrote", f"{name}_per_frame.txt")
