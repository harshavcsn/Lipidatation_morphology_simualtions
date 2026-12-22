#!/usr/bin/env python3
"""
Build a starting slab: nA chains of species A, then nB chains of species B, each a
compact self-avoiding random coil (0.38 nm bonds), placed on a grid in the middle of
the long z axis of the box (dense "slab" region).

Usage:
    python make_start.py --mix k40_mv40                                  # paper box, 200 + 200
    python make_start.py --mix k40_mv40 --nA 10 --nB 10 --box 15 15 60   # small test
Writes start.pdb in the same layout as the paper start files: chain A = all A
molecules, TER, chain B = all B molecules; one CA bead per residue; Angstrom; CRYST1.
"""
import argparse

import numpy as np
from openabc.lib.protein_lib import _amino_acid_1_letter_to_3_letters_dict as ONE2THREE

from run_slab import SEQS

BOND, MIN_D = 0.38, 0.45  # nm


def random_coil(n, rng):
    """Self-avoiding random walk with fixed bond length (simple rejection)."""
    pos = [np.zeros(3)]
    while len(pos) < n:
        for _ in range(200):
            step = rng.normal(size=3)
            new = pos[-1] + BOND * step / np.linalg.norm(step)
            if len(pos) < 3 or np.min(np.linalg.norm(np.array(pos[:-2]) - new, axis=1)) > MIN_D:
                pos.append(new)
                break
        else:  # stuck: restart the chain
            pos = [np.zeros(3)]
    pos = np.array(pos)
    return pos - pos.mean(axis=0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mix", required=True)
    ap.add_argument("--nA", type=int, default=200)
    ap.add_argument("--nB", type=int, default=200)
    ap.add_argument("--box", type=float, nargs=3, default=[30.0, 30.0, 120.0], help="nm")
    ap.add_argument("--spacing", type=float, default=7.0, help="grid spacing between chain centres (nm)")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--out", default="start.pdb")
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)

    name_a, name_b = a.mix.lower().split("_")
    species = [("A", SEQS[name_a])] * a.nA + [("B", SEQS[name_b])] * a.nB
    lx, ly, lz = a.box
    nx, ny = max(1, int(lx // a.spacing)), max(1, int(ly // a.spacing))
    nz = int(np.ceil(len(species) / (nx * ny)))
    z0 = lz / 2 - (nz - 1) * a.spacing / 2
    centres = [np.array([(i + 0.5) * lx / nx, (j + 0.5) * ly / ny, z0 + k * a.spacing])
               for k in range(nz) for j in range(ny) for i in range(nx)]
    rng.shuffle(centres)  # mix A and B chains in the slab

    placed, lines = np.zeros((0, 3)), []
    for c, (chain, seq) in zip(centres, species):
        for _ in range(100):
            xyz = random_coil(len(seq), rng) + c
            wrapped = xyz % [lx, ly, lz]
            if len(placed) == 0:
                break
            d = placed[None, :, :] - wrapped[:, None, :]
            d -= np.round(d / [lx, ly, lz]) * [lx, ly, lz]
            if np.min(np.linalg.norm(d, axis=2)) > MIN_D:
                break
        placed = np.vstack([placed, wrapped])
        lines.append((chain, seq, xyz))

    with open(a.out, "w") as f:
        f.write(f"CRYST1{10 * lx:9.3f}{10 * ly:9.3f}{10 * lz:9.3f}  90.00  90.00  90.00 P 1           1\n")
        serial, resid = 0, {"A": 0, "B": 0}
        for idx, (chain, seq, xyz) in enumerate(lines):
            if idx == a.nA:
                f.write("TER\n")
            for aa, (x, y, z) in zip(seq, 10 * xyz):
                serial += 1
                resid[chain] += 1
                f.write(f"ATOM  {serial % 100000:5d}  CA  {ONE2THREE[aa]} {chain}{(resid[chain] - 1) % 9999 + 1:4d}    "
                        f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00           C  \n")
        f.write("END\n")
    print(f"wrote {a.out}: {a.nA} x {name_a} + {a.nB} x {name_b}")


if __name__ == "__main__":
    main()
