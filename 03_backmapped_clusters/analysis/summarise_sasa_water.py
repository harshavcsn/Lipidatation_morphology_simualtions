#!/usr/bin/env python3
"""
Summarise one cluster run for SFig 55:
  (a) backbone SASA per residue position, averaged over all chains and analysed frames
  (b) distribution of the number of waters in contact with each residue's backbone
Error = 0.5 x |mean(first half of frames) - mean(second half)|.

Usage:
    python summarise_sasa_water.py --sasa-dir sasa_results --water water_contacts_system.npy \
        --chain-length 213 --out run1
Writes <out>_backbone_sasa.dat (residue, nm2, err) and <out>_water_distribution.dat (n_waters, p, err).
"""
import argparse
import glob
import os
import re

import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("--sasa-dir", required=True, help="folder with resarea_mainchain_<frame>.xvg (backbone_sasa.sh)")
ap.add_argument("--water", required=True, help="water_contacts_<label>.npy (water_contacts.py)")
ap.add_argument("--chain-length", type=int, default=213)
ap.add_argument("--max-waters", type=int, default=13, help="largest n_waters bin (bins 0..max; paper: 13)")
ap.add_argument("--out", default="run")
a = ap.parse_args()

# ---- (a) backbone SASA: column 4 of gmx sasa -or with -output mainchain ----
files = glob.glob(os.path.join(a.sasa_dir, "resarea_mainchain_*.xvg"))
files.sort(key=lambda f: int(re.search(r"_(\d+)\.xvg$", f).group(1)))
per_frame = []
for f in files:
    x = np.loadtxt(f, comments=("#", "@"))
    bb = x[:, 3].reshape(-1, a.chain_length)      # chains x residues
    per_frame.append(bb.mean(axis=0))             # average over chains
per_frame = np.array(per_frame)                   # frames x residues
half = len(per_frame) // 2
mean = per_frame.mean(axis=0)
err = 0.5 * np.abs(per_frame[:half].mean(axis=0) - per_frame[half:].mean(axis=0))
np.savetxt(f"{a.out}_backbone_sasa.dat", np.column_stack([np.arange(1, a.chain_length + 1), mean, err]),
           fmt=["%d", "%.6g", "%.6g"], header=f"residue  backbone_SASA_nm2  err   ({len(files)} frames)")

# ---- (b) water contacts per residue -> distribution of counts ----
w = np.load(a.water)                              # frames x residues
bins = np.arange(a.max_waters + 2) - 0.5


def dist(block):
    h = np.histogram(np.clip(block.ravel(), 0, a.max_waters), bins)[0].astype(float)
    return h / h.sum()


half = len(w) // 2
p = dist(w)
perr = 0.5 * np.abs(dist(w[:half]) - dist(w[half:]))
np.savetxt(f"{a.out}_water_distribution.dat", np.column_stack([np.arange(a.max_waters + 1), p, perr]),
           fmt=["%d", "%.6g", "%.6g"], header=f"n_waters  probability  err   ({len(w)} frames)")
print(f"wrote {a.out}_backbone_sasa.dat, {a.out}_water_distribution.dat")
