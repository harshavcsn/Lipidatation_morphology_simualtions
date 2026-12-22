"""
Per-residue backbone-water contacts.

For every analysed frame, counts the water molecules whose oxygen lies within
CUTOFF of any backbone atom (N, CA, C, O) of each residue. A water touching
several backbone atoms of the same residue is counted once for that residue.

Output per system: water_contacts_<label>.npy with shape (n_frames, n_residues)
-- the same layout as the SASA arrays in the notebook, so the same
chain-splitting / averaging code works on it.

Requires: pip install MDAnalysis

Usage:
    python water_contacts.py prod.tpr prod.xtc --label "With Lipid Rep1" --stride 10
"""
import re
import numpy as np
import MDAnalysis as mda
from MDAnalysis.lib.distances import capped_distance

import argparse

ap = argparse.ArgumentParser()
ap.add_argument("tpr")
ap.add_argument("xtc")
ap.add_argument("--label", default="system")
ap.add_argument("--stride", type=int, default=10,
                help="use every n-th saved frame (paper: 10 for the 5 ps lipid-cluster runs and "
                     "1 for the 50 ps no-lipid run, i.e. one frame every 50 ps)")
args = ap.parse_args()
SYSTEMS = {args.label: (args.tpr, args.xtc)}
CUTOFF      = 3.5                          # Angstrom (= 0.35 nm, first hydration shell)
STRIDE      = args.stride
BACKBONE    = "protein and name N CA C O"  # same atoms as GROMACS MainChain
WATER       = "resname SOL and name OW"    # adjust: e.g. "resname TIP3 and name OH2"

for label, (tpr, xtc) in SYSTEMS.items():
    u   = mda.Universe(tpr, xtc)
    bb  = u.select_atoms(BACKBONE)
    wat = u.select_atoms(WATER)
    if wat.n_atoms == 0:
        raise ValueError(f"{label}: no water found with '{WATER}' "
                         "(check the resname/atom name, or whether water was saved in the xtc)")

    # map every backbone atom to a residue index 0..n_res-1
    _, res_of_atom = np.unique(bb.resindices, return_inverse=True)
    n_res = bb.n_residues
    print(f"{label}: {n_res} residues, {wat.n_atoms} waters, "
          f"{len(u.trajectory[::STRIDE])} frames")

    counts, times = [], []
    for ts in u.trajectory[::STRIDE]:
        pairs = capped_distance(bb.positions, wat.positions, CUTOFF,
                                box=ts.dimensions, return_distances=False)
        # unique (residue, water) pairs -> each water counted once per residue
        rw = np.unique(np.column_stack([res_of_atom[pairs[:, 0]], pairs[:, 1]]), axis=0)
        counts.append(np.bincount(rw[:, 0], minlength=n_res))
        times.append(ts.time)

    safe = re.sub(r"[^A-Za-z0-9]+", "_", label).strip("_")
    np.save(f"water_contacts_{safe}.npy", np.array(counts))
    np.save(f"water_contacts_{safe}_time_ps.npy", np.array(times))
    print(f"  saved water_contacts_{safe}.npy  shape={np.array(counts).shape}")