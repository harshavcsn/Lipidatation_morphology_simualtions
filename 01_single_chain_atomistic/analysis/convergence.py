#!/usr/bin/env python3
"""
Step 6: convergence check - relative RMSD between the first-half and second-half
histograms of Rg, E2E, G1 SASA and backbone phi/psi (SFig 32-39).

    rel_RMSD = RMSD(h1, h2) / || (h1 + h2) / 2 ||     (h1, h2 normalised histograms)

Bins: Rg 0-4 nm, E2E 0-11 nm, SASA 0-10 nm^2 (40 bins each); phi/psi -180..180 (59 bins).

Usage:
    python convergence.py GAAA GAAG ...            # sequence folders after run_analysis.sh
    python convergence.py --mid 550000 GAAA        # split time in ps (default 550000)
Writes:
    rg_e2e_sasa_relrmsd_convergence.csv
    phi_psi_relrmsd_convergence.csv   (phi/psi averaged over residue labels 2-11, see read_rama)
"""
import argparse
import os

import numpy as np
import pandas as pd


def rel_rmsd(h1, h2):
    h1, h2 = h1 / h1.sum(), h2 / h2.sum()
    return np.sqrt(np.mean((h1 - h2) ** 2)) / (np.linalg.norm((h1 + h2) / 2) + 1e-8)


def read_xvg(path):
    return np.array([l.split()[:3] for l in open(path) if not l.startswith(("#", "@"))], dtype=float)


def read_rama(path, resid):
    """phi, psi from gmx rama output for one residue label.

    The residue is matched as a text pattern on the gmx rama label ("-2" etc.);
    use --exact to match the residue number exactly.
    """
    phi, psi = [], []
    for line in open(path):
        if line.startswith(("#", "@")):
            continue
        p = line.split()
        if len(p) < 3:
            continue
        hit = (p[2].rsplit("-", 1)[-1] == str(resid)) if EXACT else (f"-{resid}" in p[2])
        if hit:
            phi.append(float(p[0]))
            psi.append(float(p[1]))
    return np.array(phi), np.array(psi)


def halves(t, v, mid):
    return v[t < mid], v[t >= mid]


ap = argparse.ArgumentParser()
ap.add_argument("dirs", nargs="+")
ap.add_argument("--mid", type=float, default=550000.0, help="split time in ps")
ap.add_argument("--exact", action="store_true", help="match residue numbers exactly ")
a = ap.parse_args()
EXACT = a.exact

rows, rows_pp = [], []
ang_bins = np.linspace(-180, 180, 60)
for d in a.dirs:
    name = os.path.basename(os.path.normpath(d))
    x = np.loadtxt(os.path.join(d, "rg_e2e.dat"))          # time, E2E (A), Rg (A)
    s = read_xvg(os.path.join(d, "sasa.xvg"))              # time, total, GLYM (nm2)
    row = {"sequence": name}
    for key, t, v, bins in [("Rg", x[:, 0], x[:, 2] / 10, np.linspace(0, 4, 41)),
                            ("E2E", x[:, 0], x[:, 1] / 10, np.linspace(0, 11, 41)),
                            ("SASA", s[:, 0], s[:, 2], np.linspace(0, 10, 41))]:
        v1, v2 = halves(t, v, a.mid)
        row[f"{key}_relRMSD"] = rel_rmsd(np.histogram(v1, bins)[0].astype(float),
                                         np.histogram(v2, bins)[0].astype(float))
    rows.append(row)

    def hist(x):
        return np.histogram(x, ang_bins)[0].astype(float)

    r_phi, r_psi = [], []
    for res in range(2, 12):
        (p1, q1) = read_rama(os.path.join(d, "rama_first.xvg"), res)
        (p2, q2) = read_rama(os.path.join(d, "rama_second.xvg"), res)
        r_phi.append(rel_rmsd(hist(p1), hist(p2)))
        r_psi.append(rel_rmsd(hist(q1), hist(q2)))
    rows_pp.append({"sequence": name, "phi_avg_relRMSD": np.mean(r_phi),
                    "phi_resid4_relRMSD": r_phi[2], "psi_avg_relRMSD": np.mean(r_psi)})

pd.DataFrame(rows).to_csv("rg_e2e_sasa_relrmsd_convergence.csv", index=False)
pd.DataFrame(rows_pp).to_csv("phi_psi_relrmsd_convergence.csv", index=False)
print(pd.DataFrame(rows).round(4).to_string(index=False))
print("wrote rg_e2e_sasa_relrmsd_convergence.csv, phi_psi_relrmsd_convergence.csv")
