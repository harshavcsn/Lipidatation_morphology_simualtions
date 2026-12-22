#!/usr/bin/env python3
"""
renumber_pdb_residues.py

Prepare a CA-only cluster PDB (written by cluster_slab.py / MDAnalysis) for
backmapping with cg2all / CondenSimAdapter.

Problem with the raw cluster PDB:
  * every chain has the same chain ID ('B'),
  * residue numbers are the global numbers from the CG slab, and anything
    above 9999 does not fit the PDB column, so it gets written as '1'
    for every residue.
The only reliable chain label left is the segment ID (columns 73-76).

What this script does:
  1. Treats each segment ID as one chain, in the order first seen.
  2. Gives each chain a one-letter chain ID (A..Z, wrapping back to A after Z
     so the PDB columns stay valid; chains stay separate by segment ID).
  3. Renumbers residues start, start+1, ... within each chain. This is a
     CA-only model, so one ATOM line is one residue.
  4. Fixes the placeholder residue names the CG model writes for the
     lipid-adjacent N-terminal beads (LLL/YYY/AAA/SSS -> LEU/TYR/ALA/SER).
  Coordinates, atom names and segment IDs are unchanged.

Usage:
    python3 renumber_pdb_residues.py input.pdb output.pdb [start]

Example (paper workflow):
    python3 renumber_pdb_residues.py clusters/cluster_007.pdb aa_input_final.pdb 1
"""

import argparse
import string


# placeholder names of the modified N-terminal beads in the HPS-Urry model
RESNAME_FIX = {"LLL": "LEU", "YYY": "TYR", "AAA": "ALA", "SSS": "SER"}


def segid(line):
    return line[72:76].strip()


def renumber(infile, outfile, start=1):
    with open(infile) as f:
        lines = f.readlines()

    chain_of = {}       # segid -> chain letter
    resid = {}          # segid -> last residue number written
    out = []
    for line in lines:
        if not line.startswith(("ATOM", "HETATM")):
            out.append(line)
            continue
        line = line.rstrip("\n").ljust(80) + "\n"
        seg = segid(line)
        if seg not in chain_of:
            chain_of[seg] = string.ascii_uppercase[len(chain_of) % 26]
        resid[seg] = resid.get(seg, start - 1) + 1
        name = line[17:20].strip()
        if name in RESNAME_FIX:
            line = line[:17] + RESNAME_FIX[name] + line[20:]
        out.append(line[:21] + chain_of[seg] + f"{resid[seg]:4d}" + line[26:])

    with open(outfile, "w") as f:
        f.writelines(out)

    print(f"Wrote {outfile}: {len(chain_of)} chains")
    for seg, ch in chain_of.items():
        print(f"  segment {seg} -> chain {ch}, residues {start}-{resid[seg]}")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("input_pdb")
    ap.add_argument("output_pdb")
    ap.add_argument("start", nargs="?", type=int, default=1,
                    help="first residue number of every chain (default 1)")
    a = ap.parse_args()
    renumber(a.input_pdb, a.output_pdb, a.start)


if __name__ == "__main__":
    main()
