#!/bin/bash
# Step 5: analysis of one single-chain run (the files used for SFig 32-39).
#
# Usage:
#   bash run_analysis.sh <seq_dir>
#   GMX=gmx_mpi bash run_analysis.sh GAAA
#   START=0 MID=50 END=100 bash run_analysis.sh GAAA   # times in ps (short test run)
#
# Paper settings (defaults): START=100000 ps, MID=550000 ps, END=1000000 ps
#
# Writes in <seq_dir>:
#   cent_production.xtc        protein centred, whole molecules, from START
#   sasa.xvg                   SASA of the myristoylated G1 (GLYM) residue (SFig 34)
#   rg_e2e.dat                 time, end-to-end distance, Rg (Angstrom) (SFig 32-33)
#   rama_first.xvg / rama_second.xvg   backbone phi/psi, START-MID and MID-END (SFig 36-38)
#   phi_psi.xvg                G1 phi/psi (phi uses the myristoyl C1 as the preceding C) (SFig 35)

set -euo pipefail
SEQ_DIR=${1:?usage: bash run_analysis.sh <seq_dir>}
HERE=$(cd "$(dirname "$0")" && pwd)
GMX=${GMX:-gmx}
START=${START:-100000}
MID=${MID:-550000}
END=${END:-1000000}
PY=${PY:-python}

cd "$SEQ_DIR"

# centre the protein, make it whole
echo "Protein System" | $GMX trjconv -f production.xtc -s production.tpr -o cent_production.xtc \
    -b "$START" -e "$END" -center -pbc mol > trjconv.out 2>&1

# SASA of the GLYM residue, computed with the whole peptide as the surface.
# GROMACS puts GLYM in its own group (not in "Protein"), so the surface is Protein | GLYM.
printf '"Protein" | "GLYM"\nq\n' | $GMX make_ndx -f production.tpr -o index_sasa.ndx > make_ndx.out 2>&1
$GMX sasa -f cent_production.xtc -s production.tpr -n index_sasa.ndx \
    -surface Protein_GLYM -output GLYM -o sasa.xvg > sasa.out 2>&1

# Rg and end-to-end distance (myristoyl C14 to the last backbone C)
$PY "$HERE/rg_save.py" equilibration.gro cent_production.xtc rg_e2e.dat

# backbone phi/psi of every residue, first and second half
$GMX rama -f cent_production.xtc -s production.tpr -o rama_first.xvg  -b "$START" -e "$MID" > rama.out 2>&1
$GMX rama -f cent_production.xtc -s production.tpr -o rama_second.xvg -b "$MID"   -e "$END" >> rama.out 2>&1

# G1 (GLYM) phi/psi from explicit atom quadruplets (atom numbers valid for these 37-mers)
echo 0 | $GMX angle -type dihedral -f cent_production.xtc -n "$HERE/rama_glym.ndx" \
    -ov phi_psi.xvg -all > angle.out 2>&1

echo "done: $SEQ_DIR"
