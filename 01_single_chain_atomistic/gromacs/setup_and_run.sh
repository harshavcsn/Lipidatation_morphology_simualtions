#!/bin/bash
# Step 4: GROMACS setup and production for one myristoylated peptide.
#
# Input : <seq_dir>/step1_pdbreader.pdb  (from CHARMM, step 3)
# Output: <seq_dir>/production.{tpr,xtc,...}
#
# Usage:
#   bash setup_and_run.sh <seq_dir>
#   GMX=gmx_mpi bash setup_and_run.sh GAAA       # choose the GROMACS binary
#   MDP_DIR=/some/dir bash setup_and_run.sh GAAA # use other .mdp files (e.g. the short test ones)
#
# Protocol :
#   pdb2gmx (CHARMM36 jul2021 with GLYM) -> 10 nm cubic box -> EM in vacuum ->
#   100 ps NVT in vacuum at 500 K -> solvate (TIP3P) -> 0.15 M NaCl ->
#   EM -> 125 ps NVT (1 fs) -> 1 us NPT production
#
# Force field: CHARMM36mW (CHARMM36m + modified TIP3P, set by define in nvt.mdp and production.mdp).

set -euo pipefail
SEQ_DIR=${1:?usage: bash setup_and_run.sh <seq_dir>}
HERE=$(cd "$(dirname "$0")" && pwd)
GMX=${GMX:-gmx}
MDP_DIR=$(cd "${MDP_DIR:-$HERE}" && pwd)
export GMXLIB=$(cd "$HERE/../forcefield" && pwd)   # charmm36-jul2021.ff with GLYM

cd "$SEQ_DIR"

# interactive answers :
#   1 = charmm36-jul2021 force field, 1 = ARG6 protonated (+1),
#   6 = no N-terminal patch on ALA2 (GLYM1 carries the myristoyl amide), 0 = COO- C-terminus
echo -e "1\n 1 6 0" | $GMX pdb2gmx -f step1_pdbreader.pdb -o single_chain_gmx.pdb -water tip3p -inter > pdb2gmx.out 2>&1

$GMX editconf -f single_chain_gmx.pdb -o single_chain_gmx_box.pdb -c -box 10 10 10 -bt cubic > editconf.out 2>&1

# vacuum EM and 500 K NVT to randomise the extended chain
$GMX grompp -f "$MDP_DIR/minim.mdp" -c single_chain_gmx_box.pdb -p topol.top -o em_single_chain.tpr > grompp_em_single_chain.out 2>&1
$GMX mdrun -deffnm em_single_chain > mdrun_em_single_chain.out 2>&1
$GMX grompp -f "$MDP_DIR/nvt.mdp" -c em_single_chain.gro -p topol.top -o nvt_single_chain.tpr > grompp_nvt_single_chain.out 2>&1
$GMX mdrun -deffnm nvt_single_chain > mdrun_nvt_single_chain.out 2>&1

# solvate and add 0.15 M NaCl (SOD/CLA)
$GMX solvate -cp nvt_single_chain.gro -cs spc216.gro -o solvated.gro -p topol.top > solvate.out 2>&1
$GMX grompp -f "$MDP_DIR/ions.mdp" -c solvated.gro -p topol.top -o ions.tpr > grompp_ions.out 2>&1
echo SOL | $GMX genion -s ions.tpr -o solvated_ions.gro -p topol.top -pname SOD -nname CLA -neutral -conc 0.15 > genion.out 2>&1

# EM, equilibration, production
$GMX grompp -f "$MDP_DIR/minimization.mdp" -c solvated_ions.gro -p topol.top -o em_solvated.tpr > grompp_em_solvated.out 2>&1
$GMX mdrun -deffnm em_solvated > mdrun_em_solvated.out 2>&1
$GMX grompp -f "$MDP_DIR/equilibration.mdp" -c em_solvated.gro -p topol.top -o equilibration.tpr > grompp_equilibration.out 2>&1
$GMX mdrun -deffnm equilibration > mdrun_equilibration.out 2>&1
$GMX grompp -f "$MDP_DIR/production.mdp" -c equilibration.gro -p topol.top -o production.tpr > grompp_production.out 2>&1
$GMX mdrun -deffnm production > mdrun_production.out 2>&1

echo "done: $SEQ_DIR/production.xtc"
